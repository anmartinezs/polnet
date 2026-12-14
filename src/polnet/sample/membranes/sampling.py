"""Surface sampling: lipid insertion points on a triangle mesh.

Contents: the area-to-spacing policy
(:func:`spacing_from_area_per_lipid`, :func:`target_count_for_spacing`,
:func:`mesh_area`, :func:`triangle_areas`), area-weighted sampling of
the mesh faces (:func:`sample_faces`) and the Poisson-disk sampler by
weighted sample elimination (:class:`PoissonDiskSampler`;
:func:`eliminate_with_prefix` is its elimination for a surface sampled
slab by slab).

All lengths are in A.
"""

import heapq

import numpy as np
from scipy.sparse import csr_matrix
from scipy.spatial import cKDTree

# ======================================================================
# the area-to-spacing policy
# ======================================================================
# A sampler turns the marching-cubes surface mesh into a cloud of lipid
# insertion points. The mesh is a *geometric substrate* only: the insertion
# points come from the sampler, not from the raw triangulation vertices, so
# the visualisation mesh and the placement points stay decoupled and a
# sampler is free to emit points the mesh never had. The Poisson-disk
# sampler below is the only sampler; it uses the one policy below for
# turning an area per lipid into a target nearest-neighbour spacing.
#
# All lengths are in A.

# Area occupied by one lipid in the plane of the membrane. POPC is ~64 A^2,
# within the ~60-70 A^2 range of the literature; a working default, not a
# fixed constant.
#: Default area per lipid in the membrane plane, in A^2 (POPC).
DEFAULT_AREA_PER_LIPID_A2 = 64.0


def spacing_from_area_per_lipid(area_per_lipid_A2: float) -> float:
    """Convert an area per lipid into a target nearest-neighbour spacing.

    Assumes **hexagonal (triangular-lattice) packing**, the densest packing of
    points in the plane and the standard idealisation of lipid packing in a
    monolayer. On a triangular lattice of nearest-neighbour distance ``d``
    each point owns a hexagonal cell of area ``A = (sqrt(3) / 2) * d**2``,
    so inverting gives ``d = sqrt(2 * A / sqrt(3))``.

    Args:
        area_per_lipid_A2 (float): Area per lipid in A^2, e.g. ``64.0``
            for POPC.

    Returns:
        float: The target nearest-neighbour spacing in A, approximately
        ``8.60`` for ``64.0``.

    Raises:
        ValueError: If ``area_per_lipid_A2`` is not strictly positive.
    """
    area = float(area_per_lipid_A2)
    if not area > 0.0:
        raise ValueError(f"area per lipid must be > 0, got {area}")
    return float(np.sqrt(2.0 * area / np.sqrt(3.0)))


def triangle_areas(points: np.ndarray, triangles: np.ndarray) -> np.ndarray:
    """Area of each triangle of a mesh.

    Args:
        points (np.ndarray): ``(V, 3)`` vertices in A.
        triangles (np.ndarray): ``(T, 3)`` vertex indices.

    Returns:
        np.ndarray: ``(T,)`` areas in A^2, half the norm of the edge
        cross product.
    """
    edge_a = points[triangles[:, 1]] - points[triangles[:, 0]]
    edge_b = points[triangles[:, 2]] - points[triangles[:, 0]]
    return 0.5 * np.linalg.norm(np.cross(edge_a, edge_b), axis=1)


def mesh_area(mesh: tuple[np.ndarray, np.ndarray]) -> float:
    """Return the total surface area of a triangle mesh in A^2.

    Sums :func:`triangle_areas` directly. This is preferred over
    ``vtkMassProperties`` because the marching-cubes mesh may be **open**: a
    surface clipped at the grid box faces is expected, not a defect, and the
    triangle sum is indifferent to that while the closed-surface quantities
    are not.

    Args:
        mesh (tuple[np.ndarray, np.ndarray]): ``(points, triangles)`` as
            returned by :func:`polnet.sample.membranes.field.marching_cubes`.

    Returns:
        float: The total area in A^2. Zero for an empty mesh.
    """
    points, triangles = mesh
    points = np.asarray(points, dtype=np.float64)
    triangles = np.asarray(triangles, dtype=np.int64)
    if triangles.size == 0:
        return 0.0
    return float(triangle_areas(points, triangles).sum())


def target_count_for_spacing(area_A2: float, target_spacing: float) -> float:
    """Return how many points a given area holds at a target spacing.

    The inverse of :func:`spacing_from_area_per_lipid` applied to a whole
    surface: at hexagonal packing each point owns ``(sqrt(3) / 2) * d**2``,
    so the surface holds ``area / ((sqrt(3) / 2) * d**2)`` points. Kept as a
    float and deliberately **not** rounded: samplers use it to derive a
    reduction ratio, where rounding to an integer would be noise.

    Args:
        area_A2 (float): Surface area in A^2, typically from :func:`mesh_area`.
        target_spacing (float): Target nearest-neighbour spacing in A.

    Returns:
        float: The target number of points.

    Raises:
        ValueError: If ``target_spacing`` is not strictly positive.
    """
    spacing = float(target_spacing)
    if not spacing > 0.0:
        raise ValueError(f"target spacing must be > 0, got {spacing}")
    return float(area_A2) / ((np.sqrt(3.0) / 2.0) * spacing * spacing)


# ======================================================================
# area-weighted sampling of the mesh faces
# ======================================================================
# How the sampler obtains points that lie on the surface **without being the
# mesh's vertices**, and -- unlike those vertices -- points whose density is
# uniform *per unit area*. Marching-cubes vertices are not: their positions
# are set by where the iso-surface crosses grid-cell edges, so they arrive in
# tight pairs along those edges and leave gaps between them (measured).
# Sampling the faces removes that grid signature entirely, because a
# triangle's interior knows nothing about the grid that produced it. This is
# the over-sampled candidate set of :class:`PoissonDiskSampler`.


def sample_faces(
    mesh: tuple[np.ndarray, np.ndarray],
    n_points: int,
    *,
    seed: int | None = None,
) -> np.ndarray:
    """Draw points uniformly over the area of a triangle mesh.

    A triangle is drawn with probability proportional to its area, which is
    what makes the result uniform per unit area instead of per triangle,
    and the point within it by a barycentric draw that does not concentrate
    points near one corner. Both steps are exact rather than approximate.

    Args:
        mesh (tuple[np.ndarray, np.ndarray]): ``(points, triangles)`` as
            returned by :func:`polnet.sample.membranes.field.marching_cubes`:
            ``(V, 3)`` float64 vertices in A and ``(T, 3)`` int64
            vertex indices.
        n_points (int): How many points to draw. Independent of the vertex
            count: the mesh may be over- or under-sampled at will.
        seed (int | None): Seed for :func:`numpy.random.default_rng`. The
            same seed on the same mesh returns exactly the same points;
            ``None`` draws fresh entropy.

    Returns:
        np.ndarray: ``(n_points, 3)`` float64 points in A lying on the mesh
        surface. Empty ``(0, 3)`` if the mesh has no triangles or
        ``n_points`` is zero.

    Raises:
        ValueError: If ``n_points`` is negative, or if the mesh's triangles
            have zero total area (nothing to distribute the points over).
    """
    points, triangles = mesh
    points = np.asarray(points, dtype=np.float64)
    triangles = np.asarray(triangles, dtype=np.int64)

    n_points = int(n_points)
    if n_points < 0:
        raise ValueError(f"n_points must be >= 0, got {n_points}")
    if n_points == 0 or triangles.size == 0:
        return np.empty((0, 3), dtype=np.float64)

    corner_a = points[triangles[:, 0]]
    corner_b = points[triangles[:, 1]]
    corner_c = points[triangles[:, 2]]
    areas = triangle_areas(points, triangles)

    total_area = float(areas.sum())
    if not total_area > 0.0:
        raise ValueError("mesh has zero total area; nothing to sample")

    rng = np.random.default_rng(seed)
    # One draw of three uniforms per point: the triangle selector, then the
    # two barycentric parameters.
    uniforms = rng.random((n_points, 3))

    # Inverse-CDF sampling of the cumulative area: a triangle is hit in
    # proportion to its area.
    # side="right" steps past any run of equal cumulative values, so
    # degenerate zero-area triangles — which marching cubes does emit — are
    # never selected. The clip guards the float edge case only.
    cumulative_area = np.cumsum(areas)
    chosen = np.searchsorted(
        cumulative_area, uniforms[:, 0] * total_area, side="right"
    )
    np.clip(chosen, 0, len(areas) - 1, out=chosen)

    # With r1, r2 ~ U(0, 1) the point is
    # P = (1 - sqrt(r1)) A + sqrt(r1) (1 - r2) B + sqrt(r1) r2 C: the square
    # root corrects the naive barycentric draw, which would concentrate
    # points near one corner.
    sqrt_r1 = np.sqrt(uniforms[:, 1])
    r2 = uniforms[:, 2]
    weight_a = (1.0 - sqrt_r1)[:, None]
    weight_b = (sqrt_r1 * (1.0 - r2))[:, None]
    weight_c = (sqrt_r1 * r2)[:, None]

    return (
        weight_a * corner_a[chosen]
        + weight_b * corner_b[chosen]
        + weight_c * corner_c[chosen]
    )


# ======================================================================
# blue-noise sampling by weighted sample elimination
# ======================================================================
# The method that produces a *uniform* cloud: decimating the mesh vertices
# gives a cloud 4 % below the target areal density with a mean
# nearest-neighbour distance about half the target spacing, i.e. badly
# distributed points rather than a wrong count.
#
# Method: Yuksel (2015), *Sample Elimination for Generating Poisson Disk Sample
# Sets*, Computer Graphics Forum 34(2). Over-sample the surface uniformly, then
# greedily discard the sample sitting in the most crowded neighbourhood until
# the requested count remains. Unlike dart throwing it terminates in a known
# number of steps and hits the target count exactly, and unlike a grid it
# carries no preferred direction.

# How many candidates are drawn per output point. Yuksel's own default; more
# candidates mean a better-conditioned choice at a linear cost in time and
# memory, with diminishing returns past ~5.
DEFAULT_OVERSAMPLE = 5

# Exponent of the weight function. High enough that a neighbour just inside
# the cut-off contributes almost nothing, so the weight is dominated by the
# genuinely close neighbours (Yuksel uses 8).
_WEIGHT_EXPONENT = 8


class PoissonDiskSampler:
    """Samples a mesh surface with blue noise at the target spacing.

    Draws ``oversample * N`` candidates uniformly over the mesh faces (so the
    cloud is the sampler's own and carries no marching-cubes grid signature),
    then eliminates the most crowded candidates one at a time until ``N``
    remain, which thins dense regions before sparse ones and leaves a set
    with a minimum separation.

    **Distances are Euclidean in 3D**, used as a proxy for geodesic distance
    on the surface. The two agree to first order while the interaction radius
    is small against the surface's radii of curvature, which holds by a wide
    margin at membrane scales: the radius is ~9 A at 64 A^2 per lipid
    (twice the ~4.5 A radius of one lipid's disk) against curvature radii
    of hundreds to thousands of A. A surface with features sharper than the
    target spacing would need a true geodesic metric, out of scope here.

    Args:
        oversample (int): Candidates drawn per output point. At exactly 1
            there is nothing to eliminate and the candidate set is
            returned as-is.

    Raises:
        ValueError: If ``oversample`` is less than 1.
    """

    def __init__(self, oversample: int = DEFAULT_OVERSAMPLE) -> None:
        oversample = int(oversample)
        if oversample < 1:
            raise ValueError(f"oversample must be >= 1, got {oversample}")
        self.oversample = oversample

    def sample(
        self,
        mesh: tuple[np.ndarray, np.ndarray],
        target_spacing: float,
        *,
        seed: int | None = None,
    ) -> np.ndarray:
        """Return a blue-noise cloud of insertion points on the surface.

        The count is exact: the target ``N`` is the hexagonal-packing count
        of the mesh area (:func:`target_count_for_spacing`, rounded), and
        the elimination stops precisely at ``N``. Unlike vertex decimation
        this method can also *densify*: the candidates come from the mesh's
        faces, not its vertices, so the mesh resolution is not a ceiling.

        Args:
            mesh (tuple[np.ndarray, np.ndarray]): ``(points, triangles)`` as
                returned by
                :func:`polnet.sample.membranes.field.marching_cubes`.
            target_spacing (float): Target nearest-neighbour spacing in A,
                normally from :func:`spacing_from_area_per_lipid`.
            seed (int | None): Seeds the candidate draw. The elimination
                itself makes no random choices, so the whole sampler is
                deterministic given the seed.

        Returns:
            np.ndarray: ``(N, 3)`` float64 points in A, in candidate order.
            Empty ``(0, 3)`` if the mesh has no area or the target spacing
            is so coarse that fewer than one point fits.

        Raises:
            ValueError: If ``target_spacing`` is not strictly positive, on a
                mesh with area.
        """
        area = mesh_area(mesh)
        if not area > 0.0:
            return np.empty((0, 3), dtype=np.float64)

        n_target = int(round(target_count_for_spacing(area, target_spacing)))
        if n_target < 1:
            return np.empty((0, 3), dtype=np.float64)

        candidates = sample_faces(mesh, self.oversample * n_target, seed=seed)
        if len(candidates) <= n_target:
            return candidates

        # r_2d is the radius of the disk that one of N points would own if N
        # equal disks tiled the surface area; the interaction cut-off is
        # twice that, so a candidate feels everything out to two disks away
        # and nothing beyond.
        radius_2d = float(np.sqrt(area / (np.pi * n_target)))
        keep = _eliminate(candidates, n_target, 2.0 * radius_2d)
        return candidates[keep]


def _eliminate(points: np.ndarray, n_keep: int, r_max: float) -> np.ndarray:
    """Run weighted sample elimination down to ``n_keep`` survivors.

    Builds the neighbourhood graph once with a KD-tree — every pair closer
    than ``r_max``, with edge value ``(1 - d/r_max)**8`` — and stores it as a
    CSR adjacency so a removed sample's neighbours are one contiguous slice.
    Each sample's weight is the sum of its edges. A max-heap over the weights
    drives the loop: pop the heaviest live sample, drop it, subtract its
    edges from its live neighbours, and push their new weights.

    The heap uses lazy deletion — a decreased weight is pushed as a new entry
    and the stale one is recognised on pop by comparing against the current
    weight — so it is compacted whenever it outgrows twice the live count.
    Without that it would grow to one entry per weight update, tens of
    millions on a tomogram-scale surface.

    Args:
        points (np.ndarray): ``(M, 3)`` candidate coordinates in A.
        n_keep (int): How many survivors to leave. Must be less than ``M``.
        r_max (float): Interaction cut-off in A. Pairs further apart do not
            interact.

    Returns:
        np.ndarray: A sorted ``(n_keep,)`` int array of indices into
        ``points``.
    """
    n_candidates = len(points)

    tree = cKDTree(points)
    pairs = tree.query_pairs(r_max, output_type="ndarray")
    if len(pairs) == 0:
        # Nothing is within the cut-off of anything: every candidate has
        # weight 0 and the elimination has no preference. The candidates are
        # already uniform over the area, so the first n_keep are as good as
        # any other subset, and taking them keeps the result deterministic.
        return np.arange(n_keep)

    # int32 halves the memory of the adjacency, which is the peak allocation
    # of the whole sampler; a candidate set that large would not fit anyway.
    rows = np.concatenate((pairs[:, 0], pairs[:, 1])).astype(np.int32)
    cols = np.concatenate((pairs[:, 1], pairs[:, 0])).astype(np.int32)
    distances = np.linalg.norm(
        points[pairs[:, 0]] - points[pairs[:, 1]], axis=1
    )
    del pairs
    edge = (1.0 - distances / r_max) ** _WEIGHT_EXPONENT
    del distances
    # Each pair is stored in both directions: the adjacency has to answer
    # "who are my neighbours" for either end of an edge.
    values = np.concatenate((edge, edge))
    del edge

    adjacency = csr_matrix(
        (values, (rows, cols)), shape=(n_candidates, n_candidates)
    )
    weights = np.bincount(rows, weights=values, minlength=n_candidates)
    del rows, cols, values
    indptr = adjacency.indptr
    indices = adjacency.indices
    data = adjacency.data

    alive = np.ones(n_candidates, dtype=bool)
    n_alive = n_candidates
    heap = list(zip((-weights).tolist(), range(n_candidates)))
    heapq.heapify(heap)

    while n_alive > n_keep:
        neg_weight, victim = heapq.heappop(heap)
        # Stale entry: either the sample is already gone, or its weight has
        # been decreased since this entry was pushed and a fresher entry for
        # it is still in the heap.
        if not alive[victim] or -neg_weight != weights[victim]:
            continue

        alive[victim] = False
        n_alive -= 1

        start, end = indptr[victim], indptr[victim + 1]
        neighbours = indices[start:end]
        live = alive[neighbours]
        live_neighbours = neighbours[live]
        if live_neighbours.size == 0:
            continue

        weights[live_neighbours] -= data[start:end][live]
        for index, weight in zip(
            live_neighbours.tolist(), weights[live_neighbours].tolist()
        ):
            heapq.heappush(heap, (-weight, index))

        if len(heap) > 2 * n_alive + 64:
            live_ids = np.flatnonzero(alive)
            heap = list(zip((-weights[live_ids]).tolist(), live_ids.tolist()))
            heapq.heapify(heap)

    return np.flatnonzero(alive)


def eliminate_with_prefix(
    points: np.ndarray,
    n_keep: int,
    r_max: float,
    fixed: np.ndarray,
    eligible: np.ndarray,
) -> np.ndarray:
    """Weighted sample elimination around a **fixed prefix**.

    ``_eliminate`` with samples that weigh on their neighbours but are
    never removed: the variant the tiling of a surface into slabs needs
    (:func:`~polnet.sample.membranes.tiling.sample_by_blocks`). The points
    already accepted in the neighbouring slab enter as ``fixed`` samples, so
    no candidate survives closer to them than the elimination allows, and
    the slab's result is the greedy elimination of its own candidates
    *given* the prefix. The loop stops when the ``eligible`` survivors (the
    candidates whose coordinate lies in the slab proper, as opposed to the
    ones of a margin the caller discards) are down to ``n_keep``; a margin
    candidate is eliminated like any other but does not count.

    Args:
        points (np.ndarray): ``(M, 3)`` the fixed samples and the
            candidates, in any order, in A.
        n_keep (int): How many eligible survivors to leave.
        r_max (float): Interaction cut-off in A.
        fixed (np.ndarray): ``(M,)`` bool, the samples that are
            never eliminated.
        eligible (np.ndarray): ``(M,)`` bool, the candidates the stop
            condition counts (``fixed`` rows are ignored here).

    Returns:
        np.ndarray: Sorted indices into ``points`` of every surviving
        **non-fixed** sample, eligible or not (the caller filters). All the
        non-fixed samples when no more than ``n_keep`` are eligible.
    """
    n_points = len(points)
    fixed = np.asarray(fixed, dtype=bool).reshape(n_points)
    eligible = np.asarray(eligible, dtype=bool).reshape(n_points) & ~fixed
    n_keep = int(n_keep)
    if int(eligible.sum()) <= n_keep:
        return np.flatnonzero(~fixed)

    # same graph, weights, heap and lazy deletion as ``_eliminate``, which
    # stays a separate function: the global sampler does not go through
    # this one
    tree = cKDTree(points)
    pairs = tree.query_pairs(float(r_max), output_type="ndarray")
    if len(pairs) == 0:
        # no interaction anywhere: the first n_keep eligible candidates, as
        # ``_eliminate`` keeps the first n_keep (uniform, deterministic)
        keep = np.flatnonzero(eligible)[:n_keep]
        alive = ~fixed & ~eligible
        alive[keep] = True
        return np.flatnonzero(alive)

    rows = np.concatenate((pairs[:, 0], pairs[:, 1])).astype(np.int32)
    cols = np.concatenate((pairs[:, 1], pairs[:, 0])).astype(np.int32)
    distances = np.linalg.norm(
        points[pairs[:, 0]] - points[pairs[:, 1]], axis=1
    )
    del pairs
    edge = (1.0 - distances / float(r_max)) ** _WEIGHT_EXPONENT
    del distances
    values = np.concatenate((edge, edge))
    del edge
    adjacency = csr_matrix((values, (rows, cols)), shape=(n_points, n_points))
    weights = np.bincount(rows, weights=values, minlength=n_points)
    del rows, cols, values
    indptr, indices, data = adjacency.indptr, adjacency.indices, adjacency.data

    alive = np.ones(n_points, dtype=bool)
    movable = np.flatnonzero(~fixed)
    n_eligible = int(eligible.sum())
    n_alive = int(len(movable))
    heap = list(zip((-weights[movable]).tolist(), movable.tolist()))
    heapq.heapify(heap)

    while n_eligible > n_keep:
        neg_weight, victim = heapq.heappop(heap)
        if not alive[victim] or -neg_weight != weights[victim]:
            continue
        alive[victim] = False
        n_alive -= 1
        if eligible[victim]:
            n_eligible -= 1
        start, end = indptr[victim], indptr[victim + 1]
        neighbours = indices[start:end]
        live = alive[neighbours] & ~fixed[neighbours]
        live_neighbours = neighbours[live]
        if live_neighbours.size == 0:
            continue
        weights[live_neighbours] -= data[start:end][live]
        for index, weight in zip(
            live_neighbours.tolist(), weights[live_neighbours].tolist()
        ):
            heapq.heappush(heap, (-weight, index))
        if len(heap) > 2 * n_alive + 64:
            live_ids = np.flatnonzero(alive & ~fixed)
            heap = list(zip((-weights[live_ids]).tolist(), live_ids.tolist()))
            heapq.heapify(heap)

    return np.flatnonzero(alive & ~fixed)
