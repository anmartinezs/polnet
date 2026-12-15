"""Unit tests of the tiling pieces and the engine's frozen ghosts.

The pieces are those of ``sample/membranes/tiling.py``.

What is pinned on every machine: a ``BlockPlan`` covers the grid, gives
every lipid to exactly one block as own and to the neighbouring blocks as
ghost when it lies in their halo, in ascending global order; the field
crop of a block is the production field bit for bit on the whole crop and
its gradient the global gradient on the crop's interior, on the CPU route;
a box of the grid meshes into the whole grid's triangles of its cells and
pieces along an axis partition the whole mesh; the whole field built by
slabs is the production field bit for bit, its plan the fewest balanced
slabs whose engines fit the budget, each reading no more than its planes;
the seam dither deals the sites near a seam on its ramp, in a random order
within each block.

With warp-lang and a CUDA device (skipped otherwise): the GPU crop is the
CPU crop bit for bit; frozen ghosts push the own lipids but never move,
swap or count; slabs the membrane leaves empty are passed over by the
packing by blocks, in either order; and the central check of the tiling --
a block with its ghosts gives its own lipids the forces, torques, energies
and overlap flags of the global run **bit for bit**, and the same pose
after the first iteration, while a halo too short for the lipids' reach
does not.

The placements use the committed POPC ensemble on a sphere (r = 100 A on
a 36^3 grid at 10 A, ~4000 lipids, the production mesh-distance field);
skipped cleanly when the ensemble is absent.

Default run and ``-m slow`` (no CI: the slow set runs by hand, before a
change to the tiling is merged): the default run holds every piece above;
the slow set holds the end-to-end runs by blocks (13-48 s each): the
dithered selection against the production sequence, the relaxation by
blocks against the global run, the empty slabs in either order, the
red-black order and the adapter's routing. The red-black order is
opt-in; the others do not shrink with their assertions intact, which
count the sphere's lipids (more than 3 500; three blocks of 1 500), the
sites the dither deals across a seam (more than 100), the slabs the
sphere leaves empty on the grid, and the sweeps and rounds of the FAST
schedule.
"""

import numpy as np
import pytest
from scipy.spatial import cKDTree

from polnet.sample.membranes import lipids as lp
from polnet.sample.membranes.field import (
    ScalarField,
    marching_cubes,
    mesh_signed_distance_field,
)
from polnet.sample.membranes.packing import (
    LEAFLET_INNER,
    LEAFLET_OUTER,
    PackingParams,
    ensemble_arrays,
)
from polnet.sample.membranes.tiling import (
    DEFAULT_HALO_A,
    STENCIL_NODES,
    BlockPlan,
    FieldCrop,
    _triangles_near_box,
    crop_distance_field,
)

OFFSET = 19.55
DEPTH = 15.133
AREA = 64.0
N_NODES = 36
SPACING = 10.0
CENTRE = np.array([180.0, 180.0, 180.0])
RADIUS = 100.0
BOUND = 60.0

#: Short schedule for the ghost tests: two stages, fifteen iterations, two
#: sweeps.
FAST = dict(
    rc_schedule=((4.0, 5), (3.0, 10)),
    swap_every=5,
    swap_start=5,
    swap_frac=0.2,
)


@pytest.fixture(scope="module")
def shape():
    """Return the sphere's radial distance as a float32 shape field.

    It is what the generators hand over.
    """
    x = SPACING * np.arange(N_NODES)
    grid_z, grid_y, grid_x = np.meshgrid(x, x, x, indexing="ij")
    radial = np.sqrt(
        (grid_x - CENTRE[0]) ** 2
        + (grid_y - CENTRE[1]) ** 2
        + (grid_z - CENTRE[2]) ** 2
    )
    return ScalarField(
        values=(radial - RADIUS).astype(np.float32),
        origin=np.zeros(3),
        spacing=SPACING,
    )


@pytest.fixture(scope="module")
def field(shape):
    """Return the production distance field.

    The mesh distance on the whole grid, quantised.
    """
    return lp.quantise_field(mesh_signed_distance_field(shape, bound_a=BOUND))


@pytest.fixture(scope="module")
def mesh(shape):
    return marching_cubes(shape, 0.0)


@pytest.fixture(scope="module")
def placed(popc_ensemble, field):
    """Return the arrays of the plain placement, seed 42.

    ``(local, axes, conformer, rotations, anchors, leaflet)``.
    """
    placement = lp.place_lipids(
        field,
        popc_ensemble,
        offset_a=OFFSET,
        area_per_lipid_a2=AREA,
        sampling_depth_a=DEPTH,
        rng=lp.lipid_rng(42, 1, 1),
    )
    local, axes = ensemble_arrays(tuple(popc_ensemble))
    outer, inner = placement.outer, placement.inner
    return (
        local,
        axes,
        np.concatenate([outer.conformer, inner.conformer]),
        np.concatenate([outer.rotations, inner.rotations]),
        np.concatenate([outer.anchors, inner.anchors]),
        np.concatenate(
            [
                np.full(len(outer), LEAFLET_OUTER),
                np.full(len(inner), LEAFLET_INNER),
            ]
        ),
    )


# --- the plan ----------------------------------------------------------------


def _brute_force_blocks(plan, anchors):
    """Own and ghost sets of every block straight from the definitions."""
    x = anchors[:, plan.axis]
    out = []
    for b, block in enumerate(plan.blocks):
        lo = -np.inf if b == 0 else block.lo
        hi = np.inf if b == len(plan) - 1 else block.hi
        own = (x >= lo) & (x < hi)
        halo = np.zeros_like(own)
        if b > 0:
            halo |= (x >= block.lo - plan.halo_a) & (x < block.lo)
        if b < len(plan) - 1:
            halo |= (x >= block.hi) & (x < block.hi + plan.halo_a)
        out.append((np.flatnonzero(own), np.flatnonzero(halo & ~own)))
    return out


def test_the_plan_covers_the_grid_and_gives_every_lipid_to_one_block():
    rng = np.random.default_rng(3)
    shape = (20, 30, 50)  # (nz, ny, nx): the longest axis is x
    origin = np.array([-7.0, 3.0, 11.0])
    anchors = origin + rng.uniform(-5.0, 495.0, size=(5000, 3)) * np.array(
        [1.0, 0.58, 0.38]
    )
    plan = BlockPlan.from_grid(
        origin, SPACING, shape, anchors, n_blocks=4, halo_a=35.0
    )
    assert plan.axis == 0 and len(plan) == 4 and plan.n_lipids == 5000
    # the slabs tile the grid's extent on nodes, in order
    assert plan.blocks[0].lo == origin[0] and plan.blocks[-1].hi == origin[
        0
    ] + SPACING * (shape[2] - 1)
    for a, b in zip(plan.blocks[:-1], plan.blocks[1:]):
        assert a.hi == b.lo and (a.hi - origin[0]) / SPACING == int(
            (a.hi - origin[0]) / SPACING
        )
    # own sets partition the lipids; ghosts are the halo's, never own; both
    # ascending
    expected = _brute_force_blocks(plan, anchors)
    seen = np.concatenate([block.own for block in plan])
    np.testing.assert_array_equal(np.sort(seen), np.arange(5000))
    for block, (own, ghost) in zip(plan, expected):
        np.testing.assert_array_equal(block.own, own)
        np.testing.assert_array_equal(block.ghost, ghost)
        assert block.n_ghost > 0 and block.n_own > 0
        np.testing.assert_array_equal(
            block.members, np.sort(np.concatenate([own, ghost]))
        )
        assert (
            block.frozen.sum() == block.n_ghost
            and not block.frozen[np.isin(block.members, own)].any()
        )
        (rows,) = block.arrays(anchors)
        np.testing.assert_array_equal(rows, anchors[block.members])
        # the crop holds the slab, the halos, the margin and the stencil nodes
        lo, hi = plan.crop_bounds(block)
        assert lo[1] == lo[2] == 0 and hi[1] == shape[1] and hi[2] == shape[0]
        pad = plan.halo_a + plan.field_margin_a
        assert (
            origin[0] + SPACING * (lo[0] + STENCIL_NODES) <= block.lo - pad
            or lo[0] == 0
        )
        assert (
            origin[0] + SPACING * (hi[0] - 1 - STENCIL_NODES) >= block.hi + pad
            or hi[0] == shape[2]
        )
    summary = plan.summary()
    assert (
        summary["axis"] == "x"
        and summary["n_blocks"] == 4
        and len(summary["blocks"]) == 4
    )
    assert summary["n_ghost_total"] == sum(len(g) for _, g in expected)
    # a thickness gives the block count; one block has no ghost; the axis can
    # be chosen
    by_thickness = BlockPlan.from_grid(
        origin, SPACING, shape, anchors, thickness_a=130.0
    )
    assert len(by_thickness) == 4
    single = BlockPlan.from_grid(origin, SPACING, shape, anchors, n_blocks=1)
    assert (
        len(single) == 1
        and single.blocks[0].n_own == 5000
        and single.blocks[0].n_ghost == 0
    )
    along_z = BlockPlan.from_grid(
        origin, SPACING, shape, anchors, n_blocks=3, axis=2
    )
    assert along_z.axis == 2 and all(b.n_own > 0 for b in along_z)


def test_the_plan_refuses_what_it_cannot_tile():
    anchors = np.zeros((10, 3))
    for kwargs in (
        dict(),
        dict(n_blocks=2, thickness_a=10.0),
        dict(n_blocks=0),
        dict(thickness_a=0.0),
        dict(n_blocks=2, axis=3),
        dict(n_blocks=2, halo_a=-1.0),
    ):
        with pytest.raises(ValueError):
            BlockPlan.from_grid(
                np.zeros(3), SPACING, (8, 8, 8), anchors, **kwargs
            )


def test_the_default_halo_covers_the_pair_reach_and_the_context_radius(
    popc_ensemble,
):
    local, _ = ensemble_arrays(tuple(popc_ensemble))
    reach = float(np.linalg.norm(local, axis=2).max())
    params = PackingParams()
    # the smallest halo at which an own lipid sees every global neighbour
    pair_reach = 2.0 * reach + params.rc_schedule[0][0]
    needed = max(pair_reach, params.context_radius_a)
    assert 2.0 * reach + 4.0 == needed > params.context_radius_a
    assert needed < DEFAULT_HALO_A < needed + 10.0


# --- the field crop ----------------------------------------------------------


def test_the_crop_is_the_global_field_and_its_gradient_the_global_one_inside(
    shape, field, mesh, placed
):
    anchors = placed[4]
    plan = BlockPlan.from_grid(
        field.origin,
        field.spacing,
        field.values.shape,
        anchors,
        n_blocks=3,
        axis=1,
    )
    whole_gradient = field.grid_gradient
    n_triangles = len(mesh[1])
    kept_per_block = []
    for block in plan:
        lo, hi = plan.crop_bounds(block)
        crop = crop_distance_field(shape, lo, hi, bound_a=BOUND, mesh=mesh)
        assert isinstance(crop, FieldCrop) and crop.values.dtype == np.float64
        ref = field.values[lo[2] : hi[2], lo[1] : hi[1], lo[0] : hi[0]]
        assert crop.values.shape == ref.shape and np.array_equal(
            crop.values, ref
        )
        np.testing.assert_array_equal(crop.offset, lo)
        np.testing.assert_array_equal(
            crop.origin, field.origin + field.spacing * lo
        )
        # the gradient: the global one on the interior, and only there
        # (one-sided differences on a cut face)
        interior = crop.interior
        ref_gradient = whole_gradient[
            lo[2] : hi[2], lo[1] : hi[1], lo[0] : hi[0]
        ]
        assert np.array_equal(
            crop.grid_gradient[interior], ref_gradient[interior]
        )
        cut = (lo[1] > 0, hi[1] < field.values.shape[1])
        assert interior[1] == slice(
            1 if cut[0] else 0, crop.values.shape[1] - (1 if cut[1] else 0)
        )
        assert np.array_equal(crop.grid_gradient, ref_gradient) == (
            not any(cut)
        )
        # the crop looked at fewer triangles than the whole mesh (those that
        # can reach one of its nodes)
        box_lo, box_hi = (
            field.origin + field.spacing * lo,
            field.origin + field.spacing * (hi - 1),
        )
        kept = _triangles_near_box(
            mesh[0], mesh[1], box_lo, box_hi, BOUND + field.spacing
        )
        assert 0 < len(kept) <= n_triangles
        kept_per_block.append(len(kept))
    # on this small sphere every slab's crop reaches the whole mesh; an
    # octant's crop reads only its part of it
    octant = crop_distance_field(
        shape, (0, 0, 0), (18, 18, 18), bound_a=BOUND, mesh=mesh
    )
    assert np.array_equal(octant.values, field.values[:18, :18, :18])
    kept = _triangles_near_box(
        mesh[0], mesh[1], np.zeros(3), np.full(3, 170.0), BOUND + field.spacing
    )
    assert 0 < len(kept) < n_triangles
    # meshing here or passing the mesh: the same crop; the crop of the whole
    # grid is the whole field
    lo, hi = plan.crop_bounds(plan.blocks[0])
    again = crop_distance_field(shape, lo, hi, bound_a=BOUND)
    passed = crop_distance_field(shape, lo, hi, bound_a=BOUND, mesh=mesh)
    assert np.array_equal(again.values, passed.values)
    whole = crop_distance_field(
        shape, (0, 0, 0), (N_NODES, N_NODES, N_NODES), bound_a=BOUND, mesh=mesh
    )
    assert np.array_equal(whole.values, field.values) and np.array_equal(
        whole.grid_gradient, whole_gradient
    )
    assert whole.interior == (slice(0, N_NODES),) * 3
    # a box far from the surface reads the saturated field (no triangle can
    # reach it)
    corner = crop_distance_field(
        shape, (0, 0, 0), (3, 3, 3), bound_a=BOUND, mesh=mesh
    )
    assert (
        np.array_equal(corner.values, field.values[:3, :3, :3])
        and float(np.abs(corner.values).min()) == BOUND
    )
    # the values are quantised as the production field is, unless asked
    # otherwise
    raw = crop_distance_field(
        shape, lo, hi, bound_a=BOUND, mesh=mesh, quantise=False
    )
    assert not np.array_equal(raw.values, again.values)
    assert np.array_equal(
        raw.values.astype(np.float32).astype(np.float64), again.values
    )


def test_the_crop_refuses_what_the_field_refuses(shape, mesh):
    for lo, hi in (
        ((0, 0, 0), (N_NODES + 1, 4, 4)),
        ((2, 0, 0), (2, 4, 4)),
        ((-1, 0, 0), (4, 4, 4)),
    ):
        with pytest.raises(ValueError):
            crop_distance_field(shape, lo, hi, mesh=mesh)
    with pytest.raises(ValueError):
        crop_distance_field(shape, (0, 0, 0), (4, 4, 4), edge_a=0.0, mesh=mesh)
    with pytest.raises(ValueError):
        crop_distance_field(
            shape, (0, 0, 0), (4, 4, 4), backend="tpu", mesh=mesh
        )
    flat = ScalarField(
        values=np.ones((6, 6, 6)), origin=np.zeros(3), spacing=SPACING
    )
    with pytest.raises(ValueError):
        crop_distance_field(flat, (0, 0, 0), (3, 3, 3))


# --- the whole field by slabs ------------------------------------------------


def _toroid_shape():
    """Return a toroid off the origin on a non-cubic grid (55 x 55 x 27 nodes).

    A surface the slabs cut into pieces.
    """
    major, minor = 150.0, 60.0
    centre = np.array([233.0, 241.0, 157.0])
    lo = centre - np.array([270.0, 270.0, 130.0])
    coords = [
        lo[a] + SPACING * np.arange(n, dtype=np.float64)
        for a, n in enumerate((55, 55, 27))
    ]
    grid_z, grid_y, grid_x = np.meshgrid(
        coords[2], coords[1], coords[0], indexing="ij"
    )
    rho = np.sqrt((grid_x - centre[0]) ** 2 + (grid_y - centre[1]) ** 2)
    return ScalarField(
        values=(major - rho) ** 2 + (grid_z - centre[2]) ** 2 - minor**2,
        origin=lo,
        spacing=SPACING,
    )


def _triangle_rows(points, triangles):
    """Return the triangles' corner coordinates as sorted ``(T, 9)`` rows.

    The corner order is kept: a mesh comparable bit for bit.
    """
    rows = points[triangles].reshape(-1, 9)
    return rows[np.lexsort(rows.T[::-1])]


def _centroid_count(points, triangles):
    from polnet.sample.membranes.field_gpu import _subdivision_levels

    return int((4 ** _subdivision_levels(points, triangles, 2.0)).sum())


def test_a_box_of_the_grid_meshes_into_the_whole_grids_triangles_of_its_cells(
    shape,
):
    for field in (
        shape,
        _toroid_shape(),
    ):  # the toroid's form is zero on nodes: triangles lying in cell faces
        points, triangles = marching_cubes(field, 0.0)
        whole_rows = _triangle_rows(points, triangles)
        known = {row.tobytes() for row in whole_rows}
        n_xyz = np.array(field.values.shape[::-1])
        # a triangle's cell from its centroid (one off for a triangle lying in
        # a face: hence the margins below)
        cell = np.floor(
            (points[triangles].mean(axis=1) - field.origin) / field.spacing
        ).astype(np.int64)
        for lo, hi in (
            ((7, 0, 0), (19, n_xyz[1], n_xyz[2])),
            ((3, 5, 2), (20, 18, 15)),
            ((0, 9, 0), (n_xyz[0], 10, 7)),
        ):
            lo, hi = np.array(lo), np.array(hi)
            rows = _triangle_rows(*marching_cubes(field, 0.0, box=(lo, hi)))
            # every triangle of the box is one of the whole grid's, coordinates
            # and corner order bit for bit ...
            assert all(row.tobytes() in known for row in rows)
            # ... every whole-grid triangle of a cell well inside the box is
            # one of them, none from far outside
            inner = ((cell >= lo + 1) & (cell <= hi - 3)).all(axis=1)
            mine = {row.tobytes() for row in rows}
            assert all(
                row.tobytes() in mine
                for row in _triangle_rows(points, triangles[inner])
            )
            assert len(rows) <= int(
                ((cell >= lo - 1) & (cell <= hi - 1)).all(axis=1).sum()
            )
        # the whole grid as a box is the whole grid's mesh, numbering included;
        # pieces along x partition it
        whole = marching_cubes(field, 0.0, box=((0, 0, 0), n_xyz))
        assert np.array_equal(whole[0], points) and np.array_equal(
            whole[1], triangles
        )
        pieces = [
            marching_cubes(
                field,
                0.0,
                box=(
                    (c, 0, 0),
                    (min(c + 6, n_xyz[0] - 1) + 1, n_xyz[1], n_xyz[2]),
                ),
            )
            for c in range(0, n_xyz[0] - 1, 6)
        ]
        joined = np.concatenate(
            [_triangle_rows(*piece) for piece in pieces if len(piece[1])]
        )
        assert np.array_equal(joined[np.lexsort(joined.T[::-1])], whole_rows)
    for box in (
        ((0, 0, 0), (N_NODES + 1, 4, 4)),
        ((2, 0, 0), (2, 4, 4)),
        ((-1, 0, 0), (4, 4, 4)),
    ):
        with pytest.raises(ValueError):
            marching_cubes(shape, 0.0, box=box)


@pytest.mark.parametrize("case", ["sphere", "toroid_x", "toroid_y_fine"])
def test_the_field_by_slabs_is_the_whole_field_bit_for_bit(shape, case):
    from polnet.sample.membranes.field_gpu import engine_device_bytes
    from polnet.sample.membranes.tiling import (
        DEFAULT_FIELD_SLAB_BYTES,
        distance_field_by_slabs,
    )

    field = shape if case == "sphere" else _toroid_shape()
    axis = 1 if case.startswith("toroid_y") else None
    whole = mesh_signed_distance_field(field, bound_a=BOUND)
    points, triangles = marching_cubes(field, 0.0)
    n_centroids = _centroid_count(points, triangles)
    # within the default budget: one slab, the whole grid
    one, plan = distance_field_by_slabs(field, bound_a=BOUND, backend="cpu")
    assert (
        len(plan) == 1
        and plan.fits
        and plan.budget_bytes == DEFAULT_FIELD_SLAB_BYTES
    )
    assert int(plan.n_centroids[0]) == n_centroids and np.array_equal(
        one.values, whole.values
    )
    # under a budget the whole mesh does not fit: several slabs, each fitting,
    # the same field bit for bit
    fraction = {"sphere": 0.9, "toroid_x": 0.6, "toroid_y_fine": 0.5}[case]
    budget = engine_device_bytes(
        int(fraction * n_centroids),
        int(fraction * len(triangles)),
        field.values.shape,
    )
    by_slabs, plan = distance_field_by_slabs(
        field,
        bound_a=BOUND,
        budget_bytes=budget,
        axis=axis,
        backend="cpu",
        piece_nodes=3000,
    )
    assert (
        np.array_equal(by_slabs.values, whole.values)
        and by_slabs.values.dtype == np.float64
    )
    assert (
        np.array_equal(by_slabs.origin, whole.origin)
        and by_slabs.spacing == whole.spacing
    )
    assert (
        len(plan) > 1 and plan.fits and int(plan.device_bytes.max()) <= budget
    )
    n_axis = field.values.shape[2 - plan.axis]
    assert plan.axis == (0 if axis is None else axis)
    assert (
        plan.bounds[0] == 0
        and plan.bounds[-1] == n_axis
        and (np.diff(plan.bounds) > 0).all()
    )
    assert plan.reach_planes == int(np.ceil((BOUND + SPACING) / SPACING)) + 1
    # the plan's counts bound what a slab's engine holds, which is never the
    # whole mesh
    for s in range(len(plan)):
        lo, hi = plan.crop_bounds(s)
        assert (
            lo[plan.axis] == plan.bounds[s]
            and hi[plan.axis] == plan.bounds[s + 1]
        )
        near = _triangles_near_box(
            points,
            triangles,
            field.origin + SPACING * lo,
            field.origin + SPACING * (hi - 1),
            BOUND + SPACING,
        )
        held = _centroid_count(points, near)
        assert (
            held <= plan.n_centroids[s] < n_centroids
            and len(near) <= plan.n_triangles[s]
        )
    summary = plan.summary()
    assert summary["n_slabs"] == len(plan) and summary["fits"]
    assert [row["node_lo"] for row in summary["slabs"]] == plan.bounds[
        :-1
    ].tolist()


def test_the_slab_plan_splits_until_every_slab_fits():
    """FieldSlabPlan on counts of a tomogram's size.

    The fewest balanced slabs that fit, finer where denser.
    """
    from polnet.sample.membranes.field_gpu import engine_device_bytes
    from polnet.sample.membranes.tiling import FieldSlabPlan

    grid = (500, 1000, 1000)
    centroids = np.full(
        999, 425_000, dtype=np.int64
    )  # the tomogram-scale field's 425 M centroids, spread evenly
    triangles = centroids // 62
    budget = 4 * 2**30
    plan = FieldSlabPlan.from_planes(centroids, triangles, grid, 0, 8, budget)
    assert (
        plan.fits and len(plan) > 1 and int(plan.device_bytes.max()) <= budget
    )
    widths = np.diff(plan.bounds)
    assert widths.max() - widths.min() <= 1  # even counts: even slabs
    # a slab reads its own planes and 8 beyond each face (the whole grid's ends
    # excepted)
    first = np.maximum(plan.bounds[:-1] - 8, 0)
    stop = np.minimum(plan.bounds[1:] + 8, 999)
    np.testing.assert_array_equal(plan.n_centroids, 425_000 * (stop - first))
    np.testing.assert_array_equal(
        plan.device_bytes,
        [
            engine_device_bytes(c, t, grid)
            for c, t in zip(plan.n_centroids, plan.n_triangles)
        ],
    )
    # the fewest slabs: the next even cut with one slab fewer does not fit; a
    # larger budget takes fewer
    assert (
        engine_device_bytes(
            425_000 * (int(np.ceil(999 / (len(plan) - 1))) + 16), 0, grid
        )
        > budget
    )
    coarser = FieldSlabPlan.from_planes(
        centroids, triangles, grid, 0, 8, 2 * budget
    )
    assert coarser.fits and len(coarser) < len(plan)
    # a denser band of planes takes thinner slabs
    dense = centroids.copy()
    dense[400:500] *= 4
    plan_dense = FieldSlabPlan.from_planes(
        dense, dense // 62, grid, 0, 8, budget
    )
    assert plan_dense.fits and len(plan_dense) > len(plan)
    widths = np.diff(plan_dense.bounds)
    inside = [
        w for a, w in zip(plan_dense.bounds[:-1], widths) if 400 <= a < 500
    ]
    assert inside and max(inside) < min(
        w for a, w in zip(plan_dense.bounds[:-1], widths) if a + w <= 300
    )
    # a budget no cut can meet: the plan whose largest slab is smallest,
    # flagged
    tight = FieldSlabPlan.from_planes(
        centroids[:99],
        triangles[:99],
        (500, 1000, 100),
        0,
        8,
        engine_device_bytes(1, 1, (500, 1000, 100)),
    )
    assert not tight.fits and len(tight) >= 1
    with pytest.raises(ValueError):
        FieldSlabPlan.from_planes(
            centroids[:10], triangles[:10], grid, 0, 8, budget
        )


def test_the_field_by_slabs_refuses_what_the_field_refuses(shape):
    from polnet.sample.membranes.tiling import distance_field_by_slabs

    for kwargs in (
        {"edge_a": 0.0},
        {"bound_a": -1.0},
        {"backend": "tpu"},
        {"axis": 3},
    ):
        with pytest.raises(ValueError):
            distance_field_by_slabs(shape, **{"backend": "cpu", **kwargs})
    flat = ScalarField(
        values=np.ones((6, 6, 6)), origin=np.zeros(3), spacing=SPACING
    )
    with pytest.raises(ValueError, match="no zero level set"):
        distance_field_by_slabs(flat, backend="cpu")


# --- the GPU: frozen ghosts and the equivalence of forces --------------------


def _gpu_or_skip():
    pytest.importorskip("warp")
    from polnet.sample.membranes import packing_gpu

    reason = packing_gpu.unavailable_reason()
    if reason is not None:
        pytest.skip(f"GPU backend unavailable: {reason}")
    return packing_gpu


def test_the_gpu_crop_is_the_cpu_crop_bit_for_bit(shape, field, mesh, placed):
    _gpu_or_skip()
    plan = BlockPlan.from_grid(
        field.origin,
        field.spacing,
        field.values.shape,
        placed[4],
        n_blocks=3,
        axis=2,
    )
    for block in plan:
        box = plan.crop_bounds(block)
        kw = dict(bound_a=BOUND, mesh=mesh)
        cpu = crop_distance_field(shape, *box, **kw)
        gpu = crop_distance_field(shape, *box, backend="gpu", **kw)
        assert np.array_equal(gpu.values, cpu.values) and np.array_equal(
            gpu.offset, cpu.offset
        )
        lo, hi = plan.crop_bounds(block)
        assert np.array_equal(
            gpu.values,
            field.values[lo[2] : hi[2], lo[1] : hi[1], lo[0] : hi[0]],
        )


def _global_first_iteration(packing_gpu, placed, geom, cutoff, params):
    """Return the global engine's first iteration and its state after one move.

    The first iteration gives the forces, torques, energies and flags.
    """
    local, axes, conformer, rotations, anchors, leaflet = placed
    engine = packing_gpu._Engine(
        local, axes, conformer, rotations, anchors, leaflet, geom
    )
    engine.pose()
    energy, fractions = engine.forces(cutoff)
    first = dict(
        force=engine.force.numpy(),
        torque=engine.torque.numpy(),
        energy=engine.energy.numpy(),
        hits_lo=engine.hits_lo.numpy(),
        hits_hi=engine.hits_hi.numpy(),
        total=energy,
        fractions=fractions,
    )
    engine.move(params)
    moved = (engine.anchors_d.numpy(), engine.rotations_d.numpy())
    origin = np.array([engine.origin[0], engine.origin[1], engine.origin[2]])
    return first, moved, origin


def test_a_block_with_frozen_ghosts_gives_its_own_lipids_the_global_forces(
    shape, field, mesh, placed
):
    """The central check of the tiling.

    Per own lipid, the global run's first iteration, bit for bit.
    """
    packing_gpu = _gpu_or_skip()
    local, axes, conformer, rotations, anchors, leaflet = placed
    geom = lp.packing_geometry(field, OFFSET)
    params = PackingParams()
    cutoff = params.rc_schedule[0][0]
    first, (moved_anchors, moved_rotations), origin = _global_first_iteration(
        packing_gpu, placed, geom, cutoff, params
    )
    for axis in (0, 2):
        plan = BlockPlan.from_grid(
            field.origin,
            field.spacing,
            field.values.shape,
            anchors,
            n_blocks=4,
            axis=axis,
        )
        own_energy, own_hits = 0.0, np.zeros(2)
        for block in plan:
            assert block.n_ghost > 0
            conf_b, rot_b, anc_b, leaf_b = block.arrays(
                conformer, rotations, anchors, leaflet
            )
            crop = crop_distance_field(
                shape, *plan.crop_bounds(block), bound_a=BOUND, mesh=mesh
            )
            geom_b = lp.packing_geometry(crop, OFFSET)
            engine = packing_gpu._Engine(
                local,
                axes,
                conf_b,
                rot_b,
                anc_b,
                leaf_b,
                geom_b,
                frozen=block.frozen,
                origin=origin,
            )
            assert (
                engine.n_own == block.n_own
                and engine.n_lipids == block.n_own + block.n_ghost
            )
            engine.pose()
            energy, fractions = engine.forces(cutoff)
            own = ~block.frozen
            ids = block.members[own]
            for key in ("force", "torque", "energy", "hits_lo", "hits_hi"):
                mine = getattr(engine, key).numpy()
                assert np.array_equal(mine[own], first[key][ids]), (
                    axis,
                    block.index,
                    key,
                )
                if key in ("energy", "hits_lo", "hits_hi"):
                    assert not mine[~own].any()  # the ghosts count for nothing
            assert energy == pytest.approx(
                float(first["energy"][ids].sum()), rel=1e-12
            )
            own_energy += energy
            own_hits += (
                np.array([fractions[2.0], fractions[3.0]]) * engine.n_own_atoms
            )
            # the pose update on the cropped field: the global one for the own
            # lipids, nothing for the ghosts
            engine.move(params)
            assert np.array_equal(
                engine.anchors_d.numpy()[own], moved_anchors[ids]
            )
            assert np.array_equal(
                engine.rotations_d.numpy()[own], moved_rotations[ids]
            )
            assert np.array_equal(engine.anchors_d.numpy()[~own], anc_b[~own])
            assert np.array_equal(
                engine.rotations_d.numpy()[~own], rot_b[~own]
            )
        # the blocks' own shares add up to the global energy and overlap
        # fractions
        assert own_energy == pytest.approx(first["total"], rel=1e-12)
        n_atoms = len(anchors) * local.shape[1]
        assert own_hits[0] / n_atoms == pytest.approx(
            first["fractions"][2.0], abs=1e-12
        )
        assert own_hits[1] / n_atoms == pytest.approx(
            first["fractions"][3.0], abs=1e-12
        )


def test_a_halo_shorter_than_the_lipids_reach_loses_neighbours(field, placed):
    """The check has teeth: a 20 A halo changes the forces.

    With it, own lipids near a slab face lose foreign atoms and their
    forces change.
    """
    packing_gpu = _gpu_or_skip()
    local, axes, conformer, rotations, anchors, leaflet = placed
    geom = lp.packing_geometry(field, OFFSET)
    params = PackingParams()
    cutoff = params.rc_schedule[0][0]
    first, _, origin = _global_first_iteration(
        packing_gpu, placed, geom, cutoff, params
    )
    reach = float(np.linalg.norm(local, axis=2).max())
    short = 20.0
    assert short < max(2.0 * reach + cutoff, params.context_radius_a)
    plan = BlockPlan.from_grid(
        field.origin,
        field.spacing,
        field.values.shape,
        anchors,
        n_blocks=4,
        axis=0,
        halo_a=short,
    )
    n_lost = 0
    for block in plan:
        conf_b, rot_b, anc_b, leaf_b = block.arrays(
            conformer, rotations, anchors, leaflet
        )
        engine = packing_gpu._Engine(
            local,
            axes,
            conf_b,
            rot_b,
            anc_b,
            leaf_b,
            geom,
            frozen=block.frozen,
            origin=origin,
        )
        engine.pose()
        engine.forces(cutoff)
        own = ~block.frozen
        ids = block.members[own]
        differs = ~(engine.force.numpy()[own] == first["force"][ids]).all(
            axis=1
        )
        n_lost += int(differs.sum())
        # every lipid that lost a neighbour sits within the lipids' reach of a
        # slab face beyond the short halo
        x = anchors[ids, plan.axis]
        edge = np.minimum(np.abs(x - block.lo), np.abs(x - block.hi))
        assert (edge[differs] <= 2.0 * reach + cutoff - short).all()
    assert n_lost > 0


def test_frozen_ghosts_push_but_never_move_swap_or_count(field, placed):
    packing_gpu = _gpu_or_skip()
    local, axes, conformer, rotations, anchors, leaflet = placed
    geom = lp.packing_geometry(field, OFFSET)
    params = PackingParams(**FAST)
    plan = BlockPlan.from_grid(
        field.origin,
        field.spacing,
        field.values.shape,
        anchors,
        n_blocks=2,
        axis=0,
    )
    block = plan.blocks[0]
    conf_b, rot_b, anc_b, leaf_b = block.arrays(
        conformer, rotations, anchors, leaflet
    )
    frozen = block.frozen
    rot, anc, conf, history = packing_gpu.relax_rigid_gpu(
        local, axes, conf_b, rot_b, anc_b, leaf_b, geom, params, frozen=frozen
    )
    # the ghosts come back as they went in; the own lipids moved and some
    # swapped
    np.testing.assert_array_equal(anc[frozen], anc_b[frozen])
    np.testing.assert_array_equal(rot[frozen], rot_b[frozen])
    np.testing.assert_array_equal(conf[frozen], conf_b[frozen])
    assert (
        np.abs(anc[~frozen] - anc_b[~frozen]).max(axis=1) > 0.0
    ).mean() > 0.9
    assert (
        0 < (conf[~frozen] != conf_b[~frozen]).sum()
        and sum(h["n_swapped"] for h in history) > 0
    )
    assert history[-1]["energy"] < history[0]["energy"]
    # the statistics are the own lipids': count, fractions over own atoms, tilt
    # and depth over own lipids
    stats = packing_gpu.geometry_stats_gpu(
        local, axes, conf, rot, anc, leaf_b, geom, frozen=frozen
    )
    assert stats["n_lipids"] == block.n_own
    own_only = packing_gpu.geometry_stats_gpu(
        local,
        axes,
        conf[~frozen],
        rot[~frozen],
        anc[~frozen],
        leaf_b[~frozen],
        geom,
    )
    for key in (
        "tilt_mean_deg",
        "tilt_p95_deg",
        "tilt_max_deg",
        "P_depth_sd_A",
        "P_depth_max_dev_A",
    ):
        assert stats[key] == pytest.approx(own_only[key], rel=1e-9), key
    # the ghosts push: the own lipids near them see more overlap than without
    # them
    assert stats["overlap_lt_3A"] > own_only["overlap_lt_3A"]
    # without a mask the engine is the global one: the same bits as a run
    # without the argument
    plain = packing_gpu.relax_rigid_gpu(
        local, axes, conf_b, rot_b, anc_b, leaf_b, geom, params
    )
    masked = packing_gpu.relax_rigid_gpu(
        local,
        axes,
        conf_b,
        rot_b,
        anc_b,
        leaf_b,
        geom,
        params,
        frozen=np.zeros(len(anc_b), dtype=bool),
    )
    for a, b in zip(plain[:3], masked[:3]):
        np.testing.assert_array_equal(a, b)
    assert plain[3] == masked[3]


# --- the sampling by blocks --------------------------------------------------


def test_the_plan_can_be_made_before_the_lipids_and_filled_later():
    rng = np.random.default_rng(5)
    shape, origin = (20, 30, 50), np.array([-7.0, 3.0, 11.0])
    anchors = origin + rng.uniform(-5.0, 495.0, size=(3000, 3)) * np.array(
        [1.0, 0.58, 0.38]
    )
    empty = BlockPlan.from_grid(
        origin, SPACING, shape, n_blocks=4, halo_a=35.0
    )
    assert empty.n_lipids == 0 and all(
        b.n_own == 0 and b.n_ghost == 0 for b in empty
    )
    filled = empty.with_anchors(anchors)
    direct = BlockPlan.from_grid(
        origin, SPACING, shape, anchors, n_blocks=4, halo_a=35.0
    )
    assert filled.summary() == direct.summary()
    for a, b in zip(filled, direct):
        np.testing.assert_array_equal(a.own, b.own)
        np.testing.assert_array_equal(a.ghost, b.ghost)
        assert (a.node_lo, a.node_hi, a.lo, a.hi) == (
            b.node_lo,
            b.node_hi,
            b.lo,
            b.hi,
        )
    # which slab a coordinate falls in, and how far it is from the nearest seam
    x = anchors[:, 0]
    block_of = filled.block_of(x)
    for b, block in enumerate(filled):
        np.testing.assert_array_equal(
            np.sort(np.flatnonzero(block_of == b)), block.own
        )
    seams = np.array([b.hi for b in filled.blocks[:-1]])
    np.testing.assert_allclose(
        filled.seam_distance(x),
        np.abs(x[:, None] - seams[None, :]).min(axis=1),
    )
    assert np.isinf(
        BlockPlan.from_grid(origin, SPACING, shape, n_blocks=1).seam_distance(
            x
        )
    ).all()
    # the ghosts re-derived from moved anchors, the ownership kept
    moved = anchors.copy()
    moved[filled.blocks[1].own[:5], 0] = (
        filled.blocks[2].hi + 1.0
    )  # five lipids of slab 1 slide far into slab 2
    refreshed = filled.with_ghosts([b.own for b in filled], moved)
    for a, b in zip(refreshed, filled):
        np.testing.assert_array_equal(a.own, b.own)
    assert np.isin(filled.blocks[1].own[:5], refreshed.blocks[2].ghost).all()
    assert not np.isin(
        filled.blocks[1].own[:5], refreshed.blocks[0].ghost
    ).any()
    # with unmoved anchors the ghosts are the plan's own
    again = filled.with_ghosts([b.own for b in filled], anchors)
    for a, b in zip(again, filled):
        np.testing.assert_array_equal(a.ghost, b.ghost)


def test_a_field_crop_is_the_meshed_crop_and_its_normals_the_global_ones(
    shape, field, mesh, placed
):
    from polnet.sample.membranes.field import gradient_normals_at

    anchors = placed[4]
    plan = BlockPlan.from_grid(
        field.origin,
        field.spacing,
        field.values.shape,
        anchors,
        n_blocks=3,
        axis=0,
    )
    for block in plan:
        lo, hi = plan.crop_bounds(block)
        sliced = FieldCrop.from_field(field, lo, hi)
        meshed = crop_distance_field(shape, lo, hi, bound_a=BOUND, mesh=mesh)
        assert np.array_equal(sliced.values, meshed.values) and np.array_equal(
            sliced.offset, meshed.offset
        )
        assert sliced.global_shape == meshed.global_shape and np.array_equal(
            sliced.global_origin, meshed.global_origin
        )
        own = anchors[block.own]
        assert np.array_equal(
            sliced.normals_at(own), gradient_normals_at(field, own)
        )
    with pytest.raises(ValueError):
        FieldCrop.from_field(field, (0, 0, 0), (N_NODES + 1, 4, 4))
    # a point whose stencil leaves the crop's interior is refused, not read off
    # a clamped face
    lo, hi = plan.crop_bounds(plan.blocks[0])
    crop = FieldCrop.from_field(field, lo, hi)
    outside = np.array(
        [[field.origin[0] + field.spacing * (hi[0] + 3), 180.0, 180.0]]
    )
    with pytest.raises(ValueError):
        crop.normals_at(outside)


def test_the_elimination_with_an_empty_prefix_is_the_elimination():
    from polnet.sample.membranes.sampling import (
        _eliminate,
        eliminate_with_prefix,
    )

    rng = np.random.default_rng(11)
    points = rng.uniform(0.0, 100.0, size=(2000, 3)) * np.array(
        [1.0, 1.0, 0.0]
    )
    none = np.zeros(len(points), dtype=bool)
    plain = _eliminate(points, 500, 6.0)
    assert np.array_equal(
        eliminate_with_prefix(points, 500, 6.0, none, ~none), plain
    )
    # with a fixed prefix: the fixed points are never returned, the eligible
    # survivors count n_keep, and no survivor sits closer to a fixed point than
    # the elimination leaves two survivors
    fixed = points[:, 0] < 30.0
    eligible = ~fixed & (points[:, 0] < 80.0)
    survivors = eliminate_with_prefix(points, 300, 6.0, fixed, eligible)
    assert not fixed[survivors].any() and int(eligible[survivors].sum()) == 300
    kept = points[survivors][eligible[survivors]]
    to_fixed = cKDTree(points[fixed]).query(kept)[0]
    among = cKDTree(kept).query(kept, k=2)[0][:, 1]
    assert to_fixed.min() >= 0.9 * among.min()
    # nothing to eliminate: every eligible candidate survives, the fixed ones
    # never
    assert np.array_equal(
        eliminate_with_prefix(points, 5000, 6.0, fixed, eligible),
        np.flatnonzero(~fixed),
    )


def test_the_sampling_by_blocks_hits_every_count_and_seams_as_the_interior(
    field,
):
    from polnet.sample.membranes.sampling import (
        PoissonDiskSampler,
        mesh_area,
        spacing_from_area_per_lipid,
        target_count_for_spacing,
        triangle_areas,
    )
    from polnet.sample.membranes.tiling import (
        sample_by_blocks,
        sample_leaflet_by_blocks,
    )
    from polnet.sample.membranes.field import gradient_normals_at

    spacing = spacing_from_area_per_lipid(AREA)
    plan = BlockPlan.from_grid(
        field.origin, field.spacing, field.values.shape, n_blocks=3, axis=0
    )
    mesh = marching_cubes(field, DEPTH)
    points, block = sample_by_blocks(mesh, plan, spacing, seed=7)
    # slab-major order, every point in its slab, every slab at its area's count
    assert np.array_equal(block, np.sort(block)) and np.array_equal(
        plan.block_of(points[:, 0]), block
    )
    areas = triangle_areas(*mesh)
    centroid = mesh[0][mesh[1]][:, :, 0].mean(axis=1)
    for b, blk in enumerate(plan):
        lo = -np.inf if b == 0 else blk.lo
        hi = np.inf if b == len(plan) - 1 else blk.hi
        expected = int(
            round(
                target_count_for_spacing(
                    areas[(centroid >= lo) & (centroid < hi)].sum(), spacing
                )
            )
        )
        assert int((block == b).sum()) == expected > 100
    n_target = int(round(target_count_for_spacing(mesh_area(mesh), spacing)))
    assert abs(len(points) - n_target) <= len(plan)
    assert len(PoissonDiskSampler().sample(mesh, spacing, seed=7)) == n_target
    # the seams: no point of a slab closer to the previous slab's points than
    # the interior's nearest neighbours
    nn = cKDTree(points).query(points, k=2)[0][:, 1]
    interior = nn[plan.seam_distance(points[:, 0]) > 20.0]
    for b in range(1, len(plan)):
        own, previous = points[block == b], points[block == b - 1]
        assert cKDTree(previous).query(own)[0].min() >= 0.95 * interior.min()
    seam = nn[plan.seam_distance(points[:, 0]) <= 10.0]
    assert abs(np.median(seam) - np.median(interior)) < 0.1 * np.median(
        interior
    )
    # deterministic for a seed, different for another
    again, _ = sample_by_blocks(mesh, plan, spacing, seed=7)
    assert np.array_equal(again, points)
    assert not np.array_equal(
        sample_by_blocks(mesh, plan, spacing, seed=8)[0], points
    )
    # the leaflet function: the same points pushed to the phosphate plane, the
    # tails toward d = 0
    shift = OFFSET - DEPTH
    for iso, sign in ((DEPTH, 1.0), (-DEPTH, -1.0)):
        p, tails, b, area = sample_leaflet_by_blocks(
            field, iso, plan, spacing, 7, shift
        )
        raw, b_raw = sample_by_blocks(
            marching_cubes(field, iso), plan, spacing, seed=7
        )
        normals = gradient_normals_at(field, raw)
        assert np.array_equal(b, b_raw) and area == mesh_area(
            marching_cubes(field, iso)
        )
        np.testing.assert_array_equal(p, raw + sign * shift * normals)
        np.testing.assert_array_equal(tails, -sign * normals)
    # an empty iso-surface is an empty leaflet
    p, tails, b, area = sample_leaflet_by_blocks(
        field, 10.0 * RADIUS, plan, spacing, 7, shift
    )
    assert len(p) == 0 and len(tails) == 0 and len(b) == 0 and area == 0.0


# --- the selection in context by blocks --------------------------------------


def test_the_selection_by_blocks_is_the_sequence_on_the_slab_major_list(
    popc_ensemble, field
):
    """The selection by blocks equals the sequence, bit for bit.

    Both leaflets, against ``_place_leaflet_in_context`` on the same list.
    """
    _gpu_or_skip()
    from polnet.sample.membranes.placement import (
        _place_leaflet_in_context,
        finite_normal_mask,
    )
    from polnet.sample.membranes.sampling import spacing_from_area_per_lipid
    from polnet.sample.membranes.tiled import select_leaflet_by_blocks
    from polnet.sample.membranes.tiling import sample_leaflet_by_blocks

    ensemble = tuple(popc_ensemble)
    spacing = spacing_from_area_per_lipid(AREA)
    plan = BlockPlan.from_grid(
        field.origin, field.spacing, field.values.shape, n_blocks=3, axis=0
    )
    params = PackingParams(backend="gpu", n_candidates=12)
    gen_blocks, gen_cpu = lp.lipid_rng(42, 1, 1), lp.lipid_rng(42, 1, 1)
    context_blocks = context_cpu = None
    for iso, seed in ((DEPTH, 1001), (-DEPTH, 1002)):
        points, tails, block, _ = sample_leaflet_by_blocks(
            field, iso, plan, spacing, seed, OFFSET - DEPTH
        )
        assert np.bincount(block).min() > 100
        by_blocks = select_leaflet_by_blocks(
            ensemble,
            points,
            tails,
            block,
            plan,
            gen_blocks,
            params,
            context_blocks,
        )
        sequence = _place_leaflet_in_context(
            ensemble,
            points,
            tails,
            finite_normal_mask(tails),
            gen_cpu,
            PackingParams(n_candidates=12),
            context_cpu,
        )
        for key in (
            "conformer",
            "rotations",
            "anchors",
            "azimuths",
            "point_index",
        ):
            np.testing.assert_array_equal(
                getattr(by_blocks, key), getattr(sequence, key), err_msg=key
            )
        assert (
            by_blocks.selection_backend == "gpu"
            and by_blocks.n_skipped == sequence.n_skipped == 0
        )
        assert gen_blocks.bit_generator.state == gen_cpu.bit_generator.state
        # the context mattered: a selection without the earlier slabs' lipids
        # chooses differently somewhere
        assert len({int(c) for c in by_blocks.conformer}) > 1
        context_blocks, context_cpu = by_blocks, sequence
    # one candidate per site: the first draw, no scoring, the same records
    gen_a, gen_b = lp.lipid_rng(7, 1, 1), lp.lipid_rng(7, 1, 1)
    one = PackingParams(n_candidates=1)
    a = select_leaflet_by_blocks(
        ensemble, points, tails, block, plan, gen_a, one
    )
    b = _place_leaflet_in_context(
        ensemble, points, tails, finite_normal_mask(tails), gen_b, one, None
    )
    np.testing.assert_array_equal(a.conformer, b.conformer)
    np.testing.assert_array_equal(a.rotations, b.rotations)
    # a list that is not slab-major is refused
    with pytest.raises(ValueError):
        select_leaflet_by_blocks(
            ensemble, points, tails, block[::-1], plan, gen_a, params
        )


def test_the_seam_dither_deals_the_near_sites_on_a_ramp_in_a_random_order():
    """The dealing alone (no GPU).

    The ramp, the slabs left whole, the order within a block and the
    width's clip.
    """
    from polnet.sample.membranes.tiled import seam_dither

    plan = BlockPlan.from_grid(
        np.zeros(3), SPACING, (N_NODES,) * 3, n_blocks=3, axis=0
    )
    seams = np.array([b.hi for b in plan.blocks[:-1]])
    x = np.random.default_rng(0).uniform(-20.0, 370.0, 300_000)
    order, block, width = seam_dither(x, plan, 30.0, np.random.default_rng(5))
    assert (
        width == 30.0
        and np.array_equal(np.sort(order), np.arange(len(x)))
        and (np.diff(block) >= 0).all()
    )
    xs = x[order]
    slab = plan.block_of(xs)
    near = plan.seam_distance(xs) < width
    # a site farther than W from every seam stays in its slab; one within W
    # goes to a slab of its nearest seam
    assert np.array_equal(block[~near], slab[~near])
    nearest = np.abs(xs[:, None] - seams[None, :]).argmin(axis=1)
    assert np.isin(block[near] - nearest[near], [0, 1]).all()
    # the chance of the slab above ramps from 0 at W below the seam to 1 at W
    # above: 10 A bins, 4 standard errors
    for k, seam in enumerate(seams):
        s = xs - seam
        for lo in range(-30, 30, 10):
            m = (s >= lo) & (s < lo + 10)
            expected = (lo + 5.0 + width) / (2.0 * width)
            assert abs((block[m] == k + 1).mean() - expected) < 4.0 * np.sqrt(
                expected * (1 - expected) / m.sum()
            )
    # within a block the order is random: no trace of the given order (nor of
    # the coordinate)
    for b in range(len(plan)):
        rows = order[block == b]
        assert abs(np.corrcoef(np.arange(len(rows)), rows)[0, 1]) < 0.02
        assert abs(np.corrcoef(np.arange(len(rows)), x[rows])[0, 1]) < 0.02
    # deterministic for a stream, another for another
    again = seam_dither(x, plan, 30.0, np.random.default_rng(5))
    assert np.array_equal(again[0], order) and np.array_equal(again[1], block)
    assert not np.array_equal(
        seam_dither(x, plan, 30.0, np.random.default_rng(6))[0], order
    )
    # W is clipped to half the thinnest slab (the middle of every slab stays
    # its own); one slab has no seam
    thinnest = min(b.hi - b.lo for b in plan)
    assert (
        seam_dither(x, plan, 500.0, np.random.default_rng(5))[2]
        == 0.5 * thinnest
    )
    one = BlockPlan.from_grid(
        np.zeros(3), SPACING, (N_NODES,) * 3, n_blocks=1, axis=0
    )
    o, b, w = seam_dither(x[:5], one, 30.0, np.random.default_rng(5))
    assert o.tolist() == [0, 1, 2, 3, 4] and b.tolist() == [0] * 5 and w == 0.0
    with pytest.raises(ValueError):
        seam_dither(x, plan, 0.0, np.random.default_rng(5))


@pytest.mark.slow
def test_the_dithered_selection_is_the_sequence_on_the_dithered_list(
    popc_ensemble, field
):
    """Both leaflets, bit for bit, on the dithered list.

    Against ``_place_leaflet_in_context`` on the same list, with the
    windows widened.
    """
    _gpu_or_skip()
    from polnet.sample.membranes.placement import (
        _place_leaflet_in_context,
        finite_normal_mask,
    )
    from polnet.sample.membranes.sampling import spacing_from_area_per_lipid
    from polnet.sample.membranes.tiled import (
        place_bilayer_by_blocks,
        seam_dither,
        select_leaflet_by_blocks,
    )
    from polnet.sample.membranes.tiling import sample_leaflet_by_blocks

    ensemble = tuple(popc_ensemble)
    spacing = spacing_from_area_per_lipid(AREA)
    plan = BlockPlan.from_grid(
        field.origin, field.spacing, field.values.shape, n_blocks=3, axis=0
    )
    params = PackingParams(backend="gpu", n_candidates=12)
    gen_blocks, gen_cpu, gen_narrow = (
        lp.lipid_rng(42, 1, 1),
        lp.lipid_rng(42, 1, 1),
        lp.lipid_rng(42, 1, 1),
    )
    context_blocks = context_cpu = context_narrow = None
    n_narrow = 0
    for iso, seed in ((DEPTH, 1001), (-DEPTH, 1002)):
        points, tails, _, _ = sample_leaflet_by_blocks(
            field, iso, plan, spacing, seed, OFFSET - DEPTH
        )
        order, block, width = seam_dither(
            points[:, 0], plan, 40.0, np.random.default_rng(seed)
        )
        points, tails = points[order], tails[order]
        assert (block != plan.block_of(points[:, 0])).sum() > 100
        by_blocks = select_leaflet_by_blocks(
            ensemble,
            points,
            tails,
            block,
            plan,
            gen_blocks,
            params,
            context_blocks,
            spread_a=width,
        )
        sequence = _place_leaflet_in_context(
            ensemble,
            points,
            tails,
            finite_normal_mask(tails),
            gen_cpu,
            PackingParams(n_candidates=12),
            context_cpu,
        )
        for key in (
            "conformer",
            "rotations",
            "anchors",
            "azimuths",
            "point_index",
        ):
            np.testing.assert_array_equal(
                getattr(by_blocks, key), getattr(sequence, key), err_msg=key
            )
        assert gen_blocks.bit_generator.state == gen_cpu.bit_generator.state
        # the slab's own windows miss the context of the sites dealt across a
        # seam: the choices differ somewhere
        narrow = select_leaflet_by_blocks(
            ensemble,
            points,
            tails,
            block,
            plan,
            gen_narrow,
            params,
            context_narrow,
        )
        n_narrow += int((narrow.conformer != sequence.conformer).sum())
        context_blocks, context_cpu, context_narrow = (
            by_blocks,
            sequence,
            narrow,
        )
    assert n_narrow > 0
    # the placement by blocks: the dither's draws leave the caller's generator
    # where it is without them; the same sites, the same anchors at the
    # sampler's point index, other choices; the record of the dealing
    kwargs = dict(
        offset=OFFSET,
        area_per_lipid_a2=AREA,
        sampling_depth_a=DEPTH,
        packing=params,
    )
    gen_off, gen_on = lp.lipid_rng(7, 1, 1), lp.lipid_rng(7, 1, 1)
    off = place_bilayer_by_blocks(
        field, ensemble, plan, rng=gen_off, seam_dither_a=0.0, **kwargs
    )
    on = place_bilayer_by_blocks(field, ensemble, plan, rng=gen_on, **kwargs)
    assert gen_off.bit_generator.state == gen_on.bit_generator.state
    for a, b in ((off.outer, on.outer), (off.inner, on.inner)):
        np.testing.assert_array_equal(a.point_index, np.arange(len(a)))
        rows = np.argsort(b.point_index)
        np.testing.assert_array_equal(b.point_index[rows], a.point_index)
        np.testing.assert_array_equal(b.anchors[rows], a.anchors)
        assert (b.conformer[rows] != a.conformer).mean() > 0.5
    thinnest = min(b.hi - b.lo for b in plan)
    assert off.tiling == {
        "seam_dither": dict(width_a=0.0, n_in_window=[0, 0], n_moved=[0, 0])
    }
    dealt = on.tiling["seam_dither"]
    assert (
        dealt["width_a"] == 0.5 * thinnest
        and len(dealt["n_in_window"]) == len(dealt["n_moved"]) == 2
    )
    assert all(
        0 < m < n for m, n in zip(dealt["n_moved"], dealt["n_in_window"])
    )


# --- the relaxation by blocks ------------------------------------------------


def test_one_block_relaxes_as_the_global_run_and_stats_keep_the_global_order(
    field, placed
):
    """``relax_by_blocks`` on a single slab is ``relax_rigid_gpu``.

    The per-lipid statistics of blocks are a global engine's.
    """
    packing_gpu = _gpu_or_skip()
    from polnet.sample.membranes.tiled import (
        _aggregate,
        block_lipid_stats,
        relax_by_blocks,
    )

    local, axes, conformer, rotations, anchors, leaflet = placed
    params = PackingParams(**FAST)
    geom = lp.packing_geometry(field, OFFSET)
    single = BlockPlan.from_grid(
        field.origin, field.spacing, field.values.shape, anchors, n_blocks=1
    )
    rot_g, anc_g, conf_g, history = packing_gpu.relax_rigid_gpu(
        local, axes, conformer, rotations, anchors, leaflet, geom, params
    )
    rot_1, anc_1, conf_1, record = relax_by_blocks(
        local,
        axes,
        conformer,
        rotations,
        anchors,
        leaflet,
        field,
        OFFSET,
        params,
        single,
        values_at=lp.field_values_at,
    )
    np.testing.assert_array_equal(rot_1, rot_g)
    np.testing.assert_array_equal(anc_1, anc_g)
    np.testing.assert_array_equal(conf_1, conf_g)
    assert record["iterations"] == len(history) == params.n_iterations
    assert record["stages"][0]["energy"][0] == history[0]["energy"]
    assert record["stages"][-1]["energy"][1] == history[-1]["energy"]
    assert record["stages"][0]["blocks"][0]["n_swapped"] == sum(
        h["n_swapped"] for h in history if h["r_c"] == 4.0
    )
    # the per-lipid statistics by blocks are the global engine's, lipid for
    # lipid, and aggregate to its stats
    plan = BlockPlan.from_grid(
        field.origin,
        field.spacing,
        field.values.shape,
        anc_g,
        n_blocks=3,
        axis=0,
    )
    per_block = block_lipid_stats(
        local,
        axes,
        conf_g,
        rot_g,
        anc_g,
        leaflet,
        field,
        OFFSET,
        plan,
        values_at=lp.field_values_at,
        origin=anchors.mean(axis=0),
    )
    whole = packing_gpu._Engine(
        local, axes, conf_g, rot_g, anc_g, leaflet, geom
    ).lipid_stats()
    for key in whole:
        np.testing.assert_array_equal(per_block[key], whole[key], err_msg=key)
    stats = packing_gpu.geometry_stats_gpu(
        local, axes, conf_g, rot_g, anc_g, leaflet, geom
    )
    aggregated = _aggregate(per_block)
    for key, value in stats.items():
        assert aggregated[key] == pytest.approx(
            value, rel=1e-9, abs=1e-12
        ), key


def test_the_placement_by_blocks_takes_one_lipid_as_an_ensemble_of_one(
    popc_ensemble, field
):
    """A single ``Lipid`` with a packing is placed as its one-element list."""
    _gpu_or_skip()
    from polnet.sample.membranes.tiled import place_bilayer_by_blocks

    params = PackingParams(backend="gpu", n_candidates=10, **FAST)
    plan = BlockPlan.from_grid(
        field.origin, field.spacing, field.values.shape, n_blocks=3, axis=0
    )
    one = popc_ensemble[0]
    placed = [
        place_bilayer_by_blocks(
            field,
            lipid,
            plan,
            offset=OFFSET,
            area_per_lipid_a2=AREA,
            sampling_depth_a=DEPTH,
            rng=lp.lipid_rng(42, 1, 1),
            packing=params,
        )
        for lipid in (one, [one])
    ]
    assert len(placed[0]) == len(placed[1]) > 3500
    for alone, listed in zip(
        (placed[0].outer, placed[0].inner), (placed[1].outer, placed[1].inner)
    ):
        assert not alone.conformer.any()
        np.testing.assert_array_equal(alone.conformer, listed.conformer)
        np.testing.assert_array_equal(alone.anchors, listed.anchors)
        np.testing.assert_array_equal(alone.point_index, listed.point_index)


@pytest.mark.slow
def test_the_relaxation_by_blocks_packs_the_seams_as_the_interior(
    popc_ensemble, field
):
    """Packing by blocks on the r = 100 A sphere (3 slabs, fast schedule).

    Invariants near the global run's, a flat seam profile, a full record.
    """
    _gpu_or_skip()
    from polnet.sample.membranes.tiled import (
        SEAM_STRATA_A,
        pack_leaflets_by_blocks,
        place_bilayer_by_blocks,
    )

    params = PackingParams(backend="gpu", n_candidates=10, **FAST)
    plan = BlockPlan.from_grid(
        field.origin, field.spacing, field.values.shape, n_blocks=3, axis=0
    )
    placed = place_bilayer_by_blocks(
        field,
        popc_ensemble,
        plan,
        offset=OFFSET,
        area_per_lipid_a2=AREA,
        sampling_depth_a=DEPTH,
        rng=lp.lipid_rng(42, 1, 1),
        packing=params,
    )
    assert (
        placed.outer.selection_backend
        == placed.inner.selection_backend
        == "gpu"
    )
    assert placed.packing is None and len(placed) > 3500
    # without the seam pass: the schedule alone, comparable to the global run
    # of the same schedule
    packed = pack_leaflets_by_blocks(
        placed,
        popc_ensemble,
        field,
        OFFSET,
        params,
        plan,
        values_at=lp.field_values_at,
        seam_iterations=0,
    )
    record = packed.packing
    assert (
        record["applied"]
        and record["backend_used"] == "gpu"
        and record["n_lipids"] == len(placed)
    )
    tiled = record["tiling"]
    assert (
        record["iterations"] == params.n_iterations
        and record["swap_sweeps"] == 2
    )
    assert tiled["seam_pass"] == dict(
        iterations=0, half_width_a=None, n_strips=0
    )
    assert (
        tiled["n_blocks"] == 3
        and tiled["axis"] == "x"
        and tiled["halo_a"] == DEFAULT_HALO_A
    )
    assert len(tiled["stages"]) == 2 and all(
        len(s["blocks"]) == 3 and not s["seam_pass"] for s in tiled["stages"]
    )
    assert [s["rounds"] for s in tiled["stages"]] == [1, 1] and tiled[
        "round_iterations"
    ] == 20  # 5 and 10 iterations
    assert sum(b["n_own"] for b in tiled["blocks"]) == len(placed) and all(
        b["n_ghost"] > 0 for b in tiled["blocks"]
    )
    assert record["energy"][1] < record["energy"][0]
    # with the seam pass: the strips about the two seams (clipped to half a
    # slab), both sides live, more iterations
    with_seams = pack_leaflets_by_blocks(
        placed,
        popc_ensemble,
        field,
        OFFSET,
        params,
        plan,
        values_at=lp.field_values_at,
        seam_iterations=10,
        seam_half_width_a=100.0,
    )
    seam_record = with_seams.packing["tiling"]
    assert (
        with_seams.packing["iterations"] == params.n_iterations + 10
        and with_seams.packing["swap_sweeps"] == 2
    )
    thinnest = min(b.hi - b.lo for b in plan)
    assert seam_record["seam_pass"] == dict(
        iterations=10, half_width_a=0.5 * thinnest, n_strips=2
    )
    assert [len(s["blocks"]) for s in seam_record["stages"]] == [3, 3, 2]
    assert [s["seam_pass"] for s in seam_record["stages"]] == [
        False,
        False,
        True,
    ]
    strips = seam_record["stages"][-1]["blocks"]
    assert all(
        0 < b["n_own"] < len(placed) / 2 and b["n_ghost"] > 0 for b in strips
    )
    assert (
        with_seams.packing["after"]["overlap_lt_2A"]
        <= record["after"]["overlap_lt_2A"]
    )
    for leaflet_placement, sign in (
        (with_seams.outer, 1.0),
        (with_seams.inner, -1.0),
    ):
        assert (
            abs(
                lp.field_values_at(field, leaflet_placement.anchors).mean()
                - sign * OFFSET
            )
            < 0.02
        )
    # the global run of the same placement, as a reference for the statistics
    global_run = lp.place_lipids(
        field,
        popc_ensemble,
        offset_a=OFFSET,
        area_per_lipid_a2=AREA,
        sampling_depth_a=DEPTH,
        rng=lp.lipid_rng(42, 1, 1),
        packing=params,
    )
    after, reference = record["after"], global_run.packing["after"]
    assert after["overlap_lt_2A"] < 0.5 * record["before"]["overlap_lt_2A"]
    assert abs(after["overlap_lt_2A"] - reference["overlap_lt_2A"]) < 0.01
    assert abs(after["overlap_lt_3A"] - reference["overlap_lt_3A"]) < 0.02
    assert abs(after["tilt_mean_deg"] - reference["tilt_mean_deg"]) < 1.0
    assert after["tilt_max_deg"] <= params.tilt_max_deg + 1e-6
    assert after["P_depth_max_dev_A"] <= params.normal_freedom_a + 1e-6
    # the leaflets recentred on the membrane's means: both leaflet means back
    # on their level sets
    for leaflet_placement, sign in ((packed.outer, 1.0), (packed.inner, -1.0)):
        depth = lp.field_values_at(field, leaflet_placement.anchors)
        assert abs(depth.mean() - sign * OFFSET) < 0.02
    # the seam profile: every populated stratum within a factor of the interior
    # (a failed halo is two orders)
    profile = tiled["seam_profile"]
    assert [row["lo_a"] for row in profile] == list(SEAM_STRATA_A[:-1])
    populated = [row for row in profile if row["n"] >= 100]
    interior = populated[-1]["overlap_lt_2A"]
    for row in populated[:3]:
        assert row["overlap_lt_2A"] <= 2.0 * interior + 0.005, row
        assert abs(row["tilt_mean_deg"] - populated[-1]["tilt_mean_deg"]) < 1.5
    # every lipid is a record of the leaflet it came from, in placement order
    assert len(packed.outer) == len(placed.outer) and len(packed.inner) == len(
        placed.inner
    )
    np.testing.assert_array_equal(
        packed.outer.point_index, placed.outer.point_index
    )
    assert (
        np.abs(packed.outer.anchors - placed.outer.anchors).max(axis=1) > 0.0
    ).mean() > 0.9


@pytest.mark.parametrize("order", ["sequential", "redblack"])
@pytest.mark.slow
def test_slabs_the_membrane_leaves_empty_are_passed_over(
    popc_ensemble, field, order
):
    """12 slabs along x on the r = 100 A sphere: empty end slabs are skipped.

    The two slabs at either end own no lipid (the outer two hold ghosts
    only).
    """
    _gpu_or_skip()
    from polnet.sample.membranes.tiled import (
        pack_leaflets_by_blocks,
        place_bilayer_by_blocks,
    )

    params = PackingParams(backend="gpu", n_candidates=10, **FAST)
    plan = BlockPlan.from_grid(
        field.origin, field.spacing, field.values.shape, n_blocks=12, axis=0
    )
    placed = place_bilayer_by_blocks(
        field,
        popc_ensemble,
        plan,
        offset=OFFSET,
        area_per_lipid_a2=AREA,
        sampling_depth_a=DEPTH,
        rng=lp.lipid_rng(42, 1, 1),
        packing=params,
    )
    anchors = np.concatenate([placed.outer.anchors, placed.inner.anchors])
    own = [block.n_own for block in plan.with_anchors(anchors)]
    assert own[:2] == [0, 0] and own[-2:] == [0, 0] and min(own[2:-2]) > 0
    packed = pack_leaflets_by_blocks(
        placed,
        popc_ensemble,
        field,
        OFFSET,
        params,
        plan,
        values_at=lp.field_values_at,
        order=order,
    )
    record = packed.packing
    assert (
        record["applied"]
        and record["n_lipids"] == len(placed) == record["after"]["n_lipids"]
    )
    for stage in record["tiling"]["stages"]:
        assert [row["index"] for row in stage["blocks"]] == list(range(12))
        for row in stage["blocks"]:
            assert (row["first"] is None) == (row["n_own"] == 0)
    assert record["after"]["overlap_lt_2A"] < record["before"]["overlap_lt_2A"]
    moved = np.concatenate([packed.outer.anchors, packed.inner.anchors])
    assert (np.abs(moved - anchors).max(axis=1) > 0.0).mean() > 0.9


# --- the order of the blocks in a round: sequential and red-black ------------


def test_a_red_black_round_runs_evens_then_odds_and_finds_same_colour_ghosts(
    field, placed
):
    """The phases of a round and the check of the colours (no GPU needed).

    The check keeps the blocks of a colour independent.
    """
    from polnet.sample.membranes.tiled import _colour_conflicts, _round_phases

    assert _round_phases(5, "sequential") == [[0, 1, 2, 3, 4]]
    assert _round_phases(5, "sequential", reverse=True) == [[4, 3, 2, 1, 0]]
    assert _round_phases(5, "redblack") == [[0, 2, 4], [1, 3]]
    assert _round_phases(5, "redblack", reverse=True) == [[3, 1], [4, 2, 0]]
    assert _round_phases(1, "redblack") == [[0]] and _round_phases(
        2, "redblack"
    ) == [[0], [1]]
    with pytest.raises(ValueError):
        _round_phases(3, "diagonal")
    anchors = placed[4]
    # slabs thicker than the halo: a block's ghosts are its neighbours', of the
    # other colour
    thick = BlockPlan.from_grid(
        field.origin,
        field.spacing,
        field.values.shape,
        anchors,
        n_blocks=3,
        axis=0,
    )
    assert all(
        _colour_conflicts(thick, phase) == []
        for phase in _round_phases(len(thick), "redblack")
    )
    # slabs thinner than the halo: a block's halo reaches the next block of its
    # colour, and the check finds every such ghost
    thin = BlockPlan.from_grid(
        field.origin,
        field.spacing,
        field.values.shape,
        anchors,
        n_blocks=8,
        axis=0,
    )
    assert max(b.hi - b.lo for b in thin) < thin.halo_a
    owner = np.empty(len(anchors), dtype=np.int64)
    for block in thin:
        owner[block.own] = block.index
    found = 0
    for phase in _round_phases(len(thin), "redblack"):
        conflicts = {c["block"]: c for c in _colour_conflicts(thin, phase)}
        for b in phase:
            same = owner[thin.blocks[b].ghost]
            same = same[np.isin(same, [c for c in phase if c != b])]
            if same.size:
                found += 1
                assert conflicts[b]["n_ghosts"] == same.size and conflicts[b][
                    "owners"
                ] == sorted(set(same.tolist()))
            else:
                assert b not in conflicts
    assert found > 0


@pytest.mark.slow
def test_the_red_black_order_packs_the_blocks_of_a_colour_independently(
    field, placed, monkeypatch
):
    """r = 100 A sphere, 4 slabs, fast schedule: red-black order.

    Red-black is not the sequential sweep, but the order within a colour
    changes no bit.
    """
    _gpu_or_skip()
    from polnet.sample.membranes import tiled

    local, axes, conformer, rotations, anchors, leaflet = placed
    params = PackingParams(backend="gpu", **FAST)

    def relax(plan, order):
        return tiled.relax_by_blocks(
            local,
            axes,
            conformer,
            rotations,
            anchors,
            leaflet,
            field,
            OFFSET,
            params,
            plan,
            values_at=lp.field_values_at,
            order=order,
        )

    four = BlockPlan.from_grid(
        field.origin,
        field.spacing,
        field.values.shape,
        anchors,
        n_blocks=4,
        axis=0,
    )
    red_black, sequential = relax(four, "redblack"), relax(four, "sequential")
    assert (
        red_black[3]["order"] == "redblack"
        and sequential[3]["order"] == "sequential"
    )
    assert (
        red_black[3]["colour_conflicts"]
        == []
        == sequential[3]["colour_conflicts"]
    )
    assert (
        red_black[3]["iterations"]
        == sequential[3]["iterations"]
        == params.n_iterations
    )
    # the order across the colours matters ...
    assert not np.array_equal(red_black[1], sequential[1])
    # ... the order within a colour does not: its blocks run backwards give the
    # same bits (they could run at once)
    phases = tiled._round_phases
    monkeypatch.setattr(
        tiled,
        "_round_phases",
        lambda n, order, reverse=False: [
            blocks[::-1] for blocks in phases(n, order, reverse)
        ],
    )
    for a, b in zip(relax(four, "redblack")[:3], red_black[:3]):
        np.testing.assert_array_equal(a, b)
    monkeypatch.undo()
    # two slabs: one block per colour, the sequential sweep itself
    two = BlockPlan.from_grid(
        field.origin,
        field.spacing,
        field.values.shape,
        anchors,
        n_blocks=2,
        axis=0,
    )
    for a, b in zip(relax(two, "redblack")[:3], relax(two, "sequential")[:3]):
        np.testing.assert_array_equal(a, b)
    # a halo wider than a slab (100 A over 90 A slabs): the phases that hold
    # same-colour ghosts are recorded (and run in series), every round
    wide = BlockPlan.from_grid(
        field.origin,
        field.spacing,
        field.values.shape,
        anchors,
        n_blocks=4,
        axis=0,
        halo_a=100.0,
    )
    conflicts = relax(wide, "redblack")[3]["colour_conflicts"]
    assert {(c["block"], tuple(c["owners"])) for c in conflicts} >= {
        (0, (2,)),
        (2, (0,)),
    }
    assert {c["stage"] for c in conflicts} == {0, 1} and all(
        c["n_ghosts"] > 0 for c in conflicts
    )


# --- the interface: the .mbs keys, the adapter's routing, the record ---------


def test_the_tiling_keys_and_the_decision_to_tile():
    from polnet.sample.membranes.tiled import MBS_TILING_KEYS, TilingParams

    default = lp.tiling_params({})
    assert (
        default == TilingParams()
        and default.mode == "auto"
        and default.tile_lipids == 2_500_000
    )
    assert (
        default.halo_a == DEFAULT_HALO_A
        and default.axis == "auto"
        and default.axis_index is None
    )
    given = lp.tiling_params(
        {
            "MB_LIPID_TILING": "ON",
            "MB_LIPID_TILE_LIPIDS": 1000,
            "MB_LIPID_TILE_HALO_A": 70,
            "MB_LIPID_TILE_AXIS": "Z",
            "MB_LIPID_TILE_SEAM_ITERATIONS": 0,
        }
    )
    assert (
        given.mode == "on"
        and given.tile_lipids == 1000
        and given.halo_a == 70.0
        and given.axis_index == 2
    )
    assert given.seam_iterations == 0 and given.to_record()["mode"] == "on"
    assert set(MBS_TILING_KEYS) == {
        "MB_LIPID_TILING",
        "MB_LIPID_TILE_LIPIDS",
        "MB_LIPID_TILE_HALO_A",
        "MB_LIPID_TILE_AXIS",
        "MB_LIPID_TILE_ROUND_ITERATIONS",
        "MB_LIPID_TILE_SEAM_ITERATIONS",
        "MB_LIPID_TILE_SEAM_HALF_WIDTH_A",
        "MB_LIPID_TILE_ORDER",
        "MB_LIPID_TILE_SEAM_DITHER",
    }
    assert default.round_iterations == 20 and default.seam_iterations == 0
    assert (
        lp.tiling_params(
            {"MB_LIPID_TILE_ROUND_ITERATIONS": 0}
        ).round_iterations
        == 0
    )
    # the order of the blocks in a round: sequential unless asked
    assert (
        default.order == "sequential"
        and lp.tiling_params({"MB_LIPID_TILE_ORDER": " RedBlack "}).order
        == "redblack"
    )
    # the seam dither of the selection: 60 A unless asked, 0 is none
    assert (
        default.seam_dither_a == 60.0
        and lp.tiling_params({"MB_LIPID_TILE_SEAM_DITHER": 0}).seam_dither_a
        == 0.0
    )
    for bad in (
        {"MB_LIPID_TILING": "maybe"},
        {"MB_LIPID_TILE_AXIS": "w"},
        {"MB_LIPID_TILE_LIPIDS": 0},
        {"MB_LIPID_TILE_HALO_A": -1},
        {"MB_LIPID_TILE_BOGUS": 1},
        {"MB_LIPID_TILE_SEAM_HALF_WIDTH_A": 0},
        {"MB_LIPID_TILE_ROUND_ITERATIONS": -1},
        {"MB_LIPID_TILE_ORDER": "checkerboard"},
        {"MB_LIPID_TILE_SEAM_DITHER": -1},
    ):
        with pytest.raises(ValueError):
            lp.tiling_params(bad)
    # the record round trip; a record without ``order`` reads as the
    # sequential order, one without ``seam_dither_a`` as no dither
    assert TilingParams.from_record(given.to_record()) == given
    partial_record = {
        k: v
        for k, v in TilingParams(mode="on", tile_lipids=1000)
        .to_record()
        .items()
        if k not in ("order", "seam_dither_a")
    }
    assert TilingParams.from_record(partial_record).order == "sequential"
    assert TilingParams.from_record(partial_record).seam_dither_a == 0.0
    with pytest.raises(ValueError):
        TilingParams.from_record({**given.to_record(), "colour": "red"})
    # the decision: auto tiles a GPU-packed membrane over the cap, never a CPU
    # one; on needs the GPU packing
    gpu, cpu = PackingParams(backend="gpu"), PackingParams()
    assert (
        TilingParams().decides_to_tile(3_000_001, gpu)[0]
        and not TilingParams().decides_to_tile(3_000_000, gpu)[0]
    )
    assert (
        not TilingParams().decides_to_tile(10_000_000, cpu)[0]
        and not TilingParams().decides_to_tile(10, None)[0]
    )
    assert TilingParams().decides_to_tile(
        10, PackingParams(backend="gpu", max_lipids=5)
    )[0]
    assert not TilingParams().decides_to_tile(
        10**8, PackingParams(backend="gpu", max_lipids=0)
    )[0]
    assert (
        TilingParams(mode="on").decides_to_tile(10, gpu)[0]
        and not TilingParams(mode="off").decides_to_tile(10**8, gpu)[0]
    )
    with pytest.raises(ValueError):
        TilingParams(mode="on").decides_to_tile(10, cpu)
    assert (
        TilingParams(tile_lipids=1000).n_blocks(2500) == 3
        and TilingParams().n_blocks(0) == 1
    )


@pytest.mark.slow
def test_the_adapter_routes_to_the_blocks_only_when_asked_and_records_it(
    popc_ensemble, field
):
    _gpu_or_skip()
    from polnet.sample.membranes.tiled import (
        TilingParams,
        estimate_lipid_count,
    )

    packing = PackingParams(backend="gpu", n_candidates=10, **FAST)
    kwargs = dict(
        offset_a=OFFSET,
        area_per_lipid_a2=AREA,
        sampling_depth_a=DEPTH,
        packing=packing,
    )
    # the estimate is what the sampler produces
    n_estimated, meshes = estimate_lipid_count(field, DEPTH, AREA)
    plain = lp.place_lipids(
        field,
        popc_ensemble,
        rng=lp.lipid_rng(42, 1, 1),
        packing=None,
        offset_a=OFFSET,
        area_per_lipid_a2=AREA,
        sampling_depth_a=DEPTH,
    )
    assert abs(n_estimated - len(plain)) <= 2 and len(meshes) == 2
    # auto within the cap, and off: the global path, the same bits as without
    # the argument
    reference = lp.place_lipids(
        field, popc_ensemble, rng=lp.lipid_rng(42, 1, 1), **kwargs
    )
    assert reference.tiling is None and "tiled" not in reference.packing
    for tiling in (
        None,
        TilingParams(),
        TilingParams(mode="off"),
    ):
        again = lp.place_lipids(
            field,
            popc_ensemble,
            rng=lp.lipid_rng(42, 1, 1),
            tiling=tiling,
            **kwargs,
        )
        assert again.tiling is None
        for a, b in (
            (again.outer, reference.outer),
            (again.inner, reference.inner),
        ):
            np.testing.assert_array_equal(a.anchors, b.anchors)
            np.testing.assert_array_equal(a.rotations, b.rotations)
            np.testing.assert_array_equal(a.conformer, b.conformer)
        assert again.packing["after"] == reference.packing["after"]
    # on, or auto over the cap: by blocks, with the record
    for tiling, cap in (
        (TilingParams(mode="on", tile_lipids=1500, seam_iterations=0), None),
        (TilingParams(tile_lipids=1500, seam_iterations=0), 1000),
    ):
        params = (
            packing
            if cap is None
            else PackingParams(
                backend="gpu", n_candidates=10, max_lipids=cap, **FAST
            )
        )
        tiled = lp.place_lipids(
            field,
            popc_ensemble,
            rng=lp.lipid_rng(42, 1, 1),
            tiling=tiling,
            **{**kwargs, "packing": params},
        )
        assert (
            tiled.tiling is not None
            and tiled.packing["tiled"]
            and tiled.packing["applied"]
        )
        assert (
            tiled.tiling["n_blocks"] == 3
            and tiled.tiling["params"] == tiling.to_record()
        )
        assert (
            tiled.tiling["order"] == "sequential"
            and tiled.tiling["colour_conflicts"] == []
        )
        assert (
            sum(b["n_own"] for b in tiled.tiling["blocks"]) == len(tiled)
            and abs(len(tiled) - len(plain)) <= 3
        )
        assert (
            "sample_and_select" in tiled.tiling["wall_s"]
            and tiled.tiling["device_used_gib_max"] > 0.0
        )
        assert (
            tiled.outer.selection_backend == "gpu"
            and tiled.packing["selection_backend_used"] == "gpu"
        )
        # the seam dither on by default: its width (clipped to half the
        # thinnest slab) and counts recorded
        assert tiled.tiling["params"]["seam_dither_a"] == 60.0
        assert (
            0.0 < tiled.tiling["seam_dither"]["width_a"] <= 60.0
            and sum(tiled.tiling["seam_dither"]["n_moved"]) > 0
        )
    # the red-black order through the .mbs knob: recorded in the plan's record
    # and in the parameters
    red_black = lp.place_lipids(
        field,
        popc_ensemble,
        rng=lp.lipid_rng(42, 1, 1),
        **kwargs,
        tiling=TilingParams(
            mode="on", tile_lipids=1500, seam_iterations=0, order="redblack"
        ),
    )
    assert (
        red_black.tiling["order"]
        == red_black.tiling["params"]["order"]
        == "redblack"
    )
    assert red_black.tiling["colour_conflicts"] == [] and len(
        red_black
    ) == len(tiled)
    # without the dither: the sampler's slab-major list, recorded as such
    undithered = lp.place_lipids(
        field,
        popc_ensemble,
        rng=lp.lipid_rng(42, 1, 1),
        **kwargs,
        tiling=TilingParams(
            mode="on", tile_lipids=1500, seam_iterations=0, seam_dither_a=0
        ),
    )
    assert undithered.tiling["params"]["seam_dither_a"] == 0.0
    assert undithered.tiling["seam_dither"] == dict(
        width_a=0.0, n_in_window=[0, 0], n_moved=[0, 0]
    )
    np.testing.assert_array_equal(
        undithered.outer.point_index, np.arange(len(undithered.outer))
    )
    assert len(undithered) == len(tiled) and not np.array_equal(
        undithered.outer.conformer, tiled.outer.conformer
    )
    # the registry record drops what differs between two runs of one seed
    record = lp.tiling_record(tiled.tiling)
    assert "wall_s" not in record and "device_used_gib_max" not in record
    assert (
        all("wall_s" not in stage for stage in record["stages"])
        and record["seam_profile"] == tiled.tiling["seam_profile"]
    )
    # a CPU-packed or unpacked membrane is never tiled in auto, and on refuses
    # it
    assert (
        lp.place_lipids(
            field,
            popc_ensemble,
            rng=lp.lipid_rng(42, 1, 1),
            tiling=TilingParams(),
            **{**kwargs, "packing": None},
        ).tiling
        is None
    )
    with pytest.raises(ValueError):
        lp.place_lipids(
            field,
            popc_ensemble,
            rng=lp.lipid_rng(42, 1, 1),
            tiling=TilingParams(mode="on"),
            **{**kwargs, "packing": PackingParams(n_candidates=10, **FAST)},
        )


def test_the_registry_entry_carries_the_tiling_record_only_when_tiled(
    popc_ensemble, tmp_path
):
    from polnet.sample.membranes.placement import (
        BilayerPlacement,
        LeafletPlacement,
    )

    ensemble_path = tmp_path / "ensemble.pdb"
    ensemble_path.write_bytes(b"MODEL 1\nENDMDL\n")
    empty = LeafletPlacement(ensemble=tuple(popc_ensemble))
    geometry = lp.field_geometry(SPACING, (N_NODES,) * 3, None)
    params = {
        "species": "POPC",
        "ensemble": "x.pdb",
        "offset_a": OFFSET,
        "sampling_depth_a": DEPTH,
        "area_per_lipid_a2": AREA,
    }

    def entry(placement):
        return lp.lipid_registry_entry(
            label=1,
            code="popc",
            templates=["popc_c001"],
            d_max_a=40.0,
            d_max_apriori_a=38.0,
            envelope_a=39.0,
            n_components=1,
            placement=placement,
            n_rows=0,
            n_dropped=0,
            geometry=geometry,
            params=params,
            ensemble_path=ensemble_path,
            v_size=SPACING,
            seeds=[1, 1, 1],
        )

    plain = entry(BilayerPlacement(outer=empty, inner=empty))
    assert "tiling" not in plain["lipid"] and "packing" not in plain["lipid"]
    tiled = dict(
        n_blocks=2,
        axis="x",
        halo_a=60.0,
        wall_s={"relax": 1.0},
        device_used_gib_max=3.0,
        stages=[dict(r_c=4.0, wall_s=2.0, blocks=[])],
        seam_profile=[],
    )
    with_record = entry(
        BilayerPlacement(
            outer=empty,
            inner=empty,
            packing=dict(applied=False, wall_s=1.0),
            tiling=tiled,
        )
    )
    assert with_record["lipid"]["tiling"] == dict(
        n_blocks=2,
        axis="x",
        halo_a=60.0,
        stages=[dict(r_c=4.0, blocks=[])],
        seam_profile=[],
    )
    assert with_record["lipid"]["packing"] == dict(applied=False)
