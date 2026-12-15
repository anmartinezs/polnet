"""Analytic signed distance fields: engine-test fixtures.

:func:`build_scalar_field` grids a
:class:`~polnet.sample.membranes.surfaces.Surface`'s own scalar field,
:func:`analytic_signed_distance_field` grids its exact signed distance and
:func:`distance_field_domain` sizes the box both grid. Only the engine tests
import this module; the pipeline's field is
:func:`polnet.sample.membranes.field.mesh_signed_distance_field`.

All lengths are in A.
"""

from collections.abc import Iterator, Sequence

import numpy as np

from polnet.sample.membranes.field import ScalarField, analytic_signed_distance
from polnet.sample.membranes.lipid import DEFAULT_OFFSET_A
from polnet.sample.membranes.surfaces import Surface

# ======================================================================
# the surface-to-field producer of the engine tests
# ======================================================================
# Evaluates an analytic surface's own scalar field ``f`` on a grid. Not a
# distance: see the signed distance fields below for the leaflet geometry.


def build_scalar_field(
    surface: Surface,
    spacing: float,
    margin: float = 0.0,
    *,
    domain: tuple[Sequence[float], Sequence[float]] | None = None,
) -> ScalarField:
    """Grid a surface into a scalar field on a regular isotropic grid.

    The box is the explicit ``domain`` when one is given and
    ``surface.bounds(margin)`` otherwise. Either way the grid covers it with
    ``ceil(extent / spacing) + 1`` points per axis, so the last sample lies on
    or just beyond the ``hi`` corner and the zero crossing is bracketed, and
    ``origin`` is the ``lo`` corner.

    An explicit ``domain`` is a caller-chosen box, passed in and never assumed
    here, independent of the surface's own extent: ``surface.bounds`` is not
    consulted at all. A surface reaching outside the box is simply not
    evaluated there, so :func:`polnet.sample.membranes.field.marching_cubes`
    returns an iso-surface clipped at the box faces and open along them. That
    is expected behaviour, not a defect; nothing caps or closes the mesh.

    Args:
        surface: The surface to evaluate. ``evaluate`` is always used;
            ``bounds`` only on the fallback path, so any ``Surface`` subclass
            works.
        spacing: Isotropic grid spacing in A.
        margin: Padding in A added on every side of the surface's own box.
            Only meaningful on the fallback path; ignored when ``domain`` is
            given.
        domain: Optional ``(lo, hi)`` pair of opposite box corners in A,
            keyword-only. When given, the grid *is* that box.

    Returns:
        A :class:`ScalarField` whose ``values`` satisfy the ``values[k, j, i]``
        mapping documented on the dataclass, in float64.
    """
    lo, hi = surface.bounds(margin) if domain is None else domain
    lo = np.asarray(lo, dtype=np.float64).reshape(3)
    hi = np.asarray(hi, dtype=np.float64).reshape(3)

    n_x, n_y, n_z = (np.ceil((hi - lo) / spacing).astype(int) + 1).tolist()

    coords_x = lo[0] + spacing * np.arange(n_x, dtype=np.float64)
    coords_y = lo[1] + spacing * np.arange(n_y, dtype=np.float64)
    coords_z = lo[2] + spacing * np.arange(n_z, dtype=np.float64)

    # 'ij' indexing over (z, y, x) gives grid_x[k, j, i] == coords_x[i], and
    # likewise for y and z: exactly the values[k, j, i] invariant. Ravel and
    # reshape are both C-order, so the round trip preserves that layout.
    grid_z, grid_y, grid_x = np.meshgrid(
        coords_z, coords_y, coords_x, indexing="ij"
    )
    points = np.stack((grid_x.ravel(), grid_y.ravel(), grid_z.ravel()), axis=1)

    values = np.asarray(surface.evaluate(points), dtype=np.float64)
    values = values.reshape(n_z, n_y, n_x)

    return ScalarField(values=values, origin=lo, spacing=float(spacing))


# ======================================================================
# signed distance fields: the analytic generator
# ======================================================================
# The placement samples each leaflet on the iso-surfaces of a **signed
# distance field** ``d`` -- inner leaflet at ``d = -offset``, outer at
# ``d = +offset``. That only works if ``d`` really is a distance: the scalar
# field ``f`` of a :class:`~polnet.sample.membranes.surfaces.Surface` is
# explicitly *not* one (on the ellipsoid the level set ``f = -19.55`` is
# **empty**, and ``f = +19.55`` sits 777 A from the surface at the long-axis
# tip). :func:`analytic_signed_distance_field` is the test generator of that
# field: a *true* signed distance (``|grad d| = 1`` to rounding), in closed
# form for the sphere and by an exact vectorised root solve for the
# ellipsoid, gridded on the box :func:`distance_field_domain` derives. The
# production route is
# ``polnet.sample.membranes.field.mesh_signed_distance_field``.
#
# The generator returns an ordinary :class:`ScalarField` whose ``values`` are
# signed distances in A, negative inside; the field inherits the cached
# ``grid_gradient``, so :func:`gradient_normals_at` on it returns ``grad d``
# normalised, i.e. the leaflet normal, and :func:`marching_cubes` extracts
# the ``d = +/-offset`` iso-surfaces through its ``isovalue`` argument.
#
# All lengths are in A.

# Grid voxel for the distance field, in A. A measured *requirement*, not a
# preference: the ellipsoid's +/-offset iso-surfaces deviate 1.5-1.9 A from
# the true parallel surface at 10 A against 0.35-0.56 A at 5 A. This is the
# *grid* voxel; the density voxel is a separate knob.
DEFAULT_DISTANCE_VOXEL_A = 5.0

# Smoothing width the grid margin is sized for, in **A** (a length
# rather than a voxel count on purpose). The margin keeps the working shell
# ``|d| <= offset + 3 sigma`` clear of the box faces.
DEFAULT_SMOOTHING_SIGMA_A = 7.5

# Extra voxels added to the grid margin beyond ``offset + 3 sigma``, so the
# working shell is not built out of nodes that sit on the box faces, where
# ``numpy.gradient`` degrades to a one-sided difference.
DEFAULT_PAD_VOXELS = 3

# Target number of grid points held in memory at once while the distance is
# evaluated. The solvers below allocate several (N, 3) temporaries per
# iteration, so the grid is walked in slabs of whole k-planes rather than
# materialised as one (N, 3) array: at the tomographic 601**3 grid a single
# such array would be 5 GB.
_CHUNK_POINTS = 4_000_000

# --- Grid geometry --------------------------------------------------------


def distance_field_domain(
    surface: Surface,
    spacing: float = DEFAULT_DISTANCE_VOXEL_A,
    *,
    offset: float = DEFAULT_OFFSET_A,
    smoothing_sigma_a: float = DEFAULT_SMOOTHING_SIGMA_A,
    pad_voxels: int = DEFAULT_PAD_VOXELS,
) -> tuple[np.ndarray, np.ndarray]:
    """Return a grid box wide enough to carry the working shell of ``d``.

    The distance field is queried out to ``|d| = offset``, and the box brackets
    ``+/-(offset + 3 sigma)`` beyond the surface, ``sigma`` being
    ``smoothing_sigma_a``, plus a few voxels of headroom. This is not a detail:
    a 25 A slab around the plane is thinner than the shell it is asked for, and
    biases D_PP by about 4 A (40.85 A against 36.65 A in the wide box).

    The margin is applied through ``surface.bounds``, i.e. on every side and
    on every axis. For the two surfaces carrying their own finite domain
    (plane, paraboloid) that widens the lateral extent as well as the
    thickness; a caller who wants the surface's own lateral extent back
    should pass an explicit ``domain`` to the field builders instead.

    Args:
        surface: The surface to be gridded.
        spacing: Grid spacing in A, used only to size the voxel headroom.
        offset: Monolayer offset in A, the largest ``|d|`` that will be
            contoured. Defaults to the project's POPC value.
        smoothing_sigma_a: Width in A of the margin term ``3 sigma``; no
            smoothing is applied by this module. Pass ``0.0`` for no such
            margin.
        pad_voxels: Extra voxels of headroom beyond ``offset + 3 sigma``.

    Returns:
        A ``(lo, hi)`` pair of ``(3,)`` corner points in A, as
        ``surface.bounds`` returns them.
    """
    margin = (
        float(offset)
        + 3.0 * float(smoothing_sigma_a)
        + int(pad_voxels) * float(spacing)
    )
    return surface.bounds(margin)


def _grid_shape(
    lo: np.ndarray, hi: np.ndarray, spacing: float
) -> tuple[int, int, int]:
    """Return the ``(n_z, n_y, n_x)`` grid shape of a box.

    Uses the ``ceil(extent / spacing) + 1`` convention of
    :func:`~polnet.sample.membranes.field.build_scalar_field` verbatim, so a
    distance field and a plain scalar field built on the same box and spacing
    are node-for-node congruent.
    """
    n_x, n_y, n_z = (np.ceil((hi - lo) / spacing).astype(int) + 1).tolist()
    return n_z, n_y, n_x


def _iter_grid_slabs(
    lo: np.ndarray, spacing: float, shape: tuple[int, int, int]
) -> Iterator[tuple[int, int, np.ndarray]]:
    """Walk the grid in slabs of whole k-planes.

    Yields ``(k0, k1, points)`` where ``points`` is the ``(nk * n_y * n_x, 3)``
    array of world coordinates of nodes ``k0 <= k < k1``, raveled in the
    C-order ``(k, j, i)`` of ``ScalarField.values`` so the result reshapes
    straight into ``values[k0:k1]``.
    """
    n_z, n_y, n_x = shape
    coords_x = lo[0] + spacing * np.arange(n_x, dtype=np.float64)
    coords_y = lo[1] + spacing * np.arange(n_y, dtype=np.float64)
    coords_z = lo[2] + spacing * np.arange(n_z, dtype=np.float64)

    plane_y, plane_x = np.meshgrid(coords_y, coords_x, indexing="ij")
    flat_x = plane_x.ravel()
    flat_y = plane_y.ravel()
    per_plane = n_y * n_x

    planes_per_slab = max(1, _CHUNK_POINTS // max(per_plane, 1))
    for k_0 in range(0, n_z, planes_per_slab):
        k_1 = min(k_0 + planes_per_slab, n_z)
        n_k = k_1 - k_0
        points = np.empty((n_k * per_plane, 3), dtype=np.float64)
        points[:, 0] = np.tile(flat_x, n_k)
        points[:, 1] = np.tile(flat_y, n_k)
        points[:, 2] = np.repeat(coords_z[k_0:k_1], per_plane)
        yield k_0, k_1, points


def _resolve_domain(
    surface: Surface,
    spacing: float,
    domain: tuple[Sequence[float], Sequence[float]] | None,
    offset: float,
    smoothing_sigma_a: float,
    pad_voxels: int,
) -> tuple[np.ndarray, np.ndarray]:
    """Return the explicit ``domain`` or the derived one, as float arrays."""
    if domain is None:
        domain = distance_field_domain(
            surface,
            spacing,
            offset=offset,
            smoothing_sigma_a=smoothing_sigma_a,
            pad_voxels=pad_voxels,
        )
    lo, hi = domain
    return (
        np.asarray(lo, dtype=np.float64).reshape(3),
        np.asarray(hi, dtype=np.float64).reshape(3),
    )


# --- The exact analytic distance, gridded -------------------------------


def analytic_signed_distance_field(
    surface: Surface,
    spacing: float = DEFAULT_DISTANCE_VOXEL_A,
    *,
    domain: tuple[Sequence[float], Sequence[float]] | None = None,
    offset: float = DEFAULT_OFFSET_A,
    smoothing_sigma_a: float = DEFAULT_SMOOTHING_SIGMA_A,
    pad_voxels: int = DEFAULT_PAD_VOXELS,
) -> ScalarField:
    """Grid the true signed distance to an analytic surface.

    Every value is the real distance, so ``|grad d| = 1`` to
    discretisation, the ``d = +/-offset``
    iso-surfaces are the true parallel surfaces, and D_PP comes out at
    ``2 * offset`` with no bias to correct. No smoothing is applied and none
    is needed; ``smoothing_sigma_a`` only sizes the default grid box, the
    same box :func:`distance_field_domain` gives :func:`build_scalar_field`,
    so the two fields can be compared node for node.

    The box is the explicit ``domain`` when one is given and
    :func:`distance_field_domain` otherwise, and it is covered with the
    ``ceil(extent / spacing) + 1`` node convention of
    :func:`~polnet.sample.membranes.field.build_scalar_field`, so the two
    producers are congruent on the same arguments.

    Args:
        surface: One of the four analytic surfaces of the repertoire.
        spacing: Grid spacing in A. Defaults to
            :data:`DEFAULT_DISTANCE_VOXEL_A` (5 A, section comment).
        domain: Optional ``(lo, hi)`` pair of opposite box corners in A,
            keyword-only. When given, the grid *is* that box.
        offset: Monolayer offset in A; sizes the default box only.
        smoothing_sigma_a: Width in A of the box margin term; sizes the
            default box only, and is never applied as a smoothing.
        pad_voxels: Extra voxels of headroom in the default box.

    Returns:
        A :class:`~polnet.sample.membranes.field.ScalarField` of signed
        distances in A, negative inside.

    Raises:
        NotImplementedError: For a surface with no true-distance generator.
    """
    lo, hi = _resolve_domain(
        surface, spacing, domain, offset, smoothing_sigma_a, pad_voxels
    )
    shape = _grid_shape(lo, hi, spacing)

    values = np.empty(shape, dtype=np.float64)
    for k_0, k_1, points in _iter_grid_slabs(lo, spacing, shape):
        values[k_0:k_1] = analytic_signed_distance(surface, points).reshape(
            k_1 - k_0, shape[1], shape[2]
        )

    return ScalarField(values=values, origin=lo, spacing=float(spacing))
