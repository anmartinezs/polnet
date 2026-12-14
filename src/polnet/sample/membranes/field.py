"""Scalar fields on a grid: meshing, gradient normals and signed distance.

Contents, each section below opening with a short comment:

* :class:`ScalarField` -- a scalar field on a regular isotropic grid,
  stored ``(nz, ny, nx)``, with its cached finite-difference gradient;
* :func:`marching_cubes` -- the triangle mesh of a level set, in A;
* :func:`gradient_normals_at` and :func:`gradient_normals_local` -- unit
  normals from the trilinearly interpolated grid gradient, with and
  without the full-volume gradient (the same normals bit for bit);
* :func:`mesh_signed_distance_field` -- the signed distance to the zero
  level set of a shape field, the CPU route of the pipeline;
* :func:`analytic_signed_distance` -- the exact signed distance to a
  sphere or an ellipsoid, the reference the tests compare against (the
  pipeline does not call it).

All lengths are in A.
"""

import itertools
import logging
import math
import time
from dataclasses import dataclass
from fractions import Fraction
from functools import cached_property
from typing import TYPE_CHECKING

import numpy as np
import vtk
from vtk.util import numpy_support
from scipy.ndimage import maximum_filter1d
from scipy.spatial import cKDTree
from .surfaces import Ellipsoid, Sphere, Surface

if TYPE_CHECKING:  # annotations only
    from collections.abc import Callable, Sequence

logger = logging.getLogger("polnet")

# ======================================================================
# the ScalarField seam and the surface-to-field producer
# ======================================================================
# ``ScalarField`` is the seam that generalises the method to curvatubes:
# everything downstream consumes a ``ScalarField`` and does not know whether
# it came from evaluating an analytic surface or from a phase-field.
# :func:`mesh_signed_distance_field` below is the production producer of
# that seam (the engine tests grid analytic surfaces into one with
# ``tests/unit/analytic_fields.build_scalar_field``); swapping a producer
# must not require touching any consumer.


@dataclass
class ScalarField:
    """A scalar field sampled on a regular isotropic grid.

    The index-to-world mapping is::

        values[k, j, i] == f(origin + spacing * (i, j, k))

    with ``(i, j, k)`` indexing ``(x, y, z)``. The array is therefore stored
    in ``(nz, ny, nx)`` C-order, matching the MRC axis order, so the same
    array feeds ``write_mrc`` without transposition.

    :attr:`grid_gradient` is the ``(nz, ny, nx, 3)`` finite-difference
    gradient, ``(gx, gy, gz)`` at node ``(i, j, k)`` in ``[k, j, i]``. It
    points from inside (``f < 0``) to outside (``f > 0``) and is **not**
    sign-flipped. It is computed on first access and cached (~655 MB in
    float64 for a 3000 A box at 10 A spacing): the array is shared, so treat
    it as read-only, and a field whose ``values`` change must be rebuilt
    rather than patched.

    Attributes:
        values (np.ndarray): ``(nz, ny, nx)`` C-order array of field values.
        origin (np.ndarray): ``(3,)`` world coordinate in A of grid index
            ``(0, 0, 0)``, i.e. the ``lo`` corner of the gridded box.
        spacing (float): Isotropic grid spacing in A.
    """

    values: np.ndarray
    origin: np.ndarray
    spacing: float

    @cached_property
    def grid_gradient(self) -> np.ndarray:
        """The grid gradient ``(gx, gy, gz)`` per A at every node, cached."""
        # ``numpy.gradient`` returns per-axis derivatives in the array's axis
        # order (z, y, x); the field ``spacing`` makes them per A rather than
        # per index, and they are restacked as (gx, gy, gz) so that the last
        # axis is a world-frame vector: ``[k, j, i]`` is the gradient at
        # node (i, j, k). It points outward, like the closed-form normals of
        # the analytic surfaces.
        #
        # ``edge_order=2`` gives the nodes on the box faces a second-order
        # one-sided difference, exact on a quadratic field and hence on
        # every analytic surface in the repertoire; interior nodes get the
        # same central difference either way. It matters where the
        # iso-surface is clipped open at a box face, since those vertices
        # are the only ones that read boundary nodes.
        #
        # Built lazily and cached: at a tomogram-scale grid (a 3000 A box at
        # 10 A spacing, ~301³ samples) the array is ~655 MB in float64, and
        # the many normal queries a sampler issues cost one full-volume
        # gradient in total: every later access returns the same array.
        g_z, g_y, g_x = np.gradient(
            np.asarray(self.values, dtype=np.float64),
            self.spacing,
            edge_order=2,
        )
        return np.stack((g_x, g_y, g_z), axis=-1)


# ======================================================================
# marching cubes on a ScalarField, producing an A-world mesh
# ======================================================================
# Contours the field at an isovalue into a triangle mesh whose vertices are in
# world coordinates in A (not grid indices), by handing the field's own
# ``origin`` and ``spacing`` to the ``vtkImageData`` fed to the contour filter.
# Normals are *not* computed here: production normals come from the field
# gradient (:func:`gradient_normals_at`), never from mesh geometry, so the
# contour filter's own normal and gradient generation is turned off.


def marching_cubes(
    field: ScalarField,
    isovalue: float = 0.0,
    *,
    box: "tuple[Sequence[int], Sequence[int]] | None" = None,
) -> tuple[np.ndarray, np.ndarray]:
    """Contour a scalar field into a triangle mesh in A world coordinates.

    The contour filter is ``vtkFlyingEdges3D``, fed the field's ``origin``
    and ``spacing`` so that the vertices come out in A, not in grid indices.
    It computes no normals: those come from the field
    gradient (:func:`gradient_normals_at`).

    With ``box``, the mesh is the whole grid's triangles of the box's cells
    bit for bit, coordinates and corner order; only their numbering and
    order differ. The field by slabs
    (:func:`~polnet.sample.membranes.tiling.distance_field_by_slabs`) meshes
    the grid piece by piece so.

    Args:
        field (ScalarField): The scalar field to contour.
        isovalue (float): The level set to extract; ``0.0`` is the surface.
        box (tuple[Sequence[int], Sequence[int]] | None): ``(lo, hi)`` node
            index triples ``(i, j, k)``: only the nodes
            ``lo <= (i, j, k) < hi`` are contoured. ``None`` contours the
            whole grid.

    Returns:
        tuple[np.ndarray, np.ndarray]: ``(points, triangles)``: the
        ``(V, 3)`` float64 vertex coordinates in A and the ``(T, 3)`` int64
        vertex indices into ``points``. Both are empty when the level set
        does not cross the grid.

    Raises:
        ValueError: If ``box`` is not a non-empty box inside the grid.
    """
    if box is None:
        values = np.ascontiguousarray(field.values, dtype=np.float64)
    else:
        lo, hi = (np.asarray(b, dtype=np.int64).reshape(3) for b in box)
        n_xyz = np.array(field.values.shape[::-1], dtype=np.int64)
        if (lo < 0).any() or (hi > n_xyz).any() or (hi <= lo).any():
            raise ValueError(
                f"the box {lo.tolist()}..{hi.tolist()} is not inside the "
                f"grid of {n_xyz.tolist()} nodes"
            )
        values = np.ascontiguousarray(
            field.values[lo[2] : hi[2], lo[1] : hi[1], lo[0] : hi[0]],
            dtype=np.float64,
        )
    n_z, n_y, n_x = values.shape

    image = vtk.vtkImageData()
    if box is None:
        image.SetDimensions(n_x, n_y, n_z)
    else:
        # the box's nodes keep their whole-grid indices: VTK places a node
        # at origin + spacing * index, so every vertex lands where the whole
        # grid's contour puts it
        image.SetExtent(
            int(lo[0]),
            int(hi[0]) - 1,
            int(lo[1]),
            int(hi[1]) - 1,
            int(lo[2]),
            int(hi[2]) - 1,
        )
    image.SetOrigin(
        float(field.origin[0]), float(field.origin[1]), float(field.origin[2])
    )
    image.SetSpacing(field.spacing, field.spacing, field.spacing)

    # Untransposed C-order ravel: values[k, j, i] lands at VTK point (i, j, k),
    # placed at origin + spacing * (i, j, k). deep=True so the copy owns its
    # buffer once the transient NumPy array is gone.
    scalars = numpy_support.numpy_to_vtk(values.ravel(order="C"), deep=True)
    image.GetPointData().SetScalars(scalars)

    contour = vtk.vtkFlyingEdges3D()
    contour.SetInputData(image)
    contour.SetValue(0, float(isovalue))
    # We own the normal computation (from the field gradient), so the filter's
    # geometry-derived normals and gradients stay off.
    contour.ComputeNormalsOff()
    contour.ComputeGradientsOff()
    contour.ComputeScalarsOff()
    contour.Update()

    mesh = contour.GetOutput()
    if mesh.GetNumberOfPoints() == 0:
        return (
            np.empty((0, 3), dtype=np.float64),
            np.empty((0, 3), dtype=np.int64),
        )

    # astype copies out of VTK-owned memory, so the arrays outlive ``mesh``.
    points = numpy_support.vtk_to_numpy(mesh.GetPoints().GetData()).astype(
        np.float64
    )
    connectivity = numpy_support.vtk_to_numpy(
        mesh.GetPolys().GetConnectivityArray()
    )
    # every contour cell is a triangle
    triangles = connectivity.reshape(-1, 3).astype(np.int64)

    return points, triangles


# ======================================================================
# production normals from the field gradient
# ======================================================================
# The normal that feeds sampling -> orientation is the normalised, trilinearly
# interpolated gradient of the scalar field's grid values, evaluable at
# arbitrary query points. This is the only normal applicable to a
# phase-field, where no closed form exists, and it is deliberately *not*
# derived from mesh geometry.


def gradient_normals_at(field: ScalarField, points: np.ndarray) -> np.ndarray:
    """Interpolate unit field-gradient normals at arbitrary query points.

    The grid gradient cached on the field (:attr:`ScalarField.grid_gradient`)
    is interpolated trilinearly at each point and normalised. The eight
    corner indices are clamped to the valid range, so query points on the
    grid boundary do not index out of bounds. The normals point outward (the
    direction of ``+grad f``) and are **not** flipped.

    Args:
        field (ScalarField): The scalar field whose gradient defines
            the normals.
        points (np.ndarray): ``(P, 3)`` query points in A.

    Returns:
        np.ndarray: ``(P, 3)`` outward unit normals, one per query point.
    """
    gradient = field.grid_gradient  # (nz, ny, nx, 3), (gx, gy, gz), cached
    corners = _trilinear_corners(field, points)
    return _blend_unit_normals(
        _gather_corner_gradients(lambda k, j, i: gradient[k, j, i], corners),
        corners,
    )


def _trilinear_corners(field: ScalarField, points: np.ndarray) -> tuple:
    """Return the eight-corner stencil of every query point.

    Returned as ``((i0, i1, ti), (j0, j1, tj), (k0, k1, tk))``.

    Each point in A is mapped to fractional grid indices (x -> array axis 2,
    y -> axis 1, z -> axis 0); the lower/upper node indices are clamped to the
    grid and the weights are the fractional parts, the stencil
    :func:`gradient_normals_at` blends.
    """
    n_z, n_y, n_x = field.values.shape

    pts = np.asarray(points, dtype=np.float64).reshape(-1, 3)
    origin = np.asarray(field.origin, dtype=np.float64).reshape(3)
    spacing = float(field.spacing)

    frac = (pts - origin) / spacing  # columns fi->x, fj->y, fk->z
    fi, fj, fk = frac[:, 0], frac[:, 1], frac[:, 2]

    def _corners(
        frac_axis: np.ndarray, n: int
    ) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Lower/upper node indices (clamped) and the floor-relative weight.

        The upper index is clamped from the *unclamped* floor, so a point below
        node 0 collapses both corners onto node 0 rather than straddling nodes
        0 and 1; the weight is the fractional part and always lies in [0, 1).
        """
        base = np.floor(frac_axis)
        lo = np.clip(base.astype(np.int64), 0, n - 1)
        hi = np.clip(base.astype(np.int64) + 1, 0, n - 1)
        weight = (frac_axis - base)[:, None]  # (P, 1), in [0, 1)
        return lo, hi, weight

    return _corners(fi, n_x), _corners(fj, n_y), _corners(fk, n_z)


def _gather_corner_gradients(
    gradient_at: "Callable[[np.ndarray, np.ndarray, np.ndarray], np.ndarray]",
    corners: tuple,
) -> tuple:
    """Return the eight ``(P, 3)`` corner gradients of every point.

    In ``g[z-bit][y-bit][x-bit]`` order.

    ``gradient_at(k, j, i)`` returns the grid gradient at integer nodes.
    """
    (i0, i1, _), (j0, j1, _), (k0, k1, _) = corners
    return (
        gradient_at(k0, j0, i0),
        gradient_at(k0, j0, i1),
        gradient_at(k0, j1, i0),
        gradient_at(k0, j1, i1),
        gradient_at(k1, j0, i0),
        gradient_at(k1, j0, i1),
        gradient_at(k1, j1, i0),
        gradient_at(k1, j1, i1),
    )


def _blend_unit_normals(corner_gradients: tuple, corners: tuple) -> np.ndarray:
    """Blend the corner gradients trilinearly into unit normals.

    The result is ``(P, 3)``, normalised.

    ``corner_gradients`` are the eight ``(P, 3)`` grid gradients in the
    order of :func:`_gather_corner_gradients`; the arithmetic is the one of
    :func:`gradient_normals_at`, so any two sources that agree bit for bit
    at the nodes give bit-identical normals.
    """
    (_, _, ti), (_, _, tj), (_, _, tk) = corners
    g000, g001, g010, g011, g100, g101, g110, g111 = corner_gradients

    # Blend along x (ti), then y (tj), then z (tk).
    g00 = g000 * (1.0 - ti) + g001 * ti
    g01 = g010 * (1.0 - ti) + g011 * ti
    g10 = g100 * (1.0 - ti) + g101 * ti
    g11 = g110 * (1.0 - ti) + g111 * ti

    g0 = g00 * (1.0 - tj) + g01 * tj
    g1 = g10 * (1.0 - tj) + g11 * tj

    interpolated = g0 * (1.0 - tk) + g1 * tk  # (P, 3)

    norms = np.linalg.norm(interpolated, axis=1, keepdims=True)
    return interpolated / norms


#: Block offsets around a point's lower corner node. The ``+-2`` stencils of
#: both corners of an axis (``lo`` and ``lo + 1``) span ``lo - 2 .. lo + 3``.
_STENCIL = np.arange(-2, 4)


def _stencil_corner_gradients(
    values: np.ndarray, spacing: float, corners: tuple
) -> tuple:
    """Return the eight corner gradients from one block of values per point.

    Each block is ``(P, 6, 6, 6)``.

    The same finite differences as :attr:`ScalarField.grid_gradient`
    (``numpy.gradient(values, spacing, edge_order=2)``: central differences
    inside, the three-node one-sided formula on the two faces of each
    axis), evaluated term by term at the corner nodes only, so each corner
    gradient is bit for bit ``field.grid_gradient[k, j, i]`` at a cost
    proportional to ``P`` rather than to the grid: one gather of the block
    (indices clamped to the grid; the clamp only touches entries the
    selected formula never reads) and slice arithmetic over all corners at
    once. A corner that :func:`_trilinear_corners` collapsed onto its lower
    node (a point below node 0 or beyond the last node) gets that
    node's gradient.

    Raises:
        ValueError: If an axis has fewer than 3 nodes (as ``numpy.gradient``
            does with ``edge_order=2``).
    """
    if min(values.shape) < 3:
        raise ValueError(
            "Shape of array too small to calculate a numerical gradient, "
            "at least 3 elements are required."
        )
    (i0, i1, _), (j0, j1, _), (k0, k1, _) = corners
    n_z, n_y, n_x = values.shape
    kk = np.clip(k0[:, None] + _STENCIL, 0, n_z - 1)[:, :, None, None]
    jj = np.clip(j0[:, None] + _STENCIL, 0, n_y - 1)[:, None, :, None]
    ii = np.clip(i0[:, None] + _STENCIL, 0, n_x - 1)[:, None, None, :]
    # block position b along an axis <-> node index lower + b - 2
    block = values[kk, jj, ii].astype(np.float64)
    n_points = len(k0)

    def _along(axis: int, lower: np.ndarray, n: int) -> np.ndarray:
        """Return the derivative along block ``axis`` at the corner cube.

        Its shape is ``(P, 2, 2, 2)``.
        """

        def _rows(start: int) -> np.ndarray:
            """Return rows ``start`` and ``start + 1`` along ``axis``."""
            index = [slice(None), slice(2, 4), slice(2, 4), slice(2, 4)]
            index[axis] = slice(start, start + 2)
            return block[tuple(index)]

        central = (_rows(3) - _rows(1)) / (2.0 * spacing)
        low = (
            (-1.5 / spacing) * _rows(2)
            + (2.0 / spacing) * _rows(3)
            + (-0.5 / spacing) * _rows(4)
        )
        high = (
            (0.5 / spacing) * _rows(0)
            + (-2.0 / spacing) * _rows(1)
            + (1.5 / spacing) * _rows(2)
        )
        shape = [n_points, 1, 1, 1]
        shape[axis] = 2
        node = (lower[:, None] + np.arange(2)).reshape(shape)  # true indices
        return np.where(node == 0, low, np.where(node == n - 1, high, central))

    # (P, dz, dy, dx, 3) with (gx, gy, gz) last
    g = np.stack(
        (_along(3, i0, n_x), _along(2, j0, n_y), _along(1, k0, n_z)), axis=-1
    )
    g[:, 1] = np.where((k1 == k0)[:, None, None, None], g[:, 0], g[:, 1])
    g[:, :, 1] = np.where(
        (j1 == j0)[:, None, None, None], g[:, :, 0], g[:, :, 1]
    )
    g[:, :, :, 1] = np.where(
        (i1 == i0)[:, None, None, None], g[:, :, :, 0], g[:, :, :, 1]
    )
    return (
        g[:, 0, 0, 0],
        g[:, 0, 0, 1],
        g[:, 0, 1, 0],
        g[:, 0, 1, 1],
        g[:, 1, 0, 0],
        g[:, 1, 0, 1],
        g[:, 1, 1, 0],
        g[:, 1, 1, 1],
    )


# Below this many query points per grid node the stencil gathers of
# ``_stencil_corner_gradients`` read fewer nodes than differentiating the
# slabs would.
_LOCAL_NODES_PER_POINT = 128


def gradient_normals_local(
    field: ScalarField, points: np.ndarray, *, rows: int = 8
) -> np.ndarray:
    """Return the normals at the points without the full gradient.

    Bit for bit the normals of :func:`gradient_normals_at`: the same finite
    differences, evaluated only where they are read, feed the same trilinear
    blend. The field's cache is neither read nor filled. The cached
    :attr:`ScalarField.grid_gradient` costs 24 B per grid node plus its
    transients (about 12 GB at 500 M nodes, roughly twice that while it is
    being built), which is pure waste for a consumer that asks once: the
    mid-surface mesh of the VTP or a membrane protein's anchor. A
    single-point call costs about 0.45 ms, against 0.25 ms for a read of the
    warm cache.

    Args:
        field (ScalarField): The scalar field whose gradient defines
            the normals.
        points (np.ndarray): ``(P, 3)`` query points in A.
        rows (int): Kept z-rows per slab when there are many points; a
            performance matter only.

    Returns:
        np.ndarray: ``(P, 3)`` outward unit normals, one per query point.

    Raises:
        ValueError: If an axis of the grid has fewer than 3 nodes.
    """
    corners = _trilinear_corners(field, points)
    n_points = len(corners[0][0])
    values = field.values
    spacing = float(field.spacing)
    # few points (P * 128 < nodes): one 6x6x6 block of values gathered per
    # point and the formulas at its eight corners
    if n_points * _LOCAL_NODES_PER_POINT < values.size:
        return _blend_unit_normals(
            _stencil_corner_gradients(values, spacing, corners), corners
        )

    # many points: ``numpy.gradient`` on z-slabs of ``rows`` kept rows with
    # a one-node halo, the points grouped by their lower z corner. A kept
    # row that is interior to the grid is interior to its slab too, and a
    # kept face row is the slab's face row, so every kept row is the
    # global formula
    n_z = values.shape[0]
    if n_z < 3:
        raise ValueError(
            "Shape of array too small to calculate a numerical gradient, "
            "at least 3 elements are required."
        )
    k0 = corners[2][0]
    order = np.argsort(k0, kind="stable")
    k0_sorted = k0[order]
    out = np.empty((n_points, 3), dtype=np.float64)
    rows = max(int(rows), 1)
    for z0 in range(0, n_z, rows):
        z1 = min(z0 + rows, n_z)  # points with k0 in [z0, z1); k1 <= z1
        first, last = np.searchsorted(k0_sorted, (z0, z1))
        if first == last:
            continue
        selected = order[first:last]
        lo = min(
            max(z0 - 1, 0), n_z - 3
        )  # at least three rows for edge_order=2
        hi = max(min(z1 + 2, n_z), 3)
        g_z, g_y, g_x = np.gradient(
            np.asarray(values[lo:hi], dtype=np.float64), spacing, edge_order=2
        )
        slab = np.stack((g_x, g_y, g_z), axis=-1)
        part = tuple(
            (c0[selected], c1[selected], t[selected]) for c0, c1, t in corners
        )
        out[selected] = _blend_unit_normals(
            _gather_corner_gradients(lambda k, j, i: slab[k - lo, j, i], part),
            part,
        )
    return out


# ======================================================================
# signed distance fields: exact analytic distances and the mesh route
# ======================================================================
# The placement samples each leaflet on the iso-surfaces of a **signed
# distance field** ``d`` -- inner leaflet at ``d = -offset``, outer at
# ``d = +offset``. That only works if ``d`` really is a distance: the scalar
# field ``f`` of a :class:`~polnet.sample.membranes.surfaces.Surface` is
# explicitly *not* one (an ellipsoid's ``f`` is never below -1, so its level
# set ``f = -19.55`` is **empty**, and ``f = +19.55`` sits 3.53 semi-axes
# beyond the tip of each axis: 777 A for a 220 A semi-axis). Two producers
# of that field live here:
#
# * :func:`analytic_signed_distance` -- the **exact reference**: a true
#   signed distance (``|grad d| = 1`` to rounding), in closed form for the
#   sphere and by an exact vectorised root solve for the ellipsoid. The
#   pipeline does not call it; the tests read the exact distance through
#   it (``lipids.analytic_signed_distance``).
# * :func:`mesh_signed_distance_field` -- the **production route**: polnet's
#   generators hand over a *shape field* (any scalar field negative inside,
#   positive outside and zero on the mid-surface, such as an ellipsoid's
#   ``R - 1`` or the negated curvatubes phase field) on the VOI grid, and it
#   is turned into a signed distance by meshing its zero level set and
#   measuring the distance of every grid node to that mesh. It never
#   binarises, so it keeps the sub-voxel position of the surface and needs
#   neither a lattice-bias correction nor a smoothing kernel.
#
# The analytic field generator that grids the exact distance for the engine
# tests is test infrastructure and lives with the tests
# (``tests/unit/analytic_fields.py``).
#
# The result is an ordinary :class:`ScalarField` whose ``values`` are signed
# distances in A, negative inside; the field inherits the cached
# ``grid_gradient``, so :func:`gradient_normals_at` on it returns ``grad d``
# normalised, i.e. the leaflet normal, and :func:`marching_cubes` extracts
# the ``d = +/-offset`` iso-surfaces through its ``isovalue`` argument.
#
# All lengths are in A.

# Relative floor applied to a coordinate before the root solve below, as a
# fraction of the surface's own length scale. The solve has a term that
# must blow up at the end of the bracketing interval for the bracket to be
# valid, and that term vanishes when the corresponding coordinate is exactly
# zero -- which happens on whole coordinate planes of a grid centred on the
# surface. Clamping is rigorous rather than a fudge: the distance function is
# 1-Lipschitz, so moving the query point by eps changes the answer by at most
# eps, here ~1e-7 A on a 100 A surface.
_COORD_FLOOR_REL = 1e-9

# Bisection steps for the ellipsoid root solve. Each step
# halves the bracket, so 80 steps take any physically sized bracket below
# double-precision resolution; the cost is 80 vectorised passes over a slab.
_BISECTION_STEPS = 80


# --- True-distance solves, one per surface --------------------------------


def _sphere_distance(surface: Sphere, points: np.ndarray) -> np.ndarray:
    """Return the closed form ``| ||p - c|| - r |``, exact off the centre."""
    offset = points - surface.center
    return np.abs(np.linalg.norm(offset, axis=1) - surface.radius)


def _ellipsoid_distance(surface: Ellipsoid, points: np.ndarray) -> np.ndarray:
    """Exact distance to an axis-aligned ellipsoid, by vectorised bisection.

    The nearest point ``x`` on ``sum (x_i / e_i)^2 = 1`` to a query ``u``
    satisfies the Lagrange condition ``x_i = e_i^2 u_i / (e_i^2 + t)``; the
    constraint then fixes ``t`` as the root of the strictly decreasing

        ``F(t) = sum (e_i u_i / (e_i^2 + t))^2 - 1``

    on ``t > -min(e)^2``, which is the branch that gives the global minimum
    (the branch on which ``x`` stays in the same octant as ``u``). This is
    Eberly's formulation; the root is found by bisection rather than by
    Newton because bisection cannot leave the bracket.

    Two numerical points. The solve is reparametrised in ``s = t + min(e)^2``
    so the denominators read ``s + (e_i^2 - min(e)^2)`` with the smallest
    offset exactly zero: at ``s -> 0`` that term blows up, which brackets the
    root from below without ever differencing two nearly equal numbers. And
    ``|u|`` is floored at :data:`_COORD_FLOOR_REL` of the largest semi-axis,
    so the blow-up survives on the coordinate planes, where a grid centred on
    the ellipsoid puts whole planes of nodes.

    Args:
        surface (Ellipsoid): The ellipsoid.
        points (np.ndarray): ``(N, 3)`` query points in A.

    Returns:
        np.ndarray: ``(N,)`` unsigned distances in A.
    """
    semi_axes = np.abs(surface.semi_axes)
    query = np.abs(points - surface.center)
    query = np.maximum(query, _COORD_FLOOR_REL * semi_axes.max())

    squared = semi_axes**2
    smallest = squared.min()
    shifted = squared - smallest  # >= 0, and exactly 0 on the shortest axis
    scaled = semi_axes * query  # (N, 3)

    # F > 0 at s_lo (the blow-up term alone is 2) and F <= 0 at s_hi (every
    # denominator is then at least ||scaled||), so the root is bracketed.
    blow_up = scaled[:, int(np.argmin(semi_axes))]
    s_hi = np.linalg.norm(scaled, axis=1)
    s_lo = np.minimum(blow_up / np.sqrt(2.0), s_hi)

    for _ in range(_BISECTION_STEPS):
        s_mid = 0.5 * (s_lo + s_hi)
        residual = (
            np.sum((scaled / (s_mid[:, None] + shifted)) ** 2, axis=1) - 1.0
        )
        positive = residual > 0.0
        s_lo = np.where(positive, s_mid, s_lo)
        s_hi = np.where(positive, s_hi, s_mid)

    s_root = 0.5 * (s_lo + s_hi)
    nearest = squared * query / (s_root[:, None] + shifted)
    return np.linalg.norm(query - nearest, axis=1)


def analytic_signed_distance(
    surface: Surface, points: np.ndarray
) -> np.ndarray:
    """Return the true signed distance to a surface at arbitrary points.

    Negative inside and positive outside, with the sign taken from
    ``surface.evaluate`` rather than from the distance solve, so the sign
    convention holds **by construction** and cannot drift between the two
    formulations. The sphere is closed form; the ellipsoid has no
    closed-form distance and is solved exactly by bisection on its Lagrange
    condition (``_ellipsoid_distance``).

    Args:
        surface (Surface): A
            :class:`~polnet.sample.membranes.surfaces.Sphere` or
            an :class:`~polnet.sample.membranes.surfaces.Ellipsoid`.
        points (np.ndarray): ``(N, 3)`` query points in A.

    Returns:
        np.ndarray: ``(N,)`` signed distances in A.

    Raises:
        NotImplementedError: For a surface with no true-distance generator
            (a curvatubes phase field, say, which has no closed-form ``f``
            and belongs on the :func:`mesh_signed_distance_field` route).
    """
    points = np.asarray(points, dtype=np.float64).reshape(-1, 3)

    if isinstance(surface, Sphere):
        magnitude = _sphere_distance(surface, points)
    elif isinstance(surface, Ellipsoid):
        magnitude = _ellipsoid_distance(surface, points)
    else:
        raise NotImplementedError(
            f"{type(surface).__name__} has no true-distance generator; use "
            "mesh_signed_distance_field on its shape field instead."
        )

    inside = np.asarray(surface.evaluate(points), dtype=np.float64) < 0.0
    return np.where(inside, -magnitude, magnitude)


# --- Mesh distance from a shape field (the production route) --------------

#: Target sub-triangle edge in A for :func:`mesh_signed_distance_field`.
DEFAULT_MESH_EDGE_A = 2.0

#: Saturation distance in A for :func:`mesh_signed_distance_field`.
DEFAULT_MESH_BOUND_A = 60.0

#: Coarse cells of the near mask, in grid spacings, on the CPU and the GPU
#: routes alike: a node whose coarse cell is more than ``ceil(bound / cell)``
#: cells from every cell holding a centroid reads the saturated value
#: without a query (``_near_mask``).
COARSE_CELLS = 2

# A centroid within this many coarse cells of a cell boundary is binned into
# both cells (:func:`_near_mask`): far above the 1e-12 roundings of its cell
# coordinate and of a node's, far below a cell, so the mask stays exact
# whatever the roundings and marks a negligible number of extra cells.
_MASK_TOL_CELLS = 1e-6

# Centroids binned into the near mask at once ((N, 3) float64 temporaries).
_CENTROID_CHUNK = 8_000_000

# Grid nodes scanned for the near mask at once, hence at most the nodes
# queried against the centroid tree in one call: a (N, 3) float64 block plus
# the query's own temporaries, kept far below the memory of the field.
_QUERY_CHUNK = 2_000_000


def _subdivided_centroids(
    points: np.ndarray, triangles: np.ndarray, edge_a: float
) -> np.ndarray:
    """Centroids of the mesh's triangles after midpoint subdivision.

    Each triangle is split by midpoints into ``4**L`` congruent
    sub-triangles, with ``L`` the smallest level at which its longest edge
    drops to ``edge_a`` or below (``L = ceil(log2(longest / edge_a))``, zero
    when it already is). Levels are chosen per triangle, so the slivers a
    marching-cubes mesh always carries are not subdivided as much as its
    largest faces, and the triangles are processed grouped by level so the
    whole thing is vectorised.

    Args:
        points (np.ndarray): ``(V, 3)`` vertices in A.
        triangles (np.ndarray): ``(T, 3)`` vertex indices.
        edge_a (float): Target longest edge of a sub-triangle, in A.

    Returns:
        np.ndarray: ``(C, 3)`` centroids in A of every sub-triangle.
    """
    tri = points[triangles]  # (T, 3, 3)
    edges = np.stack(
        (
            np.linalg.norm(tri[:, 1] - tri[:, 0], axis=1),
            np.linalg.norm(tri[:, 2] - tri[:, 1], axis=1),
            np.linalg.norm(tri[:, 0] - tri[:, 2], axis=1),
        ),
        axis=1,
    ).max(axis=1)
    with np.errstate(divide="ignore"):
        levels = np.ceil(np.log2(edges / float(edge_a)))
    levels = np.where(np.isfinite(levels), levels, 0.0)
    levels = np.clip(levels, 0, None).astype(np.int64)

    out = []
    for level in np.unique(levels):
        sub = tri[levels == level]
        for _ in range(int(level)):
            a, b, c = sub[:, 0], sub[:, 1], sub[:, 2]
            ab, bc, ca = 0.5 * (a + b), 0.5 * (b + c), 0.5 * (c + a)
            sub = np.concatenate(
                (
                    np.stack((a, ab, ca), axis=1),
                    np.stack((ab, b, bc), axis=1),
                    np.stack((ca, bc, c), axis=1),
                    np.stack((ab, bc, ca), axis=1),
                )
            )
        out.append(sub.mean(axis=1))
    return np.concatenate(out) if out else np.empty((0, 3), dtype=np.float64)


def _near_mask(
    centroids: np.ndarray,
    origin: np.ndarray,
    spacing: float,
    shape: tuple[int, int, int],
    bound: float,
) -> np.ndarray:
    """Which grid nodes may be nearer than ``bound`` to a centroid.

    The coarse occupancy of the centroids -- cells of :data:`COARSE_CELLS`
    grid spacings from ``origin``, each centroid marking the cell it falls
    in -- dilated by ``ceil(bound / cell)`` cells along each axis
    (Chebyshev, three separable passes) and read at every node's own cell:
    the mask of the GPU route (``_field_warp``), on numpy and
    ``scipy.ndimage``. A node outside it has every centroid farther than
    ``bound``, so its ``cKDTree.query`` with ``distance_upper_bound =
    bound`` would find nothing and read the saturated value: skipping the
    query changes no bit. Two details make that exact in float64 and not
    only in real arithmetic. The radius is taken in exact rational
    arithmetic, so ``radius * cell >= bound`` holds as real numbers; and a
    centroid within :data:`_MASK_TOL_CELLS` of a cell boundary marks both
    cells, so the 1e-12 roundings of its cell coordinate and of the nodes'
    ``origin + spacing * i`` can never bin a centroid farther from a node
    than it is. A node outside the mask is then separated from every
    centroid, along some axis, by more than ``radius * cell`` plus that
    margin: a real separation above ``bound``, which no rounding of the
    query's distance brings below it.

    Args:
        centroids (np.ndarray): ``(C, 3)`` sub-triangle centroids in A (x, y,
            z).
        origin (np.ndarray): ``(3,)`` grid origin in A (x, y, z).
        spacing (float): Grid spacing in A.
        shape (tuple[int, int, int]): ``(n_z, n_y, n_x)`` of the grid.
        bound (float): Saturation distance in A.

    Returns:
        np.ndarray: ``(n_z, n_y, n_x)`` bool, ``True`` where the node must be
        queried.
    """
    n_z, n_y, n_x = (int(n) for n in shape)
    cell = COARSE_CELLS * float(spacing)
    dims = np.array([(n - 1) // COARSE_CELLS + 1 for n in (n_x, n_y, n_z)])
    occupied = np.zeros((dims[2], dims[1], dims[0]), dtype=np.uint8)
    for base in range(0, len(centroids), _CENTROID_CHUNK):
        cells = (centroids[base : base + _CENTROID_CHUNK] - origin) / cell
        lo = np.floor(cells - _MASK_TOL_CELLS)
        hi = np.floor(cells + _MASK_TOL_CELLS)
        lo = np.clip(lo, 0, dims - 1).astype(np.int64)
        hi = np.clip(hi, 0, dims - 1).astype(np.int64)
        occupied[lo[:, 2], lo[:, 1], lo[:, 0]] = 1
        split = np.flatnonzero((hi != lo).any(axis=1))
        if len(split):  # on a boundary: every cell the centroid touches
            for corner in itertools.product((False, True), repeat=3):
                pick = np.where(corner, hi[split], lo[split])
                occupied[pick[:, 2], pick[:, 1], pick[:, 0]] = 1
    radius = math.ceil(Fraction(float(bound)) / Fraction(cell))
    near = occupied
    for axis in range(3):
        near = maximum_filter1d(
            near, 2 * radius + 1, axis=axis, mode="constant", cval=0
        )
    near = near.astype(bool)
    for axis in range(3):
        near = np.repeat(near, COARSE_CELLS, axis=axis)
    return near[:n_z, :n_y, :n_x]


def mesh_signed_distance_field(
    shape: ScalarField,
    *,
    edge_a: float = DEFAULT_MESH_EDGE_A,
    bound_a: float = DEFAULT_MESH_BOUND_A,
) -> ScalarField:
    """Signed distance to the zero level set of a shape field, on its grid.

    The production route. ``shape`` is whatever scalar field a generator
    has: negative inside, positive outside, zero on the mid-surface, in any
    units and with any gradient (an ellipsoid's ``R - 1``, a sphere's radial
    distance, the negated curvatubes phase field). Its zero level set is
    meshed (:func:`marching_cubes`), every triangle is subdivided by
    midpoints until its longest edge is at most ``edge_a``, and each grid
    node takes the distance to the **nearest sub-triangle centroid**,
    saturated at ``bound_a``, with the sign of ``shape`` (negative inside).
    Only the nodes a dilated coarse occupancy mask of the centroids cannot
    rule out are queried (``_near_mask``; 10-20 % of them on a membrane
    at the 10 A construction voxel): the others are farther than
    ``bound_a`` from every centroid, so they read the saturated value the
    query would give them.

    There is no binarisation, no lattice-bias correction and no smoothing,
    so the surface keeps its sub-voxel position. The error is the chord
    error of the marching-cubes mesh (``h**2 / (8 R)`` at grid spacing ``h``
    and curvature radius ``R``) plus the centroid overshoot, which is at
    most ``(0.58 edge)**2 / (2 |d|)``: about 0.03 A at ``|d| = 20 A`` with
    the default 2 A edge.

    Args:
        shape (ScalarField): The shape field, on the grid the distance is
            wanted on.
        edge_a (float): Target longest edge of a sub-triangle, in A.
        bound_a (float): Saturation distance in A: nodes farther than this
            from the mesh read ``+/-bound_a``.

    Returns:
        ScalarField: Signed distances in A, float64, on **the same grid**
        (``origin``, ``spacing`` and ``values.shape``) as ``shape``.

    Raises:
        ValueError: If ``edge_a`` or ``bound_a`` is not strictly positive,
            or if ``shape`` has no zero level set on its grid.
    """
    edge = float(edge_a)
    bound = float(bound_a)
    if not edge > 0.0:
        raise ValueError(f"edge_a must be > 0, got {edge}")
    if not bound > 0.0:
        raise ValueError(f"bound_a must be > 0, got {bound}")

    t_0 = time.perf_counter()
    points, triangles = marching_cubes(shape, 0.0)
    if len(triangles) == 0:
        raise ValueError(
            "shape field has no zero level set on its grid: nothing to "
            "measure a distance to (check the sign convention, f < 0 inside)"
        )
    centroids = _subdivided_centroids(points, triangles, edge)
    tree = cKDTree(centroids)

    values = np.asarray(shape.values)
    n_z, n_y, n_x = values.shape
    origin = np.asarray(shape.origin, dtype=np.float64).reshape(3)
    spacing = float(shape.spacing)
    near = _near_mask(centroids, origin, spacing, values.shape, bound)
    coords = [
        origin[axis] + spacing * np.arange(n, dtype=np.float64)
        for axis, n in enumerate((n_x, n_y, n_z))
    ]

    # every node reads the saturated value unless the mask says it may be
    # nearer; those are queried, slab of z-planes by slab
    distance = np.full(values.shape, bound, dtype=np.float64)
    n_queried = 0
    planes_per_chunk = max(1, _QUERY_CHUNK // (n_y * n_x))
    for k_0 in range(0, n_z, planes_per_chunk):
        k_1 = min(n_z, k_0 + planes_per_chunk)
        k, j, i = np.nonzero(near[k_0:k_1])
        if len(k) == 0:
            continue
        k += k_0
        query = np.stack((coords[0][i], coords[1][j], coords[2][k]), axis=1)
        dist, _ = tree.query(query, distance_upper_bound=bound, workers=-1)
        distance[k, j, i] = np.minimum(dist, bound)
        n_queried += len(k)
    logger.info(
        "Lipid distance field on the CPU: %d triangles, %d centroids, "
        "%d nodes (%.1f %% queried, the rest saturated by the near mask), "
        "%.1f s.",
        len(triangles),
        len(centroids),
        values.size,
        100.0 * n_queried / values.size,
        time.perf_counter() - t_0,
    )

    sign = np.where(values < 0.0, -1.0, 1.0)
    return ScalarField(
        values=sign * distance, origin=origin.copy(), spacing=spacing
    )
