"""Sanity checks for ``mesh_signed_distance_field``.

``field.mesh_signed_distance_field``, the distance field of the
pipeline, turns a generator's *shape field* -- negative inside, zero on
the mid-surface, in whatever units the generator has -- into a signed
distance by meshing the
zero level set and measuring every grid node's distance to the nearest
sub-triangle centroid. The accuracy pinned here: against the
analytic distance on a sphere of r = 200 A and on a toroid, gridded at
polnet's 10 A construction voxel, in the working shell ``10 <= |d| <= 30 A``
the error's 95th percentile is at most 0.5 A and the 5th percentile of
``|grad d|`` is at least 0.98.

The shape fields are deliberately *not* distances: the sphere is tested both
as its radial distance and as the quadratic form ``(r / R)**2 - 1`` polnet's
generators produce, and the toroid as ``(a - rho)**2 + z**2 - b**2``. Every
centre is off-origin and off-node, as in
``tests/unit/test_engine_distance_field.py``.

The near mask (``field._near_mask``): the production field, which queries
the centroid tree only for the nodes the dilated coarse occupancy mask
cannot rule out, is **bit for bit** the field with every node queried --
the sphere as its radial distance (float32) and as the quadratic form, the
toroid, an open surface, non-default edge and bound, a slab thinner than a
coarse cell, and flat membranes whose centroids sit exactly on coarse-cell
boundaries -- and the nodes it leaves out all read the saturated value.
"""

import numpy as np
import pytest
from scipy.spatial import cKDTree

from polnet.sample.membranes.field import (
    DEFAULT_MESH_BOUND_A,
    DEFAULT_MESH_EDGE_A,
    _near_mask,
    _subdivided_centroids,
    marching_cubes,
    mesh_signed_distance_field,
    ScalarField,
)

SPACING_A = 10.0
SHELL_LO_A, SHELL_HI_A = 10.0, 30.0
SHELL_ERR_P95_A = 0.5
SHELL_GRAD_P05 = 0.98


def _grid(lo, n, spacing):
    coords = [
        lo[i] + spacing * np.arange(n[i], dtype=np.float64) for i in range(3)
    ]
    grid_z, grid_y, grid_x = np.meshgrid(
        coords[2], coords[1], coords[0], indexing="ij"
    )
    return grid_x, grid_y, grid_z


def _shell_stats(d: ScalarField, d_true: np.ndarray):
    """Error p95 and |grad d| p05 over the interior working shell."""
    err = np.abs(d.values - d_true)
    g_z, g_y, g_x = np.gradient(d.values, d.spacing)
    grad = np.sqrt(g_x**2 + g_y**2 + g_z**2)
    shell = (np.abs(d_true) >= SHELL_LO_A) & (np.abs(d_true) <= SHELL_HI_A)
    interior = np.zeros_like(shell)
    interior[2:-2, 2:-2, 2:-2] = True  # central differences only
    sel = shell & interior
    assert sel.sum() > 1000
    return float(np.percentile(err[sel], 95)), float(
        np.percentile(grad[sel], 5)
    )


@pytest.fixture(scope="module")
def sphere_case():
    centre = np.array([263.0, 251.0, 247.0])
    radius = 200.0
    lo = centre - 260.0
    x, y, z = _grid(lo, (53, 53, 53), SPACING_A)
    r = np.sqrt(
        (x - centre[0]) ** 2 + (y - centre[1]) ** 2 + (z - centre[2]) ** 2
    )
    return dict(lo=lo, r=r, radius=radius, centre=centre, d_true=r - radius)


@pytest.fixture(scope="module")
def toroid_case():
    major, minor = 150.0, 60.0
    centre = np.array([233.0, 241.0, 157.0])
    lo = centre - np.array([270.0, 270.0, 130.0])
    x, y, z = _grid(lo, (55, 55, 27), SPACING_A)
    rho = np.sqrt((x - centre[0]) ** 2 + (y - centre[1]) ** 2)
    q2 = (major - rho) ** 2 + (z - centre[2]) ** 2
    shape = q2 - minor**2
    return dict(lo=lo, shape=shape, d_true=np.sqrt(q2) - minor)


# --- accuracy against the analytic distance -------------------------------


@pytest.mark.parametrize("form", ["radial", "quadratic"])
def test_i1_sphere_r200(sphere_case, form):
    r, radius = sphere_case["r"], sphere_case["radius"]
    shape_values = r - radius if form == "radial" else (r / radius) ** 2 - 1.0
    shape = ScalarField(
        values=shape_values, origin=sphere_case["lo"], spacing=SPACING_A
    )
    d = mesh_signed_distance_field(shape)
    err_p95, grad_p05 = _shell_stats(d, sphere_case["d_true"])
    assert err_p95 <= SHELL_ERR_P95_A
    assert grad_p05 >= SHELL_GRAD_P05


def test_i1_toroid(toroid_case):
    shape = ScalarField(
        values=toroid_case["shape"],
        origin=toroid_case["lo"],
        spacing=SPACING_A,
    )
    d = mesh_signed_distance_field(shape)
    err_p95, grad_p05 = _shell_stats(d, toroid_case["d_true"])
    assert err_p95 <= SHELL_ERR_P95_A
    assert grad_p05 >= SHELL_GRAD_P05


# --- contract -------------------------------------------------------------


def test_same_grid_float64_and_sign_from_shape(sphere_case):
    shape = ScalarField(
        values=((sphere_case["r"] / sphere_case["radius"]) ** 2 - 1.0).astype(
            np.float32
        ),
        origin=sphere_case["lo"],
        spacing=SPACING_A,
    )
    d = mesh_signed_distance_field(shape)
    assert d.values.shape == shape.values.shape
    assert d.values.dtype == np.float64
    assert d.spacing == shape.spacing
    np.testing.assert_array_equal(d.origin, shape.origin)
    assert d.origin is not shape.origin
    # sign: negative exactly where the shape is negative, never NaN
    assert np.all(np.isfinite(d.values))
    assert np.array_equal(d.values < 0.0, shape.values < 0.0)


def test_saturates_at_bound(sphere_case):
    shape = ScalarField(
        values=sphere_case["d_true"],
        origin=sphere_case["lo"],
        spacing=SPACING_A,
    )
    d = mesh_signed_distance_field(shape, bound_a=25.0)
    far = np.abs(sphere_case["d_true"]) > 25.0 + 1.0
    assert np.all(np.abs(d.values[far]) == 25.0)
    near = np.abs(sphere_case["d_true"]) < 25.0 - 1.0
    assert np.all(np.abs(d.values[near]) < 25.0)
    # the default bound is the documented 60 A, the default edge 2 A
    assert DEFAULT_MESH_BOUND_A == 60.0 and DEFAULT_MESH_EDGE_A == 2.0
    d_default = mesh_signed_distance_field(shape)
    assert float(np.abs(d_default.values).max()) == DEFAULT_MESH_BOUND_A


def test_centroid_overshoot_shrinks_with_the_edge(sphere_case):
    """A coarser sub-triangle overstates the distance more: the centroid
    bound ``(0.58 edge)**2 / (2 |d|)`` is the only edge-dependent term."""
    shape = ScalarField(
        values=sphere_case["d_true"],
        origin=sphere_case["lo"],
        spacing=SPACING_A,
    )
    d_fine = mesh_signed_distance_field(shape, edge_a=1.0)
    d_coarse = mesh_signed_distance_field(shape, edge_a=8.0)
    shell = (np.abs(sphere_case["d_true"]) >= 15.0) & (
        np.abs(sphere_case["d_true"]) <= 25.0
    )
    over = np.abs(d_coarse.values[shell]) - np.abs(d_fine.values[shell])
    assert over.mean() > 0.0
    # both stay inside the analytic bound at |d| = 15 A
    assert over.max() <= (0.58 * 8.0) ** 2 / (2.0 * 15.0) + 0.02


def test_open_surface_is_fine(sphere_case):
    """A surface clipped by the grid box (open mesh) is an ordinary input."""
    lo = sphere_case["centre"] - np.array([60.0, 260.0, 260.0])
    x, y, z = _grid(lo, (13, 53, 53), SPACING_A)
    c = sphere_case["centre"]
    r = np.sqrt((x - c[0]) ** 2 + (y - c[1]) ** 2 + (z - c[2]) ** 2)
    shape = ScalarField(values=r - 200.0, origin=lo, spacing=SPACING_A)
    d = mesh_signed_distance_field(shape)
    inner = np.zeros(d.values.shape, dtype=bool)
    inner[:, 3:-3, 3:-3] = True
    sel = inner & (np.abs(r - 200.0) <= 30.0)
    assert (
        np.percentile(np.abs(d.values[sel] - (r[sel] - 200.0)), 95)
        <= SHELL_ERR_P95_A
    )


def test_refuses_a_field_without_a_zero_level_set():
    values = np.ones((8, 8, 8))
    with pytest.raises(ValueError, match="no zero level set"):
        mesh_signed_distance_field(
            ScalarField(values=values, origin=np.zeros(3), spacing=10.0)
        )


@pytest.mark.parametrize("kwargs", [{"edge_a": 0.0}, {"bound_a": -1.0}])
def test_refuses_non_positive_parameters(kwargs):
    values = np.arange(-4, 4, dtype=np.float64)[None, None, :] * np.ones(
        (8, 8, 1)
    )
    with pytest.raises(ValueError):
        mesh_signed_distance_field(
            ScalarField(values=values, origin=np.zeros(3), spacing=10.0),
            **kwargs,
        )


# --- the near mask --------------------------------------------------------


def _sphere_field(sphere_case, form, dtype=np.float64):
    r, radius = sphere_case["r"], sphere_case["radius"]
    values = r - radius if form == "radial" else (r / radius) ** 2 - 1.0
    return ScalarField(
        values=values.astype(dtype),
        origin=sphere_case["lo"],
        spacing=SPACING_A,
    )


def _open_sphere_field(sphere_case):
    lo = sphere_case["centre"] - np.array([60.0, 260.0, 260.0])
    x, y, z = _grid(lo, (13, 53, 53), SPACING_A)
    c = sphere_case["centre"]
    r = np.sqrt((x - c[0]) ** 2 + (y - c[1]) ** 2 + (z - c[2]) ** 2)
    return ScalarField(values=r - 200.0, origin=lo, spacing=SPACING_A)


def _thin_slab_field(sphere_case):
    """Make a field of three z-planes through the sphere's equator.

    It is thinner than one coarse cell of the mask.
    """
    lo = sphere_case["centre"] - np.array([220.0, 120.0, 10.0])
    x, y, z = _grid(lo, (45, 25, 3), SPACING_A)
    c = sphere_case["centre"]
    r = np.sqrt((x - c[0]) ** 2 + (y - c[1]) ** 2 + (z - c[2]) ** 2)
    return ScalarField(
        values=(r - 200.0).astype(np.float32), origin=lo, spacing=SPACING_A
    )


def _plane_field(k_zero):
    """Return a flat membrane with its zero exactly on the node plane
    ``k_zero``: the mesh's vertices, and so its centroids, lie on grid
    coordinates (on a coarse-cell boundary for even ``k_zero``).
    """
    lo = np.array([101.0, 57.0, 13.0])
    _, _, z = _grid(lo, (23, 21, 25), SPACING_A)
    return ScalarField(
        values=z - (lo[2] + SPACING_A * k_zero), origin=lo, spacing=SPACING_A
    )


def _full_query_field(
    shape, *, edge_a=DEFAULT_MESH_EDGE_A, bound_a=DEFAULT_MESH_BOUND_A
):
    """Return the field of the route that queries every grid node.

    Every node is queried against the centroid tree: no near mask.
    """
    points, triangles = marching_cubes(shape, 0.0)
    tree = cKDTree(_subdivided_centroids(points, triangles, float(edge_a)))
    values = np.asarray(shape.values)
    origin = np.asarray(shape.origin, dtype=np.float64).reshape(3)
    coords = [
        origin[axis] + float(shape.spacing) * np.arange(n, dtype=np.float64)
        for axis, n in enumerate(values.shape[::-1])
    ]
    grid_z, grid_y, grid_x = np.meshgrid(
        coords[2], coords[1], coords[0], indexing="ij"
    )
    query = np.stack((grid_x.ravel(), grid_y.ravel(), grid_z.ravel()), axis=1)
    dist, _ = tree.query(
        query, distance_upper_bound=float(bound_a), workers=-1
    )
    distance = np.minimum(dist, float(bound_a)).reshape(values.shape)
    return np.where(values < 0.0, -1.0, 1.0) * distance


@pytest.mark.parametrize(
    "case",
    [
        "sphere_radial_f32",
        "sphere_quadratic",
        "toroid",
        "open_sphere",
        "toroid_edge1_bound25",
        "thin_slab",
        "plane_on_cell_boundary",
        "plane_inside_cell",
        "plane_bound7",
    ],
)
def test_near_mask_field_is_the_full_query_field_bit_for_bit(
    case, sphere_case, toroid_case
):
    kwargs = {}
    if case == "sphere_radial_f32":
        shape = _sphere_field(sphere_case, "radial", np.float32)
    elif case == "sphere_quadratic":
        shape = _sphere_field(sphere_case, "quadratic")
    elif case == "toroid":
        shape = ScalarField(
            values=toroid_case["shape"],
            origin=toroid_case["lo"],
            spacing=SPACING_A,
        )
    elif case == "open_sphere":
        shape = _open_sphere_field(sphere_case)
    elif case == "toroid_edge1_bound25":
        shape = ScalarField(
            values=toroid_case["shape"],
            origin=toroid_case["lo"],
            spacing=SPACING_A,
        )
        kwargs = {"edge_a": 1.0, "bound_a": 25.0}
    elif case == "thin_slab":
        shape = _thin_slab_field(sphere_case)
    elif case == "plane_on_cell_boundary":
        shape = _plane_field(12)
    elif case == "plane_inside_cell":
        shape = _plane_field(11)
    else:
        shape, kwargs = _plane_field(12), {"bound_a": 7.0}
    full = _full_query_field(shape, **kwargs)
    masked = mesh_signed_distance_field(shape, **kwargs)
    assert (
        masked.values.dtype == np.float64 and masked.values.shape == full.shape
    )
    assert np.array_equal(masked.values, full)
    # the mask leaves nodes out, and every node it leaves out reads the
    # saturated value
    bound = kwargs.get("bound_a", DEFAULT_MESH_BOUND_A)
    centroids = _subdivided_centroids(
        *marching_cubes(shape, 0.0), kwargs.get("edge_a", DEFAULT_MESH_EDGE_A)
    )
    near = _near_mask(
        centroids,
        np.asarray(shape.origin, dtype=np.float64),
        shape.spacing,
        shape.values.shape,
        bound,
    )
    assert near.shape == shape.values.shape and near.dtype == bool
    assert not near.all()
    assert np.all(np.abs(full[~near]) == bound)


def test_near_mask_bins_a_centroid_on_a_cell_boundary_into_both_cells():
    """A centroid on a coarse-cell boundary marks both cells as near.

    One centroid exactly on the boundary between coarse cells 2 and 3 along x,
    the bound well under a cell: the nodes of cell 2 are near (the centroid may
    be rounded into either cell), those of cell 0 are not.
    """
    origin, spacing, shape = np.array([10.0, 20.0, 30.0]), 10.0, (4, 4, 12)
    centroid = origin + np.array(
        [60.0, 5.0, 5.0]
    )  # x = 3 cells of 20 A from the origin, on the boundary
    near = _near_mask(centroid[None, :], origin, spacing, shape, bound=1.0)
    assert near.shape == shape
    # cells 2 and 3 (nodes 4-7): the centroid's own cell and its boundary twin
    assert near[0, 0, 4:8].all()
    assert not near[0, 0, :2].any()  # cell 0 is two cells from cell 2
    shifted = _near_mask(
        centroid[None, :] + np.array([1e-3, 0.0, 0.0]),
        origin,
        spacing,
        shape,
        bound=1.0,
    )
    assert (
        not shifted[0, 0, :4].any() and shifted[0, 0, 4:10].all()
    )  # inside cell 3: cells 2-4 by the dilation
