"""Sanity checks of the exact signed distance and of its test generator.

The distance is the one of ``field.py``.

The placement runs on a signed distance field ``d``, negative inside, whose
``d = +/-offset`` iso-surfaces are the two leaflets. The analytic distance
must be *exact* -- the engine has ``f`` in closed form for its test geometry,
so nothing here may carry a discretisation error it could have avoided.

Every fixture uses an **off-origin centre**, and the ellipsoid uses unequal
semi-axes: a surface centred on the origin would hide a dropped centre, and
equal scales would hide a transposition. The off-origin centre also moves the
coordinate planes off the grid nodes for some axes and leaves them on for
others, which is the case the coordinate floor of the root solve exists for.

Two references are used, and neither reuses the code under test:

* the **sphere** has a closed-form distance, written out again here;
* the **ellipsoid** is checked against a brute-force nearest-point search
  over a dense cloud of its own exact parametrisation.
  A cloud can only *over*-state a distance, so the one-sided comparison
  ``mine <= brute`` is a real test of a minimiser, and the gap is bounded by
  the cloud's own spacing.

Iso-surface deviation is measured as ``| true distance of the vertex | -
offset``, never as the distance from the vertex to a cloud of the parallel
surface: a vertex sitting perfectly on the parallel surface still misses the
nearest *cloud point* by half the cloud spacing, so that metric measures the
reference's resolution rather than the field's error (it reads 0.39 A at
400 000 cloud points and 0.23 A at 1 200 000 for the same field). Distance to
a cloud of the **base** surface, by contrast, is second-order accurate at the
~19.55 A working distance, and is stable to 0.0005 A between a 400 000-point
and a 2 000 000-point cloud.
"""

import numpy as np
import pytest
from scipy.spatial import cKDTree

from polnet.sample.membranes.field import (
    analytic_signed_distance,
    gradient_normals_at,
    marching_cubes,
    ScalarField,
)
from tests.unit.analytic_fields import (
    analytic_signed_distance_field,
    build_scalar_field,
    distance_field_domain,
)
from polnet.sample.membranes.surfaces import Ellipsoid, Sphere, Surface

# All lengths in A.
OFFSET_A = 19.55  # D_PP / 2 for POPC
D_PP_A = 2.0 * OFFSET_A  # 39.10
SIGMA_A = 7.5
SPACING_A = 5.0  # the required grid voxel (analytic_fields)
SHELL_A = OFFSET_A + 3.0 * SIGMA_A  # 42.05: where |grad d| is asserted

SPHERE_CENTER = np.array([17.0, -23.0, 11.0])
SPHERE_RADIUS = 200.0
ELLIPSOID_CENTER = np.array([30.0, -20.0, 15.0])
ELLIPSOID_SEMI = np.array([220.0, 150.0, 100.0])


# --- Fixtures ------------------------------------------------------------


@pytest.fixture(scope="module")
def sphere() -> Sphere:
    """Return the fixture sphere, off-origin."""
    return Sphere(center=SPHERE_CENTER, radius=SPHERE_RADIUS)


@pytest.fixture(scope="module")
def ellipsoid() -> Ellipsoid:
    """Return the fixture ellipsoid: three distinct semi-axes, off-origin."""
    return Ellipsoid(center=ELLIPSOID_CENTER, semi_axes=ELLIPSOID_SEMI)


@pytest.fixture(scope="module")
def sphere_field(sphere: Sphere) -> ScalarField:
    """Return the exact signed distance field of the fixture sphere."""
    return analytic_signed_distance_field(sphere, SPACING_A)


@pytest.fixture(scope="module")
def ellipsoid_field(ellipsoid: Ellipsoid) -> ScalarField:
    """Return the exact signed distance field of the fixture ellipsoid."""
    return analytic_signed_distance_field(ellipsoid, SPACING_A)


@pytest.fixture(scope="module")
def ellipsoid_tree() -> cKDTree:
    """Return a brute-force nearest-point index over the exact ellipsoid."""
    return cKDTree(_ellipsoid_cloud(400_000))


# --- Helpers -------------------------------------------------------------


def _ellipsoid_cloud(n_points: int) -> np.ndarray:
    """Return ``n_points`` points lying exactly on the fixture ellipsoid.

    A Fibonacci lattice on the unit sphere scaled by the semi-axes: the exact
    parametrisation, independent of anything in
    ``polnet.sample.membranes.field``.
    """
    index = np.arange(n_points) + 0.5
    polar = np.arccos(1.0 - 2.0 * index / n_points)
    azimuth = np.pi * (1.0 + 5.0**0.5) * index
    unit = np.stack(
        (
            np.sin(polar) * np.cos(azimuth),
            np.sin(polar) * np.sin(azimuth),
            np.cos(polar),
        ),
        axis=-1,
    )
    return ELLIPSOID_CENTER + unit * ELLIPSOID_SEMI


def _gradient_norm_in_shell(field: ScalarField) -> np.ndarray:
    """Return ``|grad d|`` at the nodes of the working shell."""
    norms = np.linalg.norm(field.grid_gradient, axis=-1)
    return norms[np.abs(field.values) <= SHELL_A]


def _radial_d_pp(field: ScalarField, center: np.ndarray) -> float:
    """Return D_PP as the radial gap between the two leaflet iso-surfaces."""
    radii = []
    for isovalue in (+OFFSET_A, -OFFSET_A):
        points, _ = marching_cubes(field, isovalue)
        assert len(points) > 0, f"the iso-surface at {isovalue} is empty"
        radii.append(np.median(np.linalg.norm(points - center, axis=1)))
    return float(radii[0] - radii[1])


def _iso_deviation(
    field: ScalarField, tree: cKDTree, isovalue: float
) -> np.ndarray:
    """Return ``| true distance to the surface | - |isovalue|`` per vertex."""
    points, _ = marching_cubes(field, isovalue)
    assert len(points) > 0, f"the iso-surface at {isovalue} is empty"
    distance, _ = tree.query(points)
    return np.abs(distance - abs(isovalue))


class _MaskOnlySurface(Surface):
    """A surface with no closed-form distance, standing in for curvatubes."""

    def evaluate(self, points: np.ndarray) -> np.ndarray:
        """Evaluate a cube, negative inside."""
        return (
            np.max(np.abs(np.asarray(points, dtype=np.float64)), axis=1) - 60.0
        )

    def bounds(self, margin: float) -> tuple[np.ndarray, np.ndarray]:
        """Return the cube's box, padded."""
        extent = 60.0 + float(margin)
        return np.full(3, -extent), np.full(3, extent)


# --- the representation --------------------------------------------------


def test_field_is_a_congruent_scalar_field(
    sphere: Sphere, sphere_field: ScalarField
) -> None:
    """``d`` is a ``ScalarField`` on the same grid ``build_scalar_field`` uses.

    The placement rests on this: because ``d`` is an ordinary
    ``ScalarField``, ``marching_cubes``, ``grid_gradient`` and
    ``gradient_normals_at`` consume it unchanged.
    """
    domain = distance_field_domain(sphere, SPACING_A)
    reference = build_scalar_field(sphere, SPACING_A, domain=domain)

    assert isinstance(sphere_field, ScalarField)
    assert sphere_field.values.shape == reference.values.shape
    assert sphere_field.spacing == SPACING_A
    np.testing.assert_allclose(sphere_field.origin, reference.origin)
    np.testing.assert_allclose(sphere_field.origin, domain[0])


def test_default_domain_brackets_the_working_shell(
    sphere: Sphere, sphere_field: ScalarField
) -> None:
    """The box carries ``+/-(offset + 3 sigma)`` plus voxels of headroom."""
    expected_margin = OFFSET_A + 3.0 * SIGMA_A + 3.0 * SPACING_A
    own_lo, own_hi = sphere.bounds(0.0)
    lo, hi = distance_field_domain(sphere, SPACING_A)

    np.testing.assert_allclose(lo, own_lo - expected_margin)
    np.testing.assert_allclose(hi, own_hi + expected_margin)

    # And the gridded field really reaches past the shell on both sides.
    assert sphere_field.values.min() <= -SHELL_A
    assert sphere_field.values.max() >= +SHELL_A


def test_gradient_normals_on_d_are_the_leaflet_normals(
    sphere: Sphere, sphere_field: ScalarField
) -> None:
    """``gradient_normals_at(d)`` returns unit ``grad d``, i.e. the normal.

    Checked at the vertices of the outer leaflet iso-surface against the
    sphere's closed-form radial normal, ``(p - c) / ||p - c||``.
    """
    points, _ = marching_cubes(sphere_field, +OFFSET_A)
    normals = gradient_normals_at(sphere_field, points)

    np.testing.assert_allclose(
        np.linalg.norm(normals, axis=1), 1.0, atol=1e-12
    )
    radial = points - sphere.center
    radial /= np.linalg.norm(radial, axis=1, keepdims=True)
    cosine = np.sum(normals * radial, axis=1)
    angle_deg = np.degrees(np.arccos(np.clip(cosine, -1.0, 1.0)))
    assert np.median(angle_deg) < 0.1, f"median {np.median(angle_deg)} deg"


# --- the analytic generators, per surface --------------------------------


def test_sphere_distance_is_the_closed_form(sphere: Sphere) -> None:
    """``d = ||p - c|| - r``, to the last bit, at arbitrary points."""
    rng = np.random.default_rng(0)
    points = rng.uniform(
        SPHERE_CENTER - 300.0, SPHERE_CENTER + 300.0, size=(20_000, 3)
    )
    expected = np.linalg.norm(points - SPHERE_CENTER, axis=1) - SPHERE_RADIUS
    np.testing.assert_allclose(
        analytic_signed_distance(sphere, points), expected, atol=0.0, rtol=0.0
    )


@pytest.mark.parametrize("name", ["sphere"])
def test_unit_gradient_on_the_exact_route(
    name: str, request: pytest.FixtureRequest
) -> None:
    """``|grad d| ~ 1`` in the working shell: median >= 0.999, p05 >= 0.997.

    This is the property that makes ``d`` a *distance* rather than just a
    field with the right zero set, and the reason the placement can read the
    leaflet normal straight off its gradient.
    """
    norms = _gradient_norm_in_shell(request.getfixturevalue(f"{name}_field"))
    assert norms.size > 0
    assert np.median(norms) >= 0.999
    assert np.percentile(norms, 5) >= 0.997


@pytest.mark.parametrize("name", ["sphere", "ellipsoid"])
def test_sign_follows_evaluate(
    name: str, request: pytest.FixtureRequest
) -> None:
    """``d < 0`` exactly where ``surface.evaluate < 0``, node for node."""
    surface = request.getfixturevalue(name)
    field = request.getfixturevalue(f"{name}_field")

    n_z, n_y, n_x = field.values.shape
    origin, spacing = field.origin, field.spacing
    grid_z, grid_y, grid_x = np.meshgrid(
        origin[2] + spacing * np.arange(n_z),
        origin[1] + spacing * np.arange(n_y),
        origin[0] + spacing * np.arange(n_x),
        indexing="ij",
    )
    points = np.stack((grid_x.ravel(), grid_y.ravel(), grid_z.ravel()), axis=1)

    np.testing.assert_array_equal(
        field.values.ravel() < 0.0, surface.evaluate(points) < 0.0
    )


def test_sphere_d_pp_is_the_target(
    sphere: Sphere, sphere_field: ScalarField
) -> None:
    """The ``d = +/-offset`` iso-surfaces are 39.10 A apart, to <= 0.1 A."""
    d_pp = _radial_d_pp(sphere_field, SPHERE_CENTER)
    assert abs(d_pp - D_PP_A) <= 0.1, f"D_PP = {d_pp:.4f} A"


def test_ellipsoid_solver_never_overstates_the_distance(
    ellipsoid: Ellipsoid, ellipsoid_tree: cKDTree
) -> None:
    """The exact solve is bounded above by a brute-force nearest-point search.

    A finite cloud can only over-state a distance, so a minimiser must come
    out at or below it; the gap the other way is the cloud's own resolution,
    which is why only its *median* is gated tightly -- a query point sitting
    almost on the surface misses the nearest cloud point by half the cloud
    spacing, first order, and that tail says nothing about the solve.
    The query points include whole coordinate planes of the ellipsoid, which
    is the degenerate case the coordinate floor of the solve exists for, and
    the centre, whose answer is the shortest semi-axis.
    """
    rng = np.random.default_rng(2)
    points = rng.uniform(
        ELLIPSOID_CENTER - 300.0, ELLIPSOID_CENTER + 300.0, size=(20_000, 3)
    )
    degenerate = ELLIPSOID_CENTER + np.array(
        [
            [0.0, 0.0, 0.0],  # the centre: nearest surface point at min(e)
            [0.0, 0.0, 50.0],
            [0.0, 120.0, 0.0],
            [150.0, 0.0, 0.0],
            [220.0, 0.0, 0.0],  # exactly on the surface
        ]
    )
    points = np.vstack((points, degenerate))

    mine = np.abs(analytic_signed_distance(ellipsoid, points))
    brute, _ = ellipsoid_tree.query(points)

    assert np.max(mine - brute) <= 1e-6
    assert np.median(brute - mine) < 0.01
    assert np.max(brute - mine) < 1.0
    assert mine[-5] == pytest.approx(ELLIPSOID_SEMI.min(), abs=1e-6)
    assert mine[-1] == pytest.approx(0.0, abs=1e-6)


def test_ellipsoid_iso_surfaces_are_the_true_parallel_surfaces(
    ellipsoid_field: ScalarField, ellipsoid_tree: cKDTree
) -> None:
    """Both leaflet isos sit 19.55 A from the ellipsoid, to <= 0.2 A median.

    Deviation is measured along the normal, as ``| true distance | - offset``
    (module docstring), against a cloud of the exact ellipsoid.
    """
    for isovalue in (+OFFSET_A, -OFFSET_A):
        deviation = _iso_deviation(ellipsoid_field, ellipsoid_tree, isovalue)
        assert np.median(deviation) <= 0.2, (
            f"iso {isovalue:+.2f}: median deviation "
            f"{np.median(deviation):.4f} A"
        )


def test_ellipsoid_unit_gradient(ellipsoid_field: ScalarField) -> None:
    """``|grad d|`` median >= 0.999 on the ellipsoid's working shell.

    Only the median is gated. The ellipsoid's tightest curvature radius is
    45.5 A, barely outside the 42.05 A shell, so the innermost nodes at the
    long-axis tips approach the medial axis, where a distance function is not
    differentiable at all and no finite difference can be unit.
    """
    norms = _gradient_norm_in_shell(ellipsoid_field)
    assert np.median(norms) >= 0.999


def test_surface_without_a_closed_form_is_refused() -> None:
    """A surface with no true-distance generator says so, and says where to go.

    This is the curvatubes case: no closed-form ``f``, hence no analytic
    distance; production measures the distance to the meshed zero level set
    (``mesh_signed_distance_field``) instead.
    """
    surface = _MaskOnlySurface()
    with pytest.raises(
        NotImplementedError, match="mesh_signed_distance_field"
    ):
        analytic_signed_distance(surface, np.zeros((1, 3)))
