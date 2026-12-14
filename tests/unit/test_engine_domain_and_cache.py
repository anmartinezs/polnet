"""Sanity checks for the explicit grid domain and the cached grid gradient.

Two properties of the field helpers: ``build_scalar_field``
(``tests/unit/analytic_fields.py``) grids a caller-chosen box when one is
given instead of deriving it from ``surface.bounds``, and the grid gradient
behind ``gradient_normals_at`` (``field.py``) is computed once per field and
reused.
"""

import numpy as np

from polnet.sample.membranes.field import (
    gradient_normals_at,
    marching_cubes,
    ScalarField,
)
from tests.unit.analytic_fields import build_scalar_field
from polnet.sample.membranes.surfaces import Sphere

SPACING_A = 10.0


def _sphere_field(
    radius: float = 50.0, half_extent: float = 80.0
) -> ScalarField:
    """Build a sphere field on a cube centred at the origin."""
    return build_scalar_field(
        Sphere(center=(0.0, 0.0, 0.0), radius=radius),
        spacing=SPACING_A,
        domain=((-half_extent,) * 3, (half_extent,) * 3),
    )


# --- explicit grid domain ------------------------------------------------


def test_domain_fixes_grid_shape_and_origin() -> None:
    """A 300 A box at 10 A spacing grids to 31 points per axis, inclusive."""
    field = build_scalar_field(
        Sphere(center=(0.0, 0.0, 0.0), radius=50.0),
        spacing=SPACING_A,
        domain=((-150.0, -150.0, -150.0), (150.0, 150.0, 150.0)),
    )

    assert field.values.shape == (31, 31, 31), field.values.shape
    assert np.allclose(field.origin, (-150.0, -150.0, -150.0))
    assert field.spacing == SPACING_A

    # Inclusive convention: ceil(extent / spacing) + 1 samples per axis, so
    # the last node sits on the hi corner when the box divides evenly.
    n_z, n_y, n_x = field.values.shape
    last_node = field.origin + field.spacing * (np.array([n_x, n_y, n_z]) - 1)
    assert np.allclose(last_node, (150.0, 150.0, 150.0))


def test_domain_does_not_consult_surface_bounds() -> None:
    """With an explicit domain, ``surface.bounds`` is never called."""

    class BoundsSpy(Sphere):
        def bounds(self, margin: float = 0.0):
            raise AssertionError(
                "bounds must not be called when domain is set"
            )

    field = build_scalar_field(
        BoundsSpy(center=(0.0, 0.0, 0.0), radius=50.0),
        spacing=SPACING_A,
        domain=((-60.0, -60.0, -60.0), (60.0, 60.0, 60.0)),
    )

    assert field.values.shape == (13, 13, 13), field.values.shape


def test_domain_none_matches_the_bounds_derivation() -> None:
    """Without a domain the box is the one of ``surface.bounds``.

    Same box, shape, origin and values.
    """
    sphere = Sphere(center=(5.0, -3.0, 2.0), radius=20.0)
    spacing, margin = 2.0, 10.0

    field = build_scalar_field(sphere, spacing, margin)

    # The derivation from ``surface.bounds``, recomputed here independently
    # of the producer.
    lo, hi = sphere.bounds(margin)
    n_x, n_y, n_z = (np.ceil((hi - lo) / spacing).astype(int) + 1).tolist()
    assert field.values.shape == (n_z, n_y, n_x), field.values.shape
    assert np.allclose(field.origin, lo)

    # And the two paths agree value by value over the very same box.
    explicit = build_scalar_field(sphere, spacing=spacing, domain=(lo, hi))
    assert np.array_equal(field.values, explicit.values)
    assert np.array_equal(field.origin, explicit.origin)


def test_clipping_leaves_the_mesh_open_at_the_box_faces() -> None:
    """A box smaller than the surface yields a mesh cut open at its faces."""
    half_extent = 60.0  # a 120 A box, well inside a radius-100 A sphere
    field = build_scalar_field(
        Sphere(center=(0.0, 0.0, 0.0), radius=100.0),
        spacing=5.0,
        domain=((-half_extent,) * 3, (half_extent,) * 3),
    )

    points, triangles = marching_cubes(field)

    assert len(points) > 0, "the box corners cross the sphere, expect a mesh"
    assert len(triangles) > 0
    on_box_face = np.isclose(np.abs(points), half_extent).any(axis=1)
    assert on_box_face.sum() > 0, "no vertices on the box faces: not clipped"


# --- lazy gradient cache -------------------------------------------------


def test_grid_gradient_is_cached() -> None:
    """Repeated access returns the same array object, and queries reuse it."""
    field = _sphere_field()

    first = field.grid_gradient
    assert field.grid_gradient is first, "gradient must be cached"

    gradient_normals_at(field, np.array([[50.0, 0.0, 0.0]]))
    assert field.grid_gradient is first, "a normals query must not recompute"


def test_grid_gradient_uses_physical_spacing() -> None:
    """The cache differentiates per A, not per grid index."""
    field = _sphere_field()
    spacing = field.spacing

    g_z, g_y, g_x = np.gradient(
        field.values, spacing, spacing, spacing, edge_order=2
    )
    per_angstrom = np.stack((g_x, g_y, g_z), axis=-1)
    assert np.array_equal(field.grid_gradient, per_angstrom)

    g_z_i, g_y_i, g_x_i = np.gradient(field.values)
    per_index = np.stack((g_x_i, g_y_i, g_z_i), axis=-1)
    assert not np.allclose(field.grid_gradient, per_index)


def test_cached_normals_match_a_fresh_gradient() -> None:
    """The cache changes performance only, never the normals it feeds."""
    field = _sphere_field()

    rng = np.random.default_rng(0)
    directions = rng.normal(size=(64, 3))
    directions /= np.linalg.norm(directions, axis=1, keepdims=True)
    query_points = directions * rng.uniform(30.0, 70.0, size=(64, 1))

    cached = gradient_normals_at(field, query_points)

    # Reference: a full-volume gradient computed here, in the test, and given
    # to a second field. cached_property is a non-data descriptor, so this
    # pre-seeded entry wins over it and the reference bypasses the cache
    # implementation under test while sharing the interpolation.
    reference = ScalarField(
        values=field.values, origin=field.origin, spacing=field.spacing
    )
    g_z, g_y, g_x = np.gradient(
        np.asarray(field.values, dtype=np.float64), field.spacing
    )
    reference.__dict__["grid_gradient"] = np.stack((g_x, g_y, g_z), axis=-1)
    fresh = gradient_normals_at(reference, query_points)

    assert np.max(np.abs(cached - fresh)) < 1e-12
