"""Unit tests for the membrane-protein frame (``protein_frame.py``).

The field is the closed-form sphere distance on the VOI grid
(``lipids.sphere_distance_field``, a test oracle), so the exact normal and
level sets are known.
"""

import numpy as np
import pytest

from polnet.sample.membranes import lipids as lp
from polnet.sample.membranes.protein_frame import (
    membrane_domain_mask,
    protein_pose,
    side_sign,
    surface_frame,
)
from polnet.utils.affine import quat_to_mat

CENTRE = np.array([300.0, 310.0, 290.0])
RADIUS = 200.0
V_SIZE = 10.0


@pytest.fixture(scope="module")
def field():
    return lp.sphere_distance_field(CENTRE, RADIUS, (61, 62, 60), V_SIZE)


def _points_near_sphere(rng, n, spread_a):
    """Random points within ``spread_a`` of the sphere, away from the box."""
    u = rng.normal(size=(n, 3))
    u /= np.linalg.norm(u, axis=1, keepdims=True)
    r = RADIUS + rng.uniform(-spread_a, spread_a, size=n)
    return CENTRE + r[:, None] * u, u


def test_side_sign():
    assert side_sign("outer") == 1.0
    assert side_sign("inner") == -1.0
    assert side_sign(" Inner ") == -1.0
    with pytest.raises(ValueError):
        side_sign("up")


@pytest.mark.parametrize("side", ["outer", "inner"])
@pytest.mark.parametrize("depth", [0.0, 5.0, -8.0])
def test_surface_frame_lands_on_the_level_set(field, side, depth):
    rng = np.random.default_rng(7)
    points, radial = _points_near_sphere(rng, 500, 12.0)
    anchors, normals = surface_frame(field, points, side, depth)
    target = side_sign(side) * depth
    # on the level set of the interpolated field itself
    d = lp.field_values_at(field, anchors)
    assert np.abs(d - target).max() < 1e-6
    # unit outward normals, close to the exact radial direction
    np.testing.assert_allclose(
        np.linalg.norm(normals, axis=1), 1.0, atol=1e-12
    )
    exact = (anchors - CENTRE) / np.linalg.norm(
        anchors - CENTRE, axis=1, keepdims=True
    )
    angle = np.degrees(
        np.arccos(np.clip(np.einsum("ij,ij->i", normals, exact), -1, 1))
    )
    assert angle.max() < 1.0
    # and the anchor moved along the normal, not sideways
    np.testing.assert_allclose(
        np.einsum(
            "ij,ij->i",
            (anchors - CENTRE)
            / np.linalg.norm(anchors - CENTRE, axis=1, keepdims=True),
            radial,
        ),
        1.0,
        atol=1e-4,
    )


def test_surface_frame_single_point_and_vanishing_gradient(field):
    anchors, normals = surface_frame(
        field, CENTRE + [RADIUS, 0.0, 0.0], "outer"
    )
    assert anchors.shape == (1, 3) and normals.shape == (1, 3)
    np.testing.assert_allclose(normals[0], [1.0, 0.0, 0.0], atol=1e-6)
    # a flat field has no normal: NaN, not an exception
    flat = lp.ScalarField(
        values=np.zeros((4, 4, 4)), origin=np.zeros(3), spacing=V_SIZE
    )
    anchors, normals = surface_frame(flat, [[10.0, 10.0, 10.0]], "outer")
    assert np.isnan(normals).all()
    anchors, normals = surface_frame(flat, [[10.0, 10.0, 10.0]], "outer", 3.0)
    assert np.isnan(normals).all() and np.isnan(anchors).all()


@pytest.mark.parametrize("side", ["outer", "inner"])
def test_protein_pose_sends_z_to_the_signed_normal(side):
    rng = np.random.default_rng(11)
    s = side_sign(side)
    normals = rng.normal(size=(200, 3))
    normals /= np.linalg.norm(normals, axis=1, keepdims=True)
    # the two collinear cases of the alignment
    normals[0] = [0.0, 0.0, 1.0]
    normals[1] = [0.0, 0.0, -1.0]
    for n, phi in zip(normals, rng.uniform(-np.pi, np.pi, len(normals))):
        q = protein_pose(n, phi, side)
        assert q[0] >= 0.0
        assert np.linalg.norm(q) == pytest.approx(1.0)
        np.testing.assert_allclose(
            quat_to_mat(q) @ [0.0, 0.0, 1.0], s * n, atol=1e-12
        )


def test_protein_pose_azimuth_spins_about_the_axis():
    n = np.array([0.3, -0.5, 0.81])
    n /= np.linalg.norm(n)
    r0 = quat_to_mat(protein_pose(n, 0.0, "outer"))
    r1 = quat_to_mat(protein_pose(n, 0.7, "outer"))
    # same axis, rotated by 0.7 rad about it
    np.testing.assert_allclose(r0[:, 2], r1[:, 2], atol=1e-12)
    cos = np.dot(r0[:, 0], r1[:, 0])
    assert cos == pytest.approx(np.cos(0.7), abs=1e-12)
    np.testing.assert_allclose(
        quat_to_mat(protein_pose(n, 0.7 + 2 * np.pi, "outer")), r1, atol=1e-12
    )


def test_membrane_domain_mask_is_the_band(field):
    rng = np.random.default_rng(5)
    points, _ = _points_near_sphere(rng, 1000, 60.0)
    d = np.linalg.norm(points - CENTRE, axis=1) - RADIUS
    mask = membrane_domain_mask(field, points, 25.0)
    assert mask.dtype == bool and mask.shape == (1000,)
    # trilinear on the exact sphere distance: off by < 0.3 A at 10 A spacing
    clear = np.abs(np.abs(d) - 25.0) > 0.3
    np.testing.assert_array_equal(mask[clear], (np.abs(d) <= 25.0)[clear])


def test_field_values_at_reads_a_float32_view_like_the_float64_field(field):
    """The sample keeps a lipid field as a float32 view of its band array."""
    values_xyz = np.ascontiguousarray(
        field.values.transpose(2, 1, 0), dtype=np.float32
    )
    view = lp.ScalarField(
        values=values_xyz.transpose(2, 1, 0),
        origin=field.origin,
        spacing=V_SIZE,
    )
    assert np.shares_memory(view.values, values_xyz)
    quantised = lp.quantise_field(field)
    rng = np.random.default_rng(2)
    points, _ = _points_near_sphere(rng, 300, 40.0)
    np.testing.assert_array_equal(
        lp.field_values_at(view, points), lp.field_values_at(quantised, points)
    )
