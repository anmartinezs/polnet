"""Unit tests for the pure placement-recurrence layer, ``actin.frames``.

VTK-free: every function under test takes and returns numpy arrays
or floats, per the ``frames.py`` module contract.
"""

import math

import numpy as np
import pytest

from polnet.sample.filaments.actin.arp23.geom import (
    ACT_LOCAL_AZIMUTH,
    DAUGHTER_AXIS,
    DAUGHTER_RADIAL,
)
from polnet.sample.filaments.actin.frames import (
    place_frame,
    seed_azimuth_for_radial,
    spin_frame,
    spin_step_deg,
    transport_quat,
)
from polnet.utils.affine import (
    angle_axis_to_quat,
    rot_to_quat,
    rot_vect_quat,
    vector_module,
    vect_to_zmat,
)

# ---------------------------------------------------------------------------
# spin_step_deg
# ---------------------------------------------------------------------------


def test_spin_step_deg_matches_closed_form():
    assert spin_step_deg(27.8, 51.7) == pytest.approx(360 * 27.8 / 51.7)


# ---------------------------------------------------------------------------
# place_frame
# ---------------------------------------------------------------------------


def test_place_frame_returns_unit_quaternion():
    q = place_frame(np.asarray((0.3, -0.7, 1.0)), 37.0)
    assert vector_module(q) == pytest.approx(1.0)


def test_place_frame_zero_spin_matches_tangent_alignment():
    """With zeta = 0, place_frame reduces to the bare tangent align.

    Asserted against the actual composing call, not a literal, per
    the module contract: ``place_frame`` is the one place where
    ``vect_to_zmat``, ``rot_to_quat`` and ``angle_axis_to_quat``
    compose.
    """
    t = np.asarray((0.0, 0.0, 1.0))
    expected = rot_to_quat(vect_to_zmat(t, mode="passive"))
    np.testing.assert_allclose(place_frame(t, 0.0), expected, atol=1e-12)


def test_place_frame_ninety_deg_spin_rotates_local_x_ninety_about_t():
    """zeta = 90 spins local +x by 90 deg about t = (0, 0, 1).

    Not +y: as the zero-spin test above pins, ``vect_to_zmat``'s
    Euler chart puts an extra fixed 180 deg turn about z into the
    alignment quaternion at this exact pole (t along z), so the
    composed rotation carries local +x to -y here, not the naive
    right-hand-rule +y. This asserts the actual, existing
    composition rather than that naive expectation.
    """
    t = np.asarray((0.0, 0.0, 1.0))
    q = place_frame(t, 90.0)
    rotated_x = rot_vect_quat(np.asarray((1.0, 0.0, 0.0)), q)
    np.testing.assert_allclose(
        rotated_x, np.asarray((0.0, -1.0, 0.0)), atol=1e-12
    )


# ---------------------------------------------------------------------------
# transport_quat
# ---------------------------------------------------------------------------


def test_transport_quat_maps_t_from_onto_t_to_generic_pair():
    t_from = np.asarray((1.0, 2.0, -0.5))
    t_to = np.asarray((-0.3, 1.0, 0.8))
    q = transport_quat(t_from, t_to)
    mapped = rot_vect_quat(t_from / vector_module(t_from), q)
    np.testing.assert_allclose(mapped, t_to / vector_module(t_to), atol=1e-12)


def test_transport_quat_parallel_is_identity():
    t_from = np.asarray((0.0, 0.0, 2.0))
    t_to = np.asarray((0.0, 0.0, 5.0))
    q = transport_quat(t_from, t_to)
    np.testing.assert_allclose(q, np.asarray((1.0, 0.0, 0.0, 0.0)), atol=1e-12)


def test_transport_quat_antiparallel_is_180_degrees():
    t_from = np.asarray((0.0, 0.0, 1.0))
    t_to = np.asarray((0.0, 0.0, -1.0))
    q = transport_quat(t_from, t_to)
    assert q[0] == pytest.approx(0.0, abs=1e-12)
    mapped = rot_vect_quat(t_from, q)
    np.testing.assert_allclose(mapped, t_to, atol=1e-12)


def test_transport_quat_is_exact_for_nearly_parallel_tangents():
    """A turn far below the resolution of an inverse cosine
    (about 1.5e-8 rad in double precision) is still carried."""
    t_from = np.asarray((0.0, 0.0, 1.0))
    t_to = np.asarray((1.0e-9, 0.0, 1.0))
    t_to = t_to / vector_module(t_to)
    q = transport_quat(t_from, t_to)
    mapped = rot_vect_quat(t_from, q)
    np.testing.assert_allclose(mapped, t_to, atol=1e-15)
    assert mapped[0] == pytest.approx(1.0e-9, rel=1e-6)


def test_transport_quat_carries_no_spin():
    """No roll about the transported axis: for t_from = z and t_to
    in the xz-plane, local x must map into the xz-plane too."""
    t_from = np.asarray((0.0, 0.0, 1.0))
    t_to = np.asarray((1.0, 0.0, 1.0))
    q = transport_quat(t_from, t_to)
    mapped_x = rot_vect_quat(np.asarray((1.0, 0.0, 0.0)), q)
    assert mapped_x[1] == pytest.approx(0.0, abs=1e-12)


# ---------------------------------------------------------------------------
# spin_frame
# ---------------------------------------------------------------------------


def test_spin_frame_ninety_deg_rotates_local_x_ninety_about_t():
    t = np.asarray((0.3, -0.7, 1.0))
    t = t / vector_module(t)
    q_ref = transport_quat(np.asarray((0.0, 0.0, 1.0)), t)

    q0 = spin_frame(q_ref, t, 0.0)
    q90 = spin_frame(q_ref, t, 90.0)

    x0 = rot_vect_quat(np.asarray((1.0, 0.0, 0.0)), q0)
    x90 = rot_vect_quat(np.asarray((1.0, 0.0, 0.0)), q90)

    ang = math.degrees(math.acos(np.clip(np.dot(x0, x90), -1.0, 1.0)))
    assert ang == pytest.approx(90.0, abs=1e-9)
    # And about the right axis: t is normal to the plane of x0, x90.
    assert abs(np.dot(np.cross(x0, x90), t)) == pytest.approx(
        vector_module(np.cross(x0, x90)), abs=1e-9
    )


# ---------------------------------------------------------------------------
# seed_azimuth_for_radial
# ---------------------------------------------------------------------------


def _world_radial(v_seed_n, az0, local_azimuth_deg):
    local_radial = rot_vect_quat(
        np.asarray((1.0, 0.0, 0.0)),
        angle_axis_to_quat(local_azimuth_deg, 0.0, 0.0, 1.0),
    )
    return rot_vect_quat(local_radial, place_frame(v_seed_n, az0))


@pytest.mark.parametrize("az0", [0.0, 180.0])
def test_seed_azimuth_for_radial_recovers_az0_at_symmetric_points(az0):
    """Exact recovery at az0 = 0 and az0 = 180."""
    local_azimuth_deg = 169.0529425510
    v_seed = np.asarray((0.4, -1.2, 2.3))
    v_seed_n = v_seed / vector_module(v_seed)

    radial = _world_radial(v_seed_n, az0, local_azimuth_deg)
    solved = seed_azimuth_for_radial(v_seed, radial, local_azimuth_deg)
    wrapped_diff = (solved - az0 + 180.0) % 360.0 - 180.0
    assert wrapped_diff == pytest.approx(0.0, abs=1e-6)


@pytest.mark.parametrize(
    "v_seed",
    [
        np.asarray((0.4, -1.2, 2.3)),
        np.asarray((1.0, 0.0, 0.0)),
        np.asarray((-0.6, 0.9, -1.4)),
    ],
)
@pytest.mark.parametrize("az0", [47.5, -120.0, 3.0, 179.0])
def test_seed_azimuth_for_radial_recovers_generic_az0(az0, v_seed):
    """A generic az0 round-trips exactly through place_frame.

    Covers azimuths and seed directions away from the az0 = 0 / 180
    special cases above.
    """
    local_azimuth_deg = 169.0529425510
    v_seed_n = v_seed / vector_module(v_seed)

    radial = _world_radial(v_seed_n, az0, local_azimuth_deg)
    solved = seed_azimuth_for_radial(v_seed, radial, local_azimuth_deg)
    wrapped_diff = (solved - az0 + 180.0) % 360.0 - 180.0
    assert wrapped_diff == pytest.approx(0.0, abs=1e-9)


def test_seed_azimuth_for_radial_matches_fitted_daughter_pair():
    """The real DAUGHTER_AXIS / DAUGHTER_RADIAL pair round-trips too.

    A wrong decomposition axis in ``seed_azimuth_for_radial`` misses
    this pair by 22.2 degrees.
    """
    v_seed_n = DAUGHTER_AXIS / vector_module(DAUGHTER_AXIS)
    az0 = seed_azimuth_for_radial(
        DAUGHTER_AXIS, DAUGHTER_RADIAL, ACT_LOCAL_AZIMUTH
    )
    achieved = _world_radial(v_seed_n, az0, ACT_LOCAL_AZIMUTH)
    np.testing.assert_allclose(achieved, DAUGHTER_RADIAL, atol=1e-9)
