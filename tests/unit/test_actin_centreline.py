"""Unit tests for the pure worm-like-chain centreline, ``actin.centreline``.

VTK-free: every object under test takes and returns numpy arrays,
floats or a frozen dataclass, per the ``centreline.py`` module
contract.
"""

import math

import numpy as np
import pytest

from polnet.sample.filaments.actin.centreline import (
    WLCParams,
    WLCTangent,
    draw_cos_theta,
)
from polnet.sample.filaments.actin.frames import spin_frame, transport_quat
from polnet.utils.affine import rot_vect_quat, vector_module

Z = np.asarray((0.0, 0.0, 1.0))
IDENTITY_Q = np.asarray((1.0, 0.0, 0.0, 0.0))

# ---------------------------------------------------------------------------
# WLCParams
# ---------------------------------------------------------------------------


class TestWLCParams:
    def test_rejects_non_positive_step(self):
        with pytest.raises(ValueError):
            WLCParams(step=0.0, p_len=100.0)

    def test_rejects_non_positive_p_len(self):
        with pytest.raises(ValueError):
            WLCParams(step=10.0, p_len=-1.0)

    def test_kappa_is_p_len_over_step(self):
        params = WLCParams(step=2.0, p_len=10.0)
        assert params.kappa == pytest.approx(5.0)


# ---------------------------------------------------------------------------
# draw_cos_theta
# ---------------------------------------------------------------------------


class TestDrawCosTheta:
    def test_mean_within_two_percent_of_the_density_mean_at_kappa_fifty(self):
        params = WLCParams(step=1.0, p_len=50.0)
        # Mean of the Kratky-Porod density: coth(kappa) - 1 / kappa.
        expected = 1.0 / math.tanh(50.0) - 1.0 / 50.0
        np.random.seed(0)
        draws = np.asarray([draw_cos_theta(params) for _ in range(20000)])
        assert np.all(draws >= -1.0) and np.all(draws <= 1.0)
        mean = float(np.mean(draws))
        assert abs(mean - expected) < 0.02 * abs(expected)


# ---------------------------------------------------------------------------
# WLCTangent -- the transport invariant
# ---------------------------------------------------------------------------


class TestWLCTangentTransportInvariant:
    def test_advance_keeps_unit_tangent_unit_reference_and_transport(self):
        """After every step: tangent is unit, q_ref is a unit
        quaternion, and rot_vect_quat(z, q_ref) equals the current
        tangent -- the parallel-transport invariant."""
        np.random.seed(3)
        params = WLCParams(step=10.0, p_len=100.0)
        walk = WLCTangent(params, Z, IDENTITY_Q)

        for _ in range(50):
            t = walk.advance()
            assert vector_module(t) == pytest.approx(1.0, abs=1e-12)
            assert vector_module(walk.q_ref) == pytest.approx(1.0, abs=1e-12)
            image = rot_vect_quat(Z, walk.q_ref)
            np.testing.assert_allclose(image, walk.tangent, atol=1e-9)
            np.testing.assert_allclose(image, t, atol=1e-9)


# ---------------------------------------------------------------------------
# transport_quat (re-exported from .frames, exercised here against the
# walk's own tangent pairs)
# ---------------------------------------------------------------------------


class TestTransportQuat:
    def test_maps_t_from_onto_t_to_generic_pair(self):
        t_from = np.asarray((1.0, 2.0, -0.5))
        t_to = np.asarray((-0.3, 1.0, 0.8))
        q = transport_quat(t_from, t_to)
        mapped = rot_vect_quat(t_from / vector_module(t_from), q)
        np.testing.assert_allclose(
            mapped, t_to / vector_module(t_to), atol=1e-12
        )

    def test_parallel_is_identity(self):
        q = transport_quat(
            np.asarray((0.0, 0.0, 2.0)), np.asarray((0.0, 0.0, 5.0))
        )
        np.testing.assert_allclose(q, IDENTITY_Q, atol=1e-12)

    def test_antiparallel_is_180_degrees(self):
        t_from = np.asarray((0.0, 0.0, 1.0))
        t_to = np.asarray((0.0, 0.0, -1.0))
        q = transport_quat(t_from, t_to)
        assert q[0] == pytest.approx(0.0, abs=1e-12)
        mapped = rot_vect_quat(t_from, q)
        np.testing.assert_allclose(mapped, t_to, atol=1e-12)

    def test_carries_no_spin(self):
        """t_from = z, t_to in the xz-plane: local x must map into
        the xz-plane too (no roll about the transport axis)."""
        t_from = Z
        t_to = np.asarray((1.0, 0.0, 1.0))
        q = transport_quat(t_from, t_to)
        mapped_x = rot_vect_quat(np.asarray((1.0, 0.0, 0.0)), q)
        assert mapped_x[1] == pytest.approx(0.0, abs=1e-12)


# ---------------------------------------------------------------------------
# spin_frame
# ---------------------------------------------------------------------------


class TestSpinFrame:
    def test_ninety_degrees_rotates_local_x_ninety_about_t(self):
        t = np.asarray((0.2, -0.4, 1.0))
        t = t / vector_module(t)
        q_ref = transport_quat(Z, t)

        q0 = spin_frame(q_ref, t, 0.0)
        q90 = spin_frame(q_ref, t, 90.0)

        x0 = rot_vect_quat(np.asarray((1.0, 0.0, 0.0)), q0)
        x90 = rot_vect_quat(np.asarray((1.0, 0.0, 0.0)), q90)

        ang = math.degrees(math.acos(np.clip(np.dot(x0, x90), -1.0, 1.0)))
        assert ang == pytest.approx(90.0, abs=1e-9)
        assert np.dot(np.cross(x0, x90), t) > 0.0


# ---------------------------------------------------------------------------
# Persistence-length recovery
# ---------------------------------------------------------------------------


class TestPersistenceLengthRecovery:
    """200 walks of 40 steps recover L_p from the tangent
    autocorrelation, within 10 %, at a bent and at a near-straight
    persistence length.
    """

    STEP = 27.8
    N_WALKS = 200
    N_STEPS = 40

    @classmethod
    def _mean_dot(cls, p_len):
        params = WLCParams(step=cls.STEP, p_len=p_len)
        dots = []
        for _ in range(cls.N_WALKS):
            walk = WLCTangent(params, Z, IDENTITY_Q)
            t_prev = walk.tangent
            for _ in range(cls.N_STEPS):
                t_next = walk.advance()
                dots.append(np.dot(t_prev, t_next))
                t_prev = t_next
        return float(np.mean(dots))

    def test_recovers_bent_and_straight_persistence_lengths(self):
        np.random.seed(2)

        mean_bent = self._mean_dot(5000.0)
        recovered_bent = -self.STEP / math.log(mean_bent)
        assert abs(recovered_bent - 5000.0) < 0.10 * 5000.0

        mean_straight = self._mean_dot(1.77e5)
        recovered_straight = -self.STEP / math.log(mean_straight)
        assert abs(recovered_straight - 1.77e5) < 0.10 * 1.77e5
