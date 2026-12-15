"""Unit tests for disorder.py: per-dimer lattice jitter.

Covers :class:`Jitter` validation, :func:`draw_jitter` statistics and
draw-consumption contract, and :func:`apply_jitter` composition.
"""

import numpy as np
import pytest

from polnet.sample.filaments.mt import Jitter, apply_jitter, draw_jitter

# ---------------------------------------------------------------------------
# Jitter validation and is_active semantics
# ---------------------------------------------------------------------------


class TestJitterValidation:
    def test_default_is_inactive(self):
        assert not Jitter().is_active

    def test_both_zero_is_inactive(self):
        assert not Jitter(sigma_trans_A=0.0, sigma_rot_deg=0.0).is_active

    def test_trans_only_is_active(self):
        assert Jitter(sigma_trans_A=1.0, sigma_rot_deg=0.0).is_active

    def test_rot_only_is_active(self):
        assert Jitter(sigma_trans_A=0.0, sigma_rot_deg=1.0).is_active

    def test_negative_trans_raises(self):
        with pytest.raises(ValueError, match="sigma_trans_A"):
            Jitter(sigma_trans_A=-1.0)

    def test_negative_rot_raises(self):
        with pytest.raises(ValueError, match="sigma_rot_deg"):
            Jitter(sigma_rot_deg=-1.0)


# ---------------------------------------------------------------------------
# draw_jitter: validation
# ---------------------------------------------------------------------------


class TestDrawJitterValidation:
    def test_rejects_non_jitter(self):
        with pytest.raises(TypeError, match="jitter"):
            draw_jitter("not-a-jitter", 5)

    def test_rejects_negative_n(self):
        with pytest.raises(ValueError, match="n"):
            draw_jitter(Jitter(), -1)

    def test_n_zero_returns_empty_arrays(self):
        dt, dR = draw_jitter(Jitter(sigma_trans_A=1.0, sigma_rot_deg=1.0), 0)
        assert dt.shape == (0, 3)
        assert dR.shape == (0, 3, 3)

    def test_n_zero_inactive_returns_empty_arrays(self):
        dt, dR = draw_jitter(Jitter(), 0)
        assert dt.shape == (0, 3)
        assert dR.shape == (0, 3, 3)


# ---------------------------------------------------------------------------
# draw_jitter: inactive jitter is the identity and draws nothing
# ---------------------------------------------------------------------------


class TestInactiveJitter:
    def test_zero_jitter_gives_zero_translation_and_identity_rotation(self):
        dt, dR = draw_jitter(Jitter(), 10)
        np.testing.assert_array_equal(dt, np.zeros((10, 3)))
        expected = np.tile(np.eye(3), (10, 1, 1))
        np.testing.assert_array_equal(dR, expected)

    def test_zero_jitter_consumes_no_draws_global_rng(self):
        np.random.seed(123)
        before = np.random.get_state()
        draw_jitter(Jitter(), 100)
        after = np.random.get_state()
        # Compare the actual state arrays (index 1 of the tuple).
        np.testing.assert_array_equal(before[1], after[1])
        assert before[2] == after[2]

    def test_zero_jitter_consumes_no_draws_generator(self):
        rng = np.random.default_rng(7)
        draw_jitter(Jitter(), 100, rng=rng)
        expected_rng = np.random.default_rng(7)
        # The Generator must be untouched: the very next draw from
        # each must match.
        np.testing.assert_array_equal(
            rng.normal(size=5), expected_rng.normal(size=5)
        )


# ---------------------------------------------------------------------------
# draw_jitter: active jitter statistics and rotation properties
# ---------------------------------------------------------------------------


class TestActiveJitterStatistics:
    N = 10_000
    SIGMA_TRANS = 2.0
    SIGMA_ROT_DEG = 3.0

    @pytest.fixture
    def draws(self):
        rng = np.random.default_rng(20260924)
        jitter = Jitter(
            sigma_trans_A=self.SIGMA_TRANS, sigma_rot_deg=self.SIGMA_ROT_DEG
        )
        return draw_jitter(jitter, self.N, rng=rng)

    def test_shapes(self, draws):
        dt, dR = draws
        assert dt.shape == (self.N, 3)
        assert dR.shape == (self.N, 3, 3)
        assert dt.dtype == np.float64
        assert dR.dtype == np.float64

    def test_rotations_are_proper(self, draws):
        _, dR = draws
        eye = np.tile(np.eye(3), (self.N, 1, 1))
        RtR = np.einsum("nij,nik->njk", dR, dR)
        np.testing.assert_allclose(RtR, eye, atol=1e-10)
        dets = np.linalg.det(dR)
        np.testing.assert_allclose(dets, 1.0, atol=1e-10)

    def test_translation_std_matches_sigma_within_5_percent(self, draws):
        dt, _ = draws
        per_axis_std = dt.std(axis=0)
        np.testing.assert_allclose(per_axis_std, self.SIGMA_TRANS, rtol=0.05)

    def test_rotation_angle_rms_matches_sigma_within_5_percent(self, draws):
        _, dR = draws
        trace = np.einsum("nii->n", dR)
        cos_angle = np.clip((trace - 1.0) / 2.0, -1.0, 1.0)
        angle = np.arccos(cos_angle)
        rms_angle = np.sqrt(np.mean(angle**2))
        sigma_rot_rad = np.deg2rad(self.SIGMA_ROT_DEG)
        assert rms_angle == pytest.approx(sigma_rot_rad, rel=0.05)


# ---------------------------------------------------------------------------
# draw_jitter: rng=None uses the global numpy RNG
# ---------------------------------------------------------------------------


class TestGlobalRng:
    def test_rng_none_uses_global_numpy_state(self):
        jitter = Jitter(sigma_trans_A=1.0, sigma_rot_deg=1.0)
        np.random.seed(99)
        dt_a, dR_a = draw_jitter(jitter, 20)
        np.random.seed(99)
        dt_b, dR_b = draw_jitter(jitter, 20)
        np.testing.assert_array_equal(dt_a, dt_b)
        np.testing.assert_array_equal(dR_a, dR_b)


# ---------------------------------------------------------------------------
# apply_jitter
# ---------------------------------------------------------------------------


class TestApplyJitter:
    def test_composes_rotation_and_translation(self):
        n = 4
        rng = np.random.default_rng(1)
        positions = rng.normal(size=(n, 3))
        rotations = np.tile(np.eye(3), (n, 1, 1))
        jitter = Jitter(sigma_trans_A=1.0, sigma_rot_deg=5.0)
        dt, dR = draw_jitter(jitter, n, rng=rng)

        new_positions, new_rotations = apply_jitter(
            positions, rotations, dt, dR
        )

        np.testing.assert_allclose(new_positions, positions + dt)
        expected_rotations = np.einsum("nij,njk->nik", dR, rotations)
        np.testing.assert_allclose(new_rotations, expected_rotations)

    def test_does_not_mutate_inputs(self):
        n = 3
        positions = np.zeros((n, 3))
        rotations = np.tile(np.eye(3), (n, 1, 1))
        dt = np.ones((n, 3))
        dR = np.tile(np.eye(3), (n, 1, 1))
        positions_copy = positions.copy()
        rotations_copy = rotations.copy()
        dt_copy = dt.copy()
        dR_copy = dR.copy()

        apply_jitter(positions, rotations, dt, dR)

        np.testing.assert_array_equal(positions, positions_copy)
        np.testing.assert_array_equal(rotations, rotations_copy)
        np.testing.assert_array_equal(dt, dt_copy)
        np.testing.assert_array_equal(dR, dR_copy)

    def test_rejects_bad_positions_shape(self):
        n = 3
        with pytest.raises(ValueError, match="positions"):
            apply_jitter(
                np.zeros((n, 2)),
                np.tile(np.eye(3), (n, 1, 1)),
                np.zeros((n, 3)),
                np.tile(np.eye(3), (n, 1, 1)),
            )

    def test_rejects_mismatched_rotations_shape(self):
        n = 3
        with pytest.raises(ValueError, match="rotations"):
            apply_jitter(
                np.zeros((n, 3)),
                np.tile(np.eye(3), (n - 1, 1, 1)),
                np.zeros((n, 3)),
                np.tile(np.eye(3), (n, 1, 1)),
            )

    def test_rejects_mismatched_dt_shape(self):
        n = 3
        with pytest.raises(ValueError, match="dt"):
            apply_jitter(
                np.zeros((n, 3)),
                np.tile(np.eye(3), (n, 1, 1)),
                np.zeros((n - 1, 3)),
                np.tile(np.eye(3), (n, 1, 1)),
            )

    def test_rejects_mismatched_dR_shape(self):
        n = 3
        with pytest.raises(ValueError, match="dR"):
            apply_jitter(
                np.zeros((n, 3)),
                np.tile(np.eye(3), (n, 1, 1)),
                np.zeros((n, 3)),
                np.tile(np.eye(3), (n - 1, 1, 1)),
            )
