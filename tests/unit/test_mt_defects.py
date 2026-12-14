"""Unit tests for defects.py: ragged plus ends and lattice holes.

Covers :class:`HoleSpec` validation and :attr:`HoleSpec.is_active`,
:func:`draw_holes` draw order, draw-consumption contract and Poisson
statistics, and :func:`hole_mask` end-mask/hole-punching behaviour.
"""

import numpy as np
import pytest

from polnet.sample.filaments.mt import HoleSpec, draw_holes, hole_mask

# ---------------------------------------------------------------------------
# HoleSpec validation and is_active semantics
# ---------------------------------------------------------------------------


class TestHoleSpecValidation:
    def test_default_is_inactive(self):
        assert not HoleSpec().is_active

    def test_zero_rate_is_inactive(self):
        assert not HoleSpec(rate_per_um=0.0).is_active

    def test_positive_rate_is_active(self):
        assert HoleSpec(rate_per_um=1.0).is_active

    def test_negative_rate_raises(self):
        with pytest.raises(ValueError, match="rate_per_um"):
            HoleSpec(rate_per_um=-1.0)

    def test_n_pf_range_lo_greater_than_hi_raises(self):
        with pytest.raises(ValueError, match="n_pf_range"):
            HoleSpec(n_pf_range=(3, 2))

    def test_n_pf_range_lo_below_one_raises(self):
        with pytest.raises(ValueError, match="n_pf_range"):
            HoleSpec(n_pf_range=(0, 2))

    def test_n_pf_range_wrong_length_raises(self):
        with pytest.raises(ValueError, match="n_pf_range"):
            HoleSpec(n_pf_range=(1, 2, 3))

    def test_n_pf_range_non_int_raises(self):
        with pytest.raises(ValueError, match="n_pf_range"):
            HoleSpec(n_pf_range=(1.0, 2))

    def test_n_dimer_range_lo_greater_than_hi_raises(self):
        with pytest.raises(ValueError, match="n_dimer_range"):
            HoleSpec(n_dimer_range=(5, 4))

    def test_n_dimer_range_lo_below_one_raises(self):
        with pytest.raises(ValueError, match="n_dimer_range"):
            HoleSpec(n_dimer_range=(0, 1))

    def test_n_dimer_range_non_int_raises(self):
        with pytest.raises(ValueError, match="n_dimer_range"):
            HoleSpec(n_dimer_range=(1, 2.5))

    def test_equal_lo_hi_is_valid(self):
        spec = HoleSpec(
            rate_per_um=1.0, n_pf_range=(2, 2), n_dimer_range=(3, 3)
        )
        assert spec.n_pf_range == (2, 2)
        assert spec.n_dimer_range == (3, 3)


# ---------------------------------------------------------------------------
# draw_holes: validation
# ---------------------------------------------------------------------------


class TestDrawHolesValidation:
    def test_rejects_non_hole_spec(self):
        with pytest.raises(TypeError, match="spec"):
            draw_holes(14, 10, 1000.0, "not-a-spec")

    def test_rejects_n_pf_below_one(self):
        with pytest.raises(ValueError, match="n_pf"):
            draw_holes(0, 10, 1000.0, HoleSpec(rate_per_um=1.0))

    def test_rejects_max_n_below_one(self):
        with pytest.raises(ValueError, match="max_n"):
            draw_holes(14, 0, 1000.0, HoleSpec(rate_per_um=1.0))

    def test_rejects_negative_axial_len(self):
        with pytest.raises(ValueError, match="axial_len_A"):
            draw_holes(14, 10, -1.0, HoleSpec(rate_per_um=1.0))


# ---------------------------------------------------------------------------
# draw_holes: inactive spec draws nothing
# ---------------------------------------------------------------------------


class TestInactiveDrawHoles:
    def test_zero_rate_returns_empty_list(self):
        assert draw_holes(14, 10, 1000.0, HoleSpec()) == []

    def test_zero_rate_consumes_no_draws_generator(self):
        rng = np.random.default_rng(7)
        draw_holes(14, 10, 1000.0, HoleSpec(), rng=rng)
        expected_rng = np.random.default_rng(7)
        # The Generator must be untouched: the very next draw from
        # each must match.
        np.testing.assert_array_equal(
            rng.random(size=5), expected_rng.random(size=5)
        )

    def test_zero_rate_consumes_no_draws_global_rng(self):
        np.random.seed(123)
        before = np.random.get_state()
        draw_holes(14, 10, 1000.0, HoleSpec())
        after = np.random.get_state()
        np.testing.assert_array_equal(before[1], after[1])
        assert before[2] == after[2]


# ---------------------------------------------------------------------------
# draw_holes: Poisson statistics
# ---------------------------------------------------------------------------


class TestDrawHolesPoissonMean:
    def test_recovers_rate_within_5_percent(self):
        rate_per_um = 20.0
        axial_len_A = 10_000.0  # 1 micron -> mean count == rate.
        n_draws = 10_000
        spec = HoleSpec(rate_per_um=rate_per_um)
        rng = np.random.default_rng(20260924)

        total = 0
        for _ in range(n_draws):
            holes = draw_holes(14, 10, axial_len_A, spec, rng=rng)
            total += len(holes)

        mean = total / n_draws
        assert mean == pytest.approx(rate_per_um, rel=0.05)


# ---------------------------------------------------------------------------
# draw_holes: rng=None uses the global numpy RNG
# ---------------------------------------------------------------------------


class TestDrawHolesGlobalRng:
    def test_rng_none_is_reproducible_under_seed(self):
        spec = HoleSpec(rate_per_um=5.0)
        np.random.seed(99)
        holes_a = draw_holes(14, 20, 5000.0, spec)
        np.random.seed(99)
        holes_b = draw_holes(14, 20, 5000.0, spec)
        assert holes_a == holes_b


# ---------------------------------------------------------------------------
# draw_holes: deterministic stub for the wrap and clip cases
# ---------------------------------------------------------------------------


class _StubRng:
    """Deterministic stand-in exposing only ``poisson`` and ``random``.

    ``draws`` is consumed one entry per hole, in call order.
    """

    def __init__(self, count, draws):
        self._count = count
        self._draws = [np.asarray(u) for u in draws]
        self._i = 0

    def poisson(self, lam):
        return self._count

    def random(self, size):
        u = self._draws[self._i]
        self._i += 1
        return u


class TestDrawHolesWrap:
    def test_rectangle_anchored_at_last_pf_wraps_to_pf0(self):
        n_pf = 5
        spec = HoleSpec(
            rate_per_um=1.0, n_pf_range=(1, 3), n_dimer_range=(1, 1)
        )
        # u[0] = 0.9 -> pf0 = floor(0.9 * 5) = 4 == n_pf - 1.
        # u[2] = 0.5 -> width = 1 + floor(0.5 * 3) = 1 + 1 = 2.
        rng = _StubRng(count=1, draws=[[0.9, 0.0, 0.5, 0.0]])
        holes = draw_holes(n_pf, 6, 6.0, spec, rng=rng)
        assert holes == [(4, 0, 2, 1)]


# ---------------------------------------------------------------------------
# hole_mask: validation
# ---------------------------------------------------------------------------


class TestHoleMaskValidation:
    def test_rejects_n_pf_below_one(self):
        with pytest.raises(ValueError, match="n_pf"):
            hole_mask(0, np.array([]), 1.0, HoleSpec())

    def test_rejects_wrong_length(self):
        with pytest.raises(ValueError, match="n_dimers_per_pf"):
            hole_mask(3, np.array([1, 2]), 1.0, HoleSpec())

    def test_rejects_non_int_entries(self):
        with pytest.raises(ValueError, match="n_dimers_per_pf"):
            hole_mask(2, np.array([1.5, 2.0]), 1.0, HoleSpec())

    def test_rejects_entries_below_one(self):
        with pytest.raises(ValueError, match="n_dimers_per_pf"):
            hole_mask(2, np.array([0, 2]), 1.0, HoleSpec())

    def test_rejects_non_positive_dimer_step(self):
        with pytest.raises(ValueError, match="dimer_step_A"):
            hole_mask(2, np.array([2, 2]), 0.0, HoleSpec())


# ---------------------------------------------------------------------------
# hole_mask: zero rate is the pure end mask
# ---------------------------------------------------------------------------


class TestHoleMaskEndMaskOnly:
    def test_matches_j_less_than_n_i(self):
        n_pf = 4
        n_dimers_per_pf = np.array([3, 5, 1, 4])
        max_n = 5
        mask = hole_mask(n_pf, n_dimers_per_pf, 1.0, HoleSpec())
        expected = (
            np.arange(max_n)[np.newaxis, :] < n_dimers_per_pf[:, np.newaxis]
        )
        np.testing.assert_array_equal(mask, expected)

    def test_shape_and_dtype(self):
        n_dimers_per_pf = np.array([3, 5, 1, 4])
        mask = hole_mask(4, n_dimers_per_pf, 1.0, HoleSpec())
        assert mask.shape == (4, 5)
        assert mask.dtype == np.bool_


# ---------------------------------------------------------------------------
# hole_mask: survivor count equals the end-mask count minus the union
# ---------------------------------------------------------------------------


class TestHoleMaskSurvivorCount:
    def test_survivor_count_matches_hand_built_union(self):
        seed = 2026
        n_pf = 10
        n_dimers_per_pf = np.array([8, 9, 9, 7, 9, 9, 6, 9, 9, 9])
        dimer_step_A = 8.2
        max_n = int(n_dimers_per_pf.max())
        spec = HoleSpec(
            rate_per_um=50.0, n_pf_range=(1, 3), n_dimer_range=(1, 3)
        )

        mask = hole_mask(
            n_pf,
            n_dimers_per_pf,
            dimer_step_A,
            spec,
            rng=np.random.default_rng(seed),
        )

        axial_len_A = max_n * dimer_step_A
        holes = draw_holes(
            n_pf, max_n, axial_len_A, spec, rng=np.random.default_rng(seed)
        )

        covered = set()
        for pf0, dim0, width, height in holes:
            dim_from = max(dim0, 0)
            dim_to = min(dim0 + height, max_n)
            for k in range(width):
                pf = (pf0 + k) % n_pf
                for d in range(dim_from, dim_to):
                    covered.add((pf, d))
        valid_covered = {
            (pf, d) for pf, d in covered if d < n_dimers_per_pf[pf]
        }
        expected = int(n_dimers_per_pf.sum()) - len(valid_covered)

        assert int(mask.sum()) == expected


# ---------------------------------------------------------------------------
# hole_mask: wrap, clipping and no resurrection past a PF's own length
# ---------------------------------------------------------------------------


class TestHoleMaskWrapAndClip:
    def test_rectangle_wraps_from_last_pf_to_pf0(self):
        n_pf = 5
        n_dimers_per_pf = np.full(n_pf, 6)
        spec = HoleSpec(
            rate_per_um=1.0, n_pf_range=(1, 3), n_dimer_range=(1, 1)
        )
        rng = _StubRng(count=1, draws=[[0.9, 0.0, 0.5, 0.0]])

        mask = hole_mask(n_pf, n_dimers_per_pf, 1.0, spec, rng=rng)

        assert not mask[4, 0]
        assert not mask[0, 0]
        touched = np.zeros_like(mask)
        touched[4, 0] = True
        touched[0, 0] = True
        np.testing.assert_array_equal(mask | touched, np.ones_like(mask))

    def test_hole_clipped_at_plus_end_does_not_resurrect(self):
        n_pf = 2
        n_dimers_per_pf = np.array([3, 5])
        max_n = 5
        # width fixed at 1, height fixed at 10 (well past max_n): the
        # hole must be clipped, never re-enabling a site past PF0's
        # own length of 3.
        spec = HoleSpec(
            rate_per_um=1.0, n_pf_range=(1, 1), n_dimer_range=(10, 10)
        )
        # u[0] = 0.0 -> pf0 = 0; u[1] = 0.4 -> dim0 = floor(0.4*5) = 2.
        rng = _StubRng(count=1, draws=[[0.0, 0.4, 0.0, 0.0]])

        mask = hole_mask(n_pf, n_dimers_per_pf, 1.0, spec, rng=rng)

        assert mask.shape == (n_pf, max_n)
        assert mask[0, 0] and mask[0, 1]
        assert not mask[0, 2:].any()
        assert mask[1].all()


# ---------------------------------------------------------------------------
# hole_mask: rng=None is reproducible under np.random.seed
# ---------------------------------------------------------------------------


class TestHoleMaskGlobalRng:
    def test_rng_none_is_reproducible_under_seed(self):
        n_dimers_per_pf = np.array([8, 9, 9, 7])
        spec = HoleSpec(
            rate_per_um=30.0, n_pf_range=(1, 2), n_dimer_range=(1, 2)
        )

        np.random.seed(2026)
        mask_a = hole_mask(4, n_dimers_per_pf, 8.2, spec)
        np.random.seed(2026)
        mask_b = hole_mask(4, n_dimers_per_pf, 8.2, spec)

        np.testing.assert_array_equal(mask_a, mask_b)
