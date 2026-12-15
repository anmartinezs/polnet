"""Unit tests for decorations/occupancy.py: gradient and run-length chain.

Covers :func:`site_weights` (gradient shape, uniform short-circuit)
and :func:`occupancy_along_pf` (validation, edge cases, the exact
transition-chain math, the draw-consumption contract, and
the statistics: coverage and mean run length
recovered within tolerance at ``n = 10_000``).
"""

import numpy as np
import pytest

from polnet.sample.filaments.mt import occupancy_along_pf, site_weights

# ---------------------------------------------------------------------------
# site_weights
# ---------------------------------------------------------------------------


class TestSiteWeights:
    def test_uniform_for_inf_gradient(self):
        dim_idx = np.array([0, 1, 2, 5])
        w = site_weights(dim_idx, 10.0, 50.0, float("inf"))
        np.testing.assert_array_equal(w, np.ones(4))

    def test_empty_input_gives_empty_array(self):
        w = site_weights(np.array([]), 10.0, 50.0, 15.0)
        assert w.shape == (0,)
        w_inf = site_weights(np.array([]), 10.0, 50.0, float("inf"))
        assert w_inf.shape == (0,)

    def test_one_at_s_max(self):
        dim_idx = np.array([0, 1, 2, 3])
        dimer_step = 10.0
        s_max = 3 * dimer_step
        w = site_weights(dim_idx, dimer_step, s_max, 15.0)
        assert w[-1] == pytest.approx(1.0)

    def test_decreasing_away_from_s_max(self):
        dim_idx = np.arange(6)
        dimer_step = 10.0
        s_max = 5 * dimer_step
        w = site_weights(dim_idx, dimer_step, s_max, 20.0)
        # Weight strictly increases as dim_idx approaches s_max.
        assert np.all(np.diff(w) > 0.0)
        assert w[-1] == pytest.approx(1.0)


# ---------------------------------------------------------------------------
# occupancy_along_pf: validation
# ---------------------------------------------------------------------------


class TestOccupancyAlongPfValidation:
    def test_coverage_below_zero_raises(self):
        with pytest.raises(ValueError, match="coverage"):
            occupancy_along_pf(5, -0.1, 3, np.ones(5))

    def test_coverage_above_one_raises(self):
        with pytest.raises(ValueError, match="coverage"):
            occupancy_along_pf(5, 1.1, 3, np.ones(5))

    def test_run_below_one_raises(self):
        with pytest.raises(ValueError, match="run"):
            occupancy_along_pf(5, 0.5, 0.5, np.ones(5))

    def test_weights_wrong_length_raises(self):
        with pytest.raises(ValueError, match="weights"):
            occupancy_along_pf(5, 0.5, 3, np.ones(4))

    def test_weights_negative_entry_raises(self):
        w = np.ones(5)
        w[2] = -0.1
        with pytest.raises(ValueError, match="weights"):
            occupancy_along_pf(5, 0.5, 3, w)

    def test_weights_entry_above_one_raises(self):
        w = np.ones(5)
        w[2] = 1.1
        with pytest.raises(ValueError, match="weights"):
            occupancy_along_pf(5, 0.5, 3, w)


# ---------------------------------------------------------------------------
# occupancy_along_pf: edge cases
# ---------------------------------------------------------------------------


class _RaisingRng:
    """Stub whose ``random`` fails the test if it is ever called."""

    def random(self, size):
        raise AssertionError("rng.random must not be called.")


class TestOccupancyAlongPfEdgeCases:
    def test_zero_coverage_is_all_false(self):
        rng = np.random.default_rng(0)
        occ = occupancy_along_pf(200, 0.0, 5, np.ones(200), rng=rng)
        assert not occ.any()

    def test_full_coverage_is_all_true(self):
        rng = np.random.default_rng(0)
        occ = occupancy_along_pf(200, 1.0, 5, np.ones(200), rng=rng)
        assert occ.all()

    def test_n_sites_zero_returns_empty_without_drawing(self):
        occ = occupancy_along_pf(0, 0.5, 5, np.zeros(0), rng=_RaisingRng())
        assert occ.shape == (0,)
        assert occ.dtype == np.bool_

    def test_same_seed_gives_identical_output(self):
        weights = np.ones(500)
        occ_a = occupancy_along_pf(
            500, 0.4, 6, weights, rng=np.random.default_rng(2026)
        )
        occ_b = occupancy_along_pf(
            500, 0.4, 6, weights, rng=np.random.default_rng(2026)
        )
        np.testing.assert_array_equal(occ_a, occ_b)

    def test_rng_none_is_reproducible_under_global_seed(self):
        weights = np.ones(300)
        np.random.seed(7)
        occ_a = occupancy_along_pf(300, 0.4, 6, weights)
        np.random.seed(7)
        occ_b = occupancy_along_pf(300, 0.4, 6, weights)
        np.testing.assert_array_equal(occ_a, occ_b)


# ---------------------------------------------------------------------------
# occupancy_along_pf: exactly one rng.random(n_sites) call
# ---------------------------------------------------------------------------


class _CountingRng:
    """Wraps a real Generator, counting ``random`` calls."""

    def __init__(self, rng):
        self._rng = rng
        self.calls = 0
        self.last_size = None

    def random(self, size):
        self.calls += 1
        self.last_size = size
        return self._rng.random(size)


class TestOccupancyAlongPfDrawContract:
    def test_exactly_one_random_call_of_size_n_sites(self):
        rng = _CountingRng(np.random.default_rng(0))
        occupancy_along_pf(37, 0.5, 4, np.ones(37), rng=rng)
        assert rng.calls == 1
        assert rng.last_size == 37


# ---------------------------------------------------------------------------
# occupancy_along_pf: exact transition math, small deterministic cases
# ---------------------------------------------------------------------------


class _FixedRng:
    """Stub returning a fixed array from a single ``random`` call."""

    def __init__(self, values):
        self._values = np.asarray(values, dtype=float)

    def random(self, size):
        assert size == self._values.shape[0]
        return self._values


class TestOccupancyAlongPfTransitionMath:
    def test_symmetric_a_equals_b_case(self):
        # coverage=0.5, run=2, weights=1 -> p=0.5, odds=1, L=max(2,1)=2,
        # a=0.5, b=a*odds=0.5.
        rng = _FixedRng([0.3, 0.7, 0.1])
        occ = occupancy_along_pf(3, 0.5, 2, np.ones(3), rng=rng)
        # site0: 0.3 < 0.5 -> True.
        # site1: prev True, stays iff u>=a=0.5 -> 0.7>=0.5 -> True.
        # site2: prev True, stays iff u>=a=0.5 -> 0.1>=0.5 False -> False.
        np.testing.assert_array_equal(occ, [True, True, False])

    def test_clamped_run_case(self):
        # coverage=0.8, run=2, weights=1 -> p=0.8, odds=4, L=max(2,4)=4,
        # a=0.25, b=a*odds=1.0.
        rng = _FixedRng([0.9, 0.5, 0.99])
        occ = occupancy_along_pf(3, 0.8, 2, np.ones(3), rng=rng)
        # site0: 0.9 < 0.8 False -> False.
        # site1: prev False, occupied iff u<b=1.0 -> 0.5<1.0 -> True.
        # site2: prev True, stays iff u>=a=0.25 -> 0.99>=0.25 -> True.
        np.testing.assert_array_equal(occ, [False, True, True])

    def test_p_zero_and_p_one_branches(self):
        # weights = [0, 0.5, 1], coverage=1 -> p = [0, 0.5, 1].
        # p0=0: odds=0, L=max(3,0)=3, a=1/3, b=a*odds=0.
        # p1=0.5: odds=1, L=max(3,1)=3, a=1/3, b=a*odds=1/3.
        # p2=1 (full): a=0, b=1 (explicit).
        rng = _FixedRng([0.9, 0.2, 0.5])
        occ = occupancy_along_pf(3, 1.0, 3, np.array([0.0, 0.5, 1.0]), rng=rng)
        # site0: 0.9 < p0=0 False -> False.
        # site1: prev False, occupied iff u<b1=1/3 -> 0.2<0.333 -> True.
        # site2: prev True, stays iff u>=a2=0 -> 0.5>=0 -> True.
        np.testing.assert_array_equal(occ, [False, True, True])


# ---------------------------------------------------------------------------
# occupancy_along_pf: statistics
# ---------------------------------------------------------------------------


def _run_lengths_excluding_end_cut(occupied):
    """Lengths of True-runs in ``occupied``, dropping one cut by the end.

    Args:
        occupied: 1-D boolean array.

    Returns:
        numpy.ndarray: Run lengths, excluding the final run if it
            touches the last index (an incomplete run, truncated by
            the array boundary rather than a genuine transition to
            empty).
    """
    occupied = np.asarray(occupied)
    ints = occupied.astype(int)
    diffs = np.diff(ints)
    starts = list(np.flatnonzero(diffs == 1) + 1)
    ends = list(np.flatnonzero(diffs == -1) + 1)
    if occupied[0]:
        starts = [0] + starts
    cut_by_end = bool(occupied[-1])
    if cut_by_end:
        ends = ends + [occupied.shape[0]]
    lengths = np.array(ends) - np.array(starts)
    if cut_by_end and lengths.size:
        lengths = lengths[:-1]
    return lengths


class TestOccupancyAlongPfGateStatistics:
    def test_coverage_half_run_five_recovered_within_tolerance(self):
        n = 10_000
        coverage, run = 0.5, 5.0
        rng = np.random.default_rng(0)
        occ = occupancy_along_pf(n, coverage, run, np.ones(n), rng=rng)

        fraction = occ.mean()
        assert fraction == pytest.approx(coverage, abs=0.025)

        lengths = _run_lengths_excluding_end_cut(occ)
        assert lengths.mean() == pytest.approx(run, rel=0.10)

    def test_clamped_coverage_08_run_2_recovered_within_tolerance(self):
        n = 10_000
        coverage, run = 0.8, 2.0
        expected_run = coverage / (1.0 - coverage)  # 4.0, the clamp floor.
        rng = np.random.default_rng(1)
        occ = occupancy_along_pf(n, coverage, run, np.ones(n), rng=rng)

        fraction = occ.mean()
        assert fraction == pytest.approx(coverage, abs=0.04)

        lengths = _run_lengths_excluding_end_cut(occ)
        assert lengths.mean() == pytest.approx(expected_run, rel=0.10)
