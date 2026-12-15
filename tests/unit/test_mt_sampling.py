"""Unit tests for MTSamplingSpec validation and sample_mt_build."""

import math
import random

import numpy as np
import pytest

from polnet.sample.filaments.mt import (
    Jitter,
    MTLatticeParams,
    MTSamplingSpec,
    sample_mt_build,
    start_for,
    supertwist_for,
)
from polnet.sample.filaments.mt.sampling import (
    MAX_N_PF,
    MIN_N_PF,
    _as_float_range,
    _as_int_range,
)

# ---------------------------------------------------------------------------
# Range coercion helpers
# ---------------------------------------------------------------------------


class TestAsIntRange:
    def test_scalar_becomes_degenerate_range(self):
        assert _as_int_range(7, "X") == (7, 7)

    def test_tuple_passes_through(self):
        assert _as_int_range((3, 5), "X") == (3, 5)

    def test_list_passes_through(self):
        assert _as_int_range([2, 4], "X") == (2, 4)

    def test_inverted_range_raises(self):
        with pytest.raises(ValueError, match="lo <= hi"):
            _as_int_range((5, 3), "X")

    def test_three_element_tuple_raises(self):
        with pytest.raises(ValueError, match="scalar or a"):
            _as_int_range((1, 2, 3), "X")


class TestAsFloatRange:
    def test_scalar_becomes_degenerate_range(self):
        assert _as_float_range(0.3, "X") == (0.3, 0.3)

    def test_tuple_passes_through(self):
        assert _as_float_range((0.1, 0.5), "X") == (0.1, 0.5)

    def test_lo_bound_enforced(self):
        with pytest.raises(ValueError, match=">="):
            _as_float_range(-0.1, "X", lo_bound=0.0)

    def test_hi_bound_enforced(self):
        with pytest.raises(ValueError, match="<="):
            _as_float_range(1.5, "X", hi_bound=1.0)


# ---------------------------------------------------------------------------
# start_for / supertwist_for
# ---------------------------------------------------------------------------


class TestStartFor:
    def test_three_start_up_to_and_including_15(self):
        for n in (11, 12, 13, 14, 15):
            assert start_for(n) == 3

    def test_four_start_above_15(self):
        assert start_for(16) == 4

    def test_start_minimises_the_lattice_mismatch(self):
        """|3 N - 13 S| / 13 below half a subunit (Chrétien and Wade 1991)."""
        for n in range(MIN_N_PF, MAX_N_PF + 1):
            assert abs(3 * n - 13 * start_for(n)) / 13.0 < 0.5


class TestSupertwistFor:
    MON_LEN = 40.9
    MON_WIDTH = 50.0

    def test_13_3_is_closed(self):
        st_hand, pitch = supertwist_for(13, 3, self.MON_LEN, self.MON_WIDTH)
        assert st_hand == 0
        assert pitch == float("inf")

    def test_handedness(self):
        # (n_pf, start) -> expected st_hand.
        cases = {
            (14, 3): -1,
            (11, 3): +1,
            (12, 3): +1,
            (15, 3): -1,
            (15, 4): +1,
            (16, 4): +1,
        }
        for (n_pf, start), expected in cases.items():
            st_hand, _ = supertwist_for(
                n_pf, start, self.MON_LEN, self.MON_WIDTH
            )
            assert st_hand == expected

    def test_skew_angles_match_closure_rule(self):
        """theta = atan(2 * pi * r / pitch), within 0.02 deg of the table.

        Recomputed from the formula in ``supertwist_for``. The 15_3
        lattice, the one ``start_for`` returns, has 1.44 deg: the
        formula at this width.
        """
        expected_deg = {
            (14, 3): 0.77,
            (12, 3): 0.89,
            (15, 3): 1.44,
            (15, 4): 1.68,
            (16, 4): 0.89,
            (11, 3): 1.97,
        }
        for (n_pf, start), expected in expected_deg.items():
            st_hand, pitch = supertwist_for(
                n_pf, start, self.MON_LEN, self.MON_WIDTH
            )
            r = self.MON_WIDTH / (2.0 * math.sin(math.pi / n_pf))
            theta = math.degrees(math.atan(2.0 * math.pi * r / pitch))
            assert theta == pytest.approx(expected, abs=0.02)

    def test_pitch_positive_and_finite_when_handed(self):
        for n_pf in range(MIN_N_PF, MAX_N_PF + 1):
            start = start_for(n_pf)
            st_hand, pitch = supertwist_for(
                n_pf, start, self.MON_LEN, self.MON_WIDTH
            )
            if st_hand != 0:
                assert pitch > 0.0
                assert math.isfinite(pitch)


# ---------------------------------------------------------------------------
# MTSamplingSpec validation
# ---------------------------------------------------------------------------


class TestMTSamplingSpecValidation:
    def test_n_pf_below_min_raises(self):
        with pytest.raises(ValueError, match="n_pf"):
            MTSamplingSpec(n_pf=(MIN_N_PF - 1, 14))

    def test_n_pf_above_max_raises(self):
        with pytest.raises(ValueError, match="n_pf"):
            MTSamplingSpec(n_pf=(14, MAX_N_PF + 1))

    def test_n_pf_inverted_raises(self):
        with pytest.raises(ValueError, match="n_pf"):
            MTSamplingSpec(n_pf=(14, 13))

    def test_n_dimers_below_one_raises(self):
        with pytest.raises(ValueError, match="n_dimers"):
            MTSamplingSpec(n_dimers=(0, 10))

    def test_negative_mon_len_raises(self):
        with pytest.raises(ValueError, match="mon_len"):
            MTSamplingSpec(mon_len=-1.0)

    def test_curl_prob_out_of_range_raises(self):
        with pytest.raises(ValueError, match="curl_prob"):
            MTSamplingSpec(curl_prob=1.2)

    def test_curl_fraction_out_of_range_raises(self):
        with pytest.raises(ValueError, match="curl_fraction"):
            MTSamplingSpec(curl_fraction=(0.0, 1.2))

    def test_curl_ramp_frac_out_of_range_raises(self):
        with pytest.raises(ValueError, match="curl_ramp_frac"):
            MTSamplingSpec(curl_ramp_frac=(0.0, 1.2))

    def test_curl_kappa_negative_raises(self):
        with pytest.raises(ValueError, match="curl_kappa"):
            MTSamplingSpec(curl_kappa=(-1.0, 1.0))

    def test_bend_prob_out_of_range_raises(self):
        with pytest.raises(ValueError, match="bend_prob"):
            MTSamplingSpec(bend_prob=1.5)

    def test_bend_kappa_negative_raises(self):
        with pytest.raises(ValueError, match="bend_kappa"):
            MTSamplingSpec(bend_kappa=(-1.0, 1.0))

    def test_bend_onset_frac_out_of_range_raises(self):
        with pytest.raises(ValueError, match="bend_onset_frac"):
            MTSamplingSpec(bend_onset_frac=(0.0, 1.2))

    def test_bend_ramp_frac_out_of_range_raises(self):
        with pytest.raises(ValueError, match="bend_ramp_frac"):
            MTSamplingSpec(bend_ramp_frac=(0.0, 1.2))

    def test_jitter_trans_negative_raises(self):
        with pytest.raises(ValueError, match="jitter_trans"):
            MTSamplingSpec(jitter_trans=(-0.5, 1.0))

    def test_jitter_trans_inverted_raises(self):
        with pytest.raises(ValueError, match="jitter_trans"):
            MTSamplingSpec(jitter_trans=(2.0, 0.5))

    def test_jitter_rot_negative_raises(self):
        with pytest.raises(ValueError, match="jitter_rot"):
            MTSamplingSpec(jitter_rot=(-0.5, 1.0))

    def test_jitter_rot_inverted_raises(self):
        with pytest.raises(ValueError, match="jitter_rot"):
            MTSamplingSpec(jitter_rot=(2.0, 0.5))

    def test_end_spread_negative_raises(self):
        with pytest.raises(ValueError, match="end_spread"):
            MTSamplingSpec(end_spread=(-1, 2))

    def test_end_spread_inverted_raises(self):
        with pytest.raises(ValueError, match="end_spread"):
            MTSamplingSpec(end_spread=(4, 2))

    def test_hole_rate_negative_raises(self):
        with pytest.raises(ValueError, match="hole_rate"):
            MTSamplingSpec(hole_rate=-1.0)

    def test_hole_size_n_pf_range_below_one_raises(self):
        with pytest.raises(ValueError, match="hole_size"):
            MTSamplingSpec(hole_size=((0, 2), (1, 3)))

    def test_hole_size_n_dimer_range_below_one_raises(self):
        with pytest.raises(ValueError, match="hole_size"):
            MTSamplingSpec(hole_size=((1, 2), (0, 3)))

    def test_hole_size_n_pf_range_inverted_raises(self):
        with pytest.raises(ValueError, match="hole_size"):
            MTSamplingSpec(hole_size=((3, 1), (1, 3)))


# ---------------------------------------------------------------------------
# sample_mt_build
# ---------------------------------------------------------------------------


class TestSampleMtBuild:
    @pytest.fixture(autouse=True)
    def _seed(self):
        random.seed(1234)

    def test_returns_lattice_n_dimers_curl_bend_jitter(self):
        spec = MTSamplingSpec()
        lat, n_dim, curl, bend, jitter, mask = sample_mt_build(spec)
        assert isinstance(lat, MTLatticeParams)
        assert isinstance(n_dim, np.ndarray)
        assert n_dim.shape == (lat.n_pf,)
        assert np.issubdtype(n_dim.dtype, np.integer)
        assert curl is None  # curl_prob=0
        assert bend is None  # bend_prob=0
        assert isinstance(jitter, Jitter)
        assert not jitter.is_active  # jitter_trans/jitter_rot default (0, 0)
        assert mask.shape == (lat.n_pf, int(n_dim.max()))

    def test_samples_within_ranges(self):
        spec = MTSamplingSpec(
            n_pf=(11, 16),
            n_dimers=(5, 12),
        )
        for _ in range(200):
            lat, n_dim, _, _, _, _ = sample_mt_build(spec)
            assert 11 <= lat.n_pf <= 16
            assert np.all((5 <= n_dim) & (n_dim <= 12))

    def test_start_and_supertwist_match_derivation(self):
        """The lattice never draws a start or supertwist of its own.

        Both are pinned to ``start_for`` / ``supertwist_for`` of the
        drawn ``n_pf``, over 200 draws with a seeded ``random``.
        """
        spec = MTSamplingSpec(n_pf=(11, 16))
        for _ in range(200):
            lat, _, _, _, _, _ = sample_mt_build(spec)
            assert lat.start == start_for(lat.n_pf)
            assert (lat.st_hand, lat.st_pitch) == supertwist_for(
                lat.n_pf, lat.start, spec.mon_len, spec.mon_width
            )

    def test_supertwist_disabled_when_n_pf_13(self):
        spec = MTSamplingSpec(n_pf=(13, 13))
        lat, _, _, _, _, _ = sample_mt_build(spec)
        assert lat.n_pf == 13
        assert lat.st_hand == 0
        assert lat.st_pitch == float("inf")

    def test_supertwist_left_handed_when_n_pf_above_13(self):
        spec = MTSamplingSpec(n_pf=(14, 14))
        lat, _, _, _, _, _ = sample_mt_build(spec)
        assert lat.n_pf == 14
        assert lat.st_hand == -1
        expected_pitch = supertwist_for(
            14, start_for(14), spec.mon_len, spec.mon_width
        )[1]
        assert lat.st_pitch == pytest.approx(expected_pitch)

    def test_supertwist_right_handed_when_n_pf_below_13(self):
        spec = MTSamplingSpec(n_pf=(12, 12))
        lat, _, _, _, _, _ = sample_mt_build(spec)
        assert lat.n_pf == 12
        assert lat.st_hand == +1

    def test_curl_always_fires_when_prob_one(self):
        spec = MTSamplingSpec(
            curl_prob=1.0,
            curl_fraction=(0.1, 0.3),
            curl_kappa=(0.001, 0.002),
        )
        for _ in range(20):
            lat, _, curl, _, _, _ = sample_mt_build(spec)
            assert curl is not None
            assert len(curl) == lat.n_pf

    def test_curl_same_for_every_pf_of_one_mt(self):
        spec = MTSamplingSpec(
            curl_prob=1.0,
            curl_fraction=(0.1, 0.4),
            curl_kappa=(0.001, 0.003),
        )
        _, _, curl, _, _, _ = sample_mt_build(spec)
        assert curl is not None
        first = curl[0]
        for c in curl[1:]:
            assert c is first or (
                c.onset_arc == first.onset_arc
                and c.kappa_max == first.kappa_max
                and c.ramp_length == first.ramp_length
            )

    def test_curl_onset_inside_total_arc(self):
        spec = MTSamplingSpec(
            n_dimers=(10, 10),
            curl_prob=1.0,
            curl_fraction=(0.2, 0.5),
            curl_kappa=(0.001, 0.003),
        )
        lat, n_dim, curl, _, _, _ = sample_mt_build(spec)
        total_arc = int(n_dim[0]) * lat.dimer_step
        assert curl is not None
        c = curl[0]
        assert 0.0 < c.onset_arc <= total_arc
        curled_len = total_arc - c.onset_arc
        assert c.ramp_length <= curled_len + 1e-9

    def test_curl_fraction_zero_yields_onset_at_total_arc(self):
        spec = MTSamplingSpec(
            n_dimers=(10, 10),
            curl_prob=1.0,
            curl_fraction=(0.0, 0.0),
            curl_kappa=(0.001, 0.001),
        )
        lat, n_dim, curl, _, _, _ = sample_mt_build(spec)
        total_arc = int(n_dim[0]) * lat.dimer_step
        assert curl[0].onset_arc == pytest.approx(total_arc)

    def test_deterministic_under_seed(self):
        spec = MTSamplingSpec(
            n_pf=(11, 16),
            n_dimers=(5, 20),
            curl_prob=0.5,
            curl_fraction=(0.1, 0.3),
            curl_kappa=(0.001, 0.003),
            jitter_trans=(0.5, 2.0),
            jitter_rot=(0.5, 2.0),
        )
        random.seed(7)
        np.random.seed(7)
        a = [sample_mt_build(spec) for _ in range(10)]
        random.seed(7)
        np.random.seed(7)
        b = [sample_mt_build(spec) for _ in range(10)]
        for (la, na, ca, ba, ja, ma), (lb, nb, cb, bb, jb, mb) in zip(a, b):
            assert la == lb
            assert np.array_equal(na, nb)
            assert (ca is None) == (cb is None)
            if ca is not None:
                assert ca[0] == cb[0]
            assert (ba is None) == (bb is None)
            if ba is not None:
                assert ba == bb
            assert ja == jb
            assert np.array_equal(ma, mb)

    def test_bend_never_fires_when_prob_zero(self):
        spec = MTSamplingSpec(bend_prob=0.0, bend_kappa=(1e-5, 1e-4))
        for _ in range(50):
            _, _, _, bend, _, _ = sample_mt_build(spec)
            assert bend is None

    def test_bend_always_fires_when_prob_one(self):
        spec = MTSamplingSpec(
            bend_prob=1.0,
            bend_kappa=(1e-5, 1e-4),
        )
        for _ in range(20):
            _, _, _, bend, _, _ = sample_mt_build(spec)
            assert bend is not None
            assert 1e-5 <= bend.kappa_max <= 1e-4
            assert 0.0 <= bend.phi < 2.0 * 3.141592653589793 + 1e-9

    def test_bend_independent_of_curl(self):
        """curl and bend are independent draws: both can coexist."""
        spec = MTSamplingSpec(
            bend_prob=1.0,
            bend_kappa=(1e-4, 1e-4),
            curl_prob=1.0,
            curl_fraction=(0.1, 0.3),
            curl_kappa=(0.001, 0.002),
        )
        _, _, curl, bend, _, _ = sample_mt_build(spec)
        assert curl is not None
        assert bend is not None

    def test_bend_onset_and_ramp_scale_with_total_arc(self):
        """onset_arc and ramp_length are fractions of the total arc."""
        spec = MTSamplingSpec(
            n_dimers=(12, 12),
            bend_prob=1.0,
            bend_kappa=(1e-4, 1e-4),
            bend_onset_frac=(0.25, 0.25),
            bend_ramp_frac=(0.5, 0.5),
        )
        lat, n_dim, _, bend, _, _ = sample_mt_build(spec)
        total_arc = int(n_dim[0]) * lat.dimer_step
        assert bend.onset_arc == pytest.approx(0.25 * total_arc)
        assert bend.ramp_length == pytest.approx(0.5 * total_arc)

    def test_jitter_drawn_unconditionally(self):
        """A Jitter is always returned, even with default (0, 0) ranges."""
        spec = MTSamplingSpec()
        for _ in range(20):
            _, _, _, _, jitter, _ = sample_mt_build(spec)
            assert isinstance(jitter, Jitter)
            assert jitter.sigma_trans_A == 0.0
            assert jitter.sigma_rot_deg == 0.0

    def test_jitter_within_ranges(self):
        spec = MTSamplingSpec(
            jitter_trans=(0.5, 2.0),
            jitter_rot=(0.5, 2.0),
        )
        for _ in range(200):
            _, _, _, _, jitter, _ = sample_mt_build(spec)
            assert 0.5 <= jitter.sigma_trans_A <= 2.0
            assert 0.5 <= jitter.sigma_rot_deg <= 2.0
            assert jitter.is_active

    def test_jitter_degenerate_zero_range_is_inactive(self):
        spec = MTSamplingSpec(jitter_trans=(0.0, 0.0), jitter_rot=(0.0, 0.0))
        _, _, _, _, jitter, _ = sample_mt_build(spec)
        assert not jitter.is_active

    def test_n_dimers_per_pf_shape_and_bounds(self):
        """n_dimers_per_pf is (n_pf,), every entry in [1, n_dimers_hi]."""
        spec = MTSamplingSpec(
            n_pf=(11, 16),
            n_dimers=(10, 15),
            end_spread=(0, 4),
        )
        for _ in range(200):
            lat, n_dim, _, _, _, _ = sample_mt_build(spec)
            assert isinstance(n_dim, np.ndarray)
            assert n_dim.shape == (lat.n_pf,)
            assert int(n_dim.max()) <= 15
            assert int(n_dim.min()) >= 1

    def test_end_spread_zero_gives_equal_lengths_and_no_extra_draws(self):
        """A degenerate (0, 0) spread is a no-op on the random stream."""
        spec_with = MTSamplingSpec(
            n_pf=(11, 16), n_dimers=(5, 20), end_spread=(0, 0)
        )
        spec_without = MTSamplingSpec(n_pf=(11, 16), n_dimers=(5, 20))
        random.seed(99)
        np.random.seed(99)
        a = [sample_mt_build(spec_with) for _ in range(10)]
        random.seed(99)
        np.random.seed(99)
        b = [sample_mt_build(spec_without) for _ in range(10)]
        for (la, na, *_), (lb, nb, *_) in zip(a, b):
            assert la == lb
            assert np.array_equal(na, nb)
            assert np.all(na == na[0])  # every PF the same length

    def test_curl_onset_per_pf_matches_own_length(self):
        """Each PF's onset_arc recovers the same fraction f = 1 - onset/L_i."""
        spec = MTSamplingSpec(
            n_pf=(11, 14),
            n_dimers=(10, 20),
            end_spread=(0, 5),
            curl_prob=1.0,
            curl_fraction=(0.1, 0.4),
            curl_kappa=(0.001, 0.003),
        )
        for _ in range(20):
            lat, n_dim, curl, _, _, _ = sample_mt_build(spec)
            assert curl is not None
            fractions = []
            for i, c in enumerate(curl):
                L_i = int(n_dim[i]) * lat.dimer_step
                fractions.append(1.0 - c.onset_arc / L_i)
            for f in fractions[1:]:
                assert f == pytest.approx(fractions[0], abs=1e-9)

    def test_site_mask_shape_and_end(self):
        """site_mask is False past each PF's length, True within it."""
        spec = MTSamplingSpec(
            n_pf=(11, 14),
            n_dimers=(10, 20),
            end_spread=(0, 5),
            hole_rate=0.0,
        )
        for _ in range(20):
            lat, n_dim, _, _, _, mask = sample_mt_build(spec)
            max_n = int(n_dim.max())
            assert mask.shape == (lat.n_pf, max_n)
            for i in range(lat.n_pf):
                n_i = int(n_dim[i])
                assert mask[i, :n_i].all()
                if n_i < max_n:
                    assert not mask[i, n_i:].any()

    def test_large_hole_rate_punches_interior_sites(self):
        spec = MTSamplingSpec(
            n_pf=(14, 14),
            n_dimers=(30, 30),
            hole_rate=200.0,
            hole_size=((1, 2), (1, 3)),
        )
        _, _, _, _, _, mask = sample_mt_build(spec)
        assert not mask.all()
