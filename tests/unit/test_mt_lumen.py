"""Unit tests for the luminal-particle point process and sites.

Covers :func:`lumen_positions` (validation, the draw contract --
``length_A <= 0`` skips both draws, ``n == 0`` skips the second --
the sorted/hard-core output, and the point-process statistics),
:func:`lumen_sites` (validation, the draw contract, the radial
inset with its clamp to zero, the discretised PF azimuth, and
unit-norm quaternions), and ``NetMT(lumen=...)`` end to end
(construction validation, the post-pass at ``prob = 1`` and ``prob =
0``, reproducibility under a fixed seed, and the ``mmer_id``
numbering when combined with ``decorations``).
"""

import random

import numpy as np
import vtk
import pytest

from polnet.sample.filaments.footprint_unit import FootprintUnit
from polnet.sample.filaments.mt import (
    DecorationSpec,
    LumenSpec,
    MTDimer,
    MTLatticeParams,
    NetMT,
    lumen_positions,
    lumen_sites,
)
from tests.conftest import mt_dimer_blob

V_SIZE = 10.0

# ---------------------------------------------------------------------------
# lumen_positions: validation
# ---------------------------------------------------------------------------


class TestLumenPositionsValidation:
    def test_negative_density_raises(self):
        with pytest.raises(ValueError, match="density"):
            lumen_positions(1000.0, -1.0, 50.0)

    def test_negative_min_gap_raises(self):
        with pytest.raises(ValueError, match="min_gap_A"):
            lumen_positions(1000.0, 1.0, -1.0)


# ---------------------------------------------------------------------------
# lumen_positions: draw-free edge cases
# ---------------------------------------------------------------------------


class _RaisingRng:
    """Stub whose ``poisson``/``random`` fail the test if ever called."""

    def poisson(self, lam):
        raise AssertionError("rng.poisson must not be called.")

    def random(self, size):
        raise AssertionError("rng.random must not be called.")


class _ZeroPoissonRng:
    """Stub returning ``n = 0`` from ``poisson`` and refusing ``random``."""

    def poisson(self, lam):
        return 0

    def random(self, size):
        raise AssertionError("rng.random must not be called when n == 0.")


class TestLumenPositionsEdgeCases:
    def test_length_zero_returns_empty_without_any_draw(self):
        pos = lumen_positions(0.0, 2.0, 50.0, rng=_RaisingRng())
        assert pos.shape == (0,)
        assert pos.dtype == float

    def test_length_negative_returns_empty_without_any_draw(self):
        pos = lumen_positions(-10.0, 2.0, 50.0, rng=_RaisingRng())
        assert pos.shape == (0,)

    def test_poisson_zero_returns_empty_after_draw(self):
        pos = lumen_positions(1000.0, 2.0, 50.0, rng=_ZeroPoissonRng())
        assert pos.shape == (0,)


# ---------------------------------------------------------------------------
# lumen_positions: exact draw contract, n = rng.poisson(...) then rng.random(n)
# ---------------------------------------------------------------------------


class _CountingRng:
    """Wraps a real Generator, logging ``poisson``/``random`` calls."""

    def __init__(self, rng):
        self._rng = rng
        self.calls = []

    def poisson(self, lam):
        self.calls.append(("poisson", lam))
        return self._rng.poisson(lam)

    def random(self, size):
        self.calls.append(("random", size))
        return self._rng.random(size)


class TestLumenPositionsDrawContract:
    def test_exactly_one_poisson_then_one_random_of_size_n(self):
        rng = _CountingRng(np.random.default_rng(0))
        length_A, density = 1000.0, 5.0
        pos = lumen_positions(length_A, density, 10.0, rng=rng)

        assert len(rng.calls) == 2
        assert rng.calls[0] == ("poisson", density * length_A / 1000.0)
        kind, size = rng.calls[1]
        assert kind == "random"
        # size drawn equals the raw Poisson count, not the post-filter
        # kept count (filtering only drops candidates, never redraws).
        assert size >= pos.shape[0]


# ---------------------------------------------------------------------------
# lumen_positions: output shape/order/window/hard-core gap
# ---------------------------------------------------------------------------


class TestLumenPositionsOutput:
    def test_output_sorted_within_window_and_gap_respected(self):
        length_A, density, min_gap_A = 5000.0, 20.0, 30.0
        rng = np.random.default_rng(2026)
        pos = lumen_positions(length_A, density, min_gap_A, rng=rng)

        assert pos.ndim == 1
        assert np.all(np.diff(pos) >= 0.0)
        assert np.all(pos >= 0.0)
        assert np.all(pos <= length_A)
        if pos.shape[0] > 1:
            assert np.all(np.diff(pos) >= min_gap_A - 1e-9)

    def test_large_gap_bounds_the_kept_count(self):
        length_A, min_gap_A = 1000.0, 200.0
        rng = np.random.default_rng(3)
        # A very high density so the Poisson draw is essentially
        # guaranteed to over-saturate the window.
        pos = lumen_positions(length_A, 2000.0, min_gap_A, rng=rng)
        assert pos.shape[0] <= length_A / min_gap_A + 1

    def test_same_seed_gives_identical_output(self):
        np.random.seed(11)
        pos_a = lumen_positions(2000.0, 4.0, 40.0)
        np.random.seed(11)
        pos_b = lumen_positions(2000.0, 4.0, 40.0)
        np.testing.assert_array_equal(pos_a, pos_b)


# ---------------------------------------------------------------------------
# lumen_positions: point-process statistics
# ---------------------------------------------------------------------------


class TestLumenPositionsGateStatistics:
    def test_count_within_10_percent_of_mean_over_many_seeds(self):
        # min_gap_A = 0: no candidate is ever rejected (ties have
        # probability zero under a continuous draw), so the kept
        # count equals the raw Poisson count exactly, and the mean
        # over many independent seeds should recover density *
        # length_A / 1000.
        length_A, density = 100_000.0, 2.0
        expected = density * length_A / 1000.0  # 200.0

        counts = []
        for seed in range(200):
            rng = np.random.default_rng(seed)
            pos = lumen_positions(length_A, density, 0.0, rng=rng)
            counts.append(pos.shape[0])

        mean_count = float(np.mean(counts))
        assert mean_count == pytest.approx(expected, rel=0.10)


# ---------------------------------------------------------------------------
# lumen_sites: validation
# ---------------------------------------------------------------------------


class TestLumenSitesValidation:
    def test_axial_s_not_1d_raises(self):
        with pytest.raises(ValueError, match="axial_s"):
            lumen_sites(np.zeros((2, 2)), 13, 100.0, 20.0, 5.0)

    def test_n_pf_below_one_raises(self):
        with pytest.raises(ValueError, match="n_pf"):
            lumen_sites(np.array([1.0]), 0, 100.0, 20.0, 5.0)

    def test_radius_not_positive_raises(self):
        with pytest.raises(ValueError, match="radius"):
            lumen_sites(np.array([1.0]), 13, 0.0, 20.0, 5.0)

    def test_wall_half_negative_raises(self):
        with pytest.raises(ValueError, match="wall_half_A"):
            lumen_sites(np.array([1.0]), 13, 100.0, -1.0, 5.0)

    def test_bounding_radius_scalar_negative_raises(self):
        with pytest.raises(ValueError, match="bounding_radius_A"):
            lumen_sites(np.array([1.0]), 13, 100.0, 20.0, -5.0)

    def test_bounding_radius_array_entry_negative_raises(self):
        with pytest.raises(ValueError, match="bounding_radius_A"):
            lumen_sites(
                np.array([1.0, 2.0]), 13, 100.0, 20.0, np.array([5.0, -1.0])
            )


# ---------------------------------------------------------------------------
# lumen_sites: m == 0 draws nothing
# ---------------------------------------------------------------------------


class _RaisingRngSites:
    """Stub whose ``random`` fails the test if ever called."""

    def random(self, size):
        raise AssertionError("rng.random must not be called.")


class TestLumenSitesEmpty:
    def test_empty_axial_s_returns_empty_arrays_without_drawing(self):
        pos, quat = lumen_sites(
            np.zeros(0), 13, 100.0, 20.0, 5.0, rng=_RaisingRngSites()
        )
        assert pos.shape == (0, 3)
        assert quat.shape == (0, 4)


# ---------------------------------------------------------------------------
# lumen_sites: exact draw contract, u = rng.random(m) then v = rng.random(
# (m, 3))
# ---------------------------------------------------------------------------


class _CountingRngSites:
    """Wraps a real Generator, logging ``random`` calls."""

    def __init__(self, rng):
        self._rng = rng
        self.calls = []

    def random(self, size):
        self.calls.append(size)
        return self._rng.random(size)


class TestLumenSitesDrawContract:
    def test_exactly_u_then_v_in_that_order(self):
        axial_s = np.array([0.0, 10.0, 20.0, 30.0])
        rng = _CountingRngSites(np.random.default_rng(0))
        lumen_sites(axial_s, 13, 100.0, 20.0, 5.0, rng=rng)
        assert rng.calls == [4, (4, 3)]


# ---------------------------------------------------------------------------
# lumen_sites: shapes and the axial coordinate
# ---------------------------------------------------------------------------


class TestLumenSitesShapesAndAxis:
    def test_shapes(self):
        axial_s = np.array([5.0, 15.0, 25.0])
        rng = np.random.default_rng(1)
        pos, quat = lumen_sites(axial_s, 13, 100.0, 20.0, 5.0, rng=rng)
        assert pos.shape == (3, 3)
        assert quat.shape == (3, 4)

    def test_z_equals_axial_s(self):
        axial_s = np.array([5.0, 15.0, 25.0])
        rng = np.random.default_rng(1)
        pos, _ = lumen_sites(axial_s, 13, 100.0, 20.0, 5.0, rng=rng)
        np.testing.assert_array_equal(pos[:, 2], axial_s)


# ---------------------------------------------------------------------------
# lumen_sites: radial inset, including the clamp to 0 and the per-particle
# array form of bounding_radius_A
# ---------------------------------------------------------------------------


class TestLumenSitesRadialInset:
    def test_radial_distance_matches_scalar_bounding_radius(self):
        axial_s = np.array([0.0, 10.0, 20.0, 30.0, 40.0])
        radius, wall_half_A, bounding = 100.0, 20.0, 5.0
        rng = np.random.default_rng(4)
        pos, _ = lumen_sites(
            axial_s, 13, radius, wall_half_A, bounding, rng=rng
        )
        rho = np.hypot(pos[:, 0], pos[:, 1])
        expected = max(radius - wall_half_A - bounding, 0.0)
        np.testing.assert_allclose(rho, expected, atol=1e-9)

    def test_radial_distance_matches_per_particle_array(self):
        axial_s = np.array([0.0, 10.0, 20.0])
        radius, wall_half_A = 100.0, 20.0
        bounding = np.array([5.0, 30.0, 60.0])
        rng = np.random.default_rng(5)
        pos, _ = lumen_sites(
            axial_s, 13, radius, wall_half_A, bounding, rng=rng
        )
        rho = np.hypot(pos[:, 0], pos[:, 1])
        expected = np.maximum(radius - wall_half_A - bounding, 0.0)
        np.testing.assert_allclose(rho, expected, atol=1e-9)

    def test_oversized_bounding_radius_clamps_to_axis(self):
        axial_s = np.array([0.0])
        rng = np.random.default_rng(6)
        pos, _ = lumen_sites(axial_s, 13, 100.0, 20.0, 1000.0, rng=rng)
        rho = np.hypot(pos[:, 0], pos[:, 1])
        np.testing.assert_allclose(rho, 0.0, atol=1e-9)


# ---------------------------------------------------------------------------
# lumen_sites: azimuth is discretised to one of n_pf PF directions
# ---------------------------------------------------------------------------


class TestLumenSitesAzimuth:
    def test_azimuth_is_a_multiple_of_2pi_over_n_pf(self):
        n_pf = 13
        axial_s = np.zeros(500)
        rng = np.random.default_rng(7)
        pos, _ = lumen_sites(axial_s, n_pf, 100.0, 20.0, 5.0, rng=rng)

        theta = np.arctan2(pos[:, 1], pos[:, 0]) % (2.0 * np.pi)
        step = 2.0 * np.pi / n_pf
        multiples = theta / step
        nearest = np.round(multiples)
        np.testing.assert_allclose(multiples, nearest, atol=1e-6)


# ---------------------------------------------------------------------------
# lumen_sites: quaternions are unit-norm
# ---------------------------------------------------------------------------


class TestLumenSitesQuaternions:
    def test_quaternions_have_unit_norm(self):
        axial_s = np.linspace(0.0, 100.0, 50)
        rng = np.random.default_rng(8)
        _, quat = lumen_sites(axial_s, 13, 100.0, 20.0, 5.0, rng=rng)
        norms = np.linalg.norm(quat, axis=1)
        np.testing.assert_allclose(norms, 1.0, atol=1e-9)


# ---------------------------------------------------------------------------
# NetMT(lumen=...): fixtures (modelled on tests/unit/test_mt_decorate.py's
# own dimer/lattice/lumen_unit fixtures; copied rather than imported)
# ---------------------------------------------------------------------------


def _voi(shape=(120, 120, 120)):
    return np.ones(shape, dtype=bool)


def _offset_blob(shape=(24, 24, 24), sigma=2.0, offset_x=5.0):
    """Return a Gaussian blob offset ``offset_x`` voxels along local +x."""
    cx = (shape[0] - 1) / 2.0 + offset_x
    cy = (shape[1] - 1) / 2.0
    cz = (shape[2] - 1) / 2.0
    xs, ys, zs = np.indices(shape).astype(np.float32)
    r2 = (
        ((xs - cx) / sigma) ** 2
        + ((ys - cy) / sigma) ** 2
        + ((zs - cz) / sigma) ** 2
    )
    return np.exp(-0.5 * r2).astype(np.float32)


@pytest.fixture(scope="module")
def dimer():
    return MTDimer(tomo=mt_dimer_blob(), v_size=V_SIZE, mmer_iso=0.3)


@pytest.fixture(scope="module")
def lattice():
    return MTLatticeParams(
        n_pf=6,
        start=3,
        mon_len=40.0,
        mon_width=50.0,
        st_pitch=float("inf"),
        st_hand=0,
    )


@pytest.fixture(scope="module")
def unit():
    """Return an outer-surface decoration footprint, for the mixed test."""
    return FootprintUnit(tomo=_offset_blob(), v_size=V_SIZE, mmer_iso=0.3)


@pytest.fixture(scope="module")
def lumen_unit():
    """Return a small, centred Gaussian-sphere footprint (``offset_x = 0``).

    See ``tests/unit/test_mt_decorate.py``'s own ``lumen_unit`` for
    the full rationale; copied here rather than imported.
    """
    return FootprintUnit(
        tomo=_offset_blob(shape=(20, 20, 20), sigma=1.5, offset_x=0.0),
        v_size=V_SIZE,
        mmer_iso=0.3,
    )


# ---------------------------------------------------------------------------
# NetMT(lumen=...): construction validation
# ---------------------------------------------------------------------------


class TestNetMTLumenValidation:
    def test_lumen_not_a_pair_raises_type_error(self, dimer, lattice):
        spec = LumenSpec(
            codes=("lum",), prob=0.5, density=(1.0, 2.0), min_gap_A=10.0
        )
        with pytest.raises(TypeError, match="lumen"):
            NetMT(_voi(), V_SIZE, dimer, lattice, 4, 5.0, lumen=(spec,))

    def test_lumen_units_count_mismatch_raises_value_error(
        self, dimer, lattice, lumen_unit
    ):
        spec = LumenSpec(
            codes=("a", "b"), prob=0.5, density=(1.0, 2.0), min_gap_A=10.0
        )
        with pytest.raises(ValueError, match="units"):
            NetMT(
                _voi(),
                V_SIZE,
                dimer,
                lattice,
                4,
                5.0,
                lumen=(spec, [lumen_unit]),
            )


# ---------------------------------------------------------------------------
# NetMT(lumen=...): end-to-end pass
# ---------------------------------------------------------------------------


class TestNetMTLumen:
    def test_lumen_particles_placed_and_num_lattice_mmers_unchanged(
        self, dimer, lattice, lumen_unit
    ):
        spec = LumenSpec(
            codes=("lum",), prob=1.0, density=(50.0, 50.0), min_gap_A=20.0
        )

        random.seed(5)
        np.random.seed(5)
        net_plain = NetMT(
            _voi(), V_SIZE, dimer, lattice, 5, 100.0, max_tries=20
        )
        net_plain.build_network()

        random.seed(5)
        np.random.seed(5)
        net_lum = NetMT(
            _voi(),
            V_SIZE,
            dimer,
            lattice,
            5,
            100.0,
            max_tries=20,
            lumen=(spec, [lumen_unit]),
        )
        net_lum.build_network()

        assert net_lum.num_pmers == net_plain.num_pmers
        total_lumen = sum(
            p.decoration_indices.size for p in net_lum.pmers_list
        )
        assert total_lumen > 0
        for p_plain, p_lum in zip(net_plain.pmers_list, net_lum.pmers_list):
            assert p_lum.num_lattice_mmers == p_plain.num_lattice_mmers
            for idx in p_lum.decoration_indices:
                assert p_lum.get_mmer_id(int(idx)) == 1
                assert p_lum.get_mmer_code(int(idx)) == "lum"

    def test_lumen_mmer_id_after_decorations_is_one_plus_n_decorations(
        self, dimer, lattice, unit, lumen_unit
    ):
        dec_spec = DecorationSpec(
            code="x", site="dimer", prob=0.0, coverage=(0.5, 0.5), run=(2, 2)
        )
        lumen_spec = LumenSpec(
            codes=("lum",), prob=1.0, density=(50.0, 50.0), min_gap_A=20.0
        )

        random.seed(7)
        np.random.seed(7)
        net = NetMT(
            _voi(),
            V_SIZE,
            dimer,
            lattice,
            5,
            100.0,
            max_tries=20,
            decorations=[(dec_spec, unit)],
            lumen=(lumen_spec, [lumen_unit]),
        )
        net.build_network()

        total_lumen = 0
        for p in net.pmers_list:
            for idx in p.decoration_indices:
                total_lumen += 1
                assert p.get_mmer_id(int(idx)) == 2
        assert total_lumen > 0

    def test_prob_zero_lumen_draws_nothing(self, dimer, lattice, lumen_unit):
        spec0 = LumenSpec(
            codes=("lum",), prob=0.0, density=(50.0, 50.0), min_gap_A=20.0
        )

        random.seed(17)
        np.random.seed(17)
        net_plain = NetMT(_voi(), V_SIZE, dimer, lattice, 4, 5.0, max_tries=20)
        net_plain.build_network()
        random_state_plain = random.getstate()
        np_state_plain = np.random.get_state()

        random.seed(17)
        np.random.seed(17)
        net_lum = NetMT(
            _voi(),
            V_SIZE,
            dimer,
            lattice,
            4,
            5.0,
            max_tries=20,
            lumen=(spec0, [lumen_unit]),
        )
        net_lum.build_network()
        random_state_lum = random.getstate()
        np_state_lum = np.random.get_state()

        # If _place_lumen_on drew anything beyond the shared
        # placement loop, the two global RNG streams would diverge.
        assert random_state_plain == random_state_lum
        assert np_state_plain[0] == np_state_lum[0]
        np.testing.assert_array_equal(np_state_plain[1], np_state_lum[1])
        assert np_state_plain[2:] == np_state_lum[2:]

        assert net_lum.num_pmers == net_plain.num_pmers
        for p_plain, p_lum in zip(net_plain.pmers_list, net_lum.pmers_list):
            assert p_lum.num_mmers == p_plain.num_mmers
            assert p_lum.decoration_indices.size == 0

    def test_seeded_lumen_builds_are_reproducible(
        self, dimer, lattice, lumen_unit
    ):
        spec = LumenSpec(
            codes=("lum",), prob=1.0, density=(50.0, 50.0), min_gap_A=20.0
        )

        def _build():
            random.seed(29)
            np.random.seed(29)
            # vtkSelectEnclosedPoints (the overlap test behind
            # placement) draws its ray directions from VTK's own
            # global generator, which neither seed above touches;
            # reseed it too, or an earlier VTK-heavy test in the
            # same process changes which borderline candidates pass.
            vtk.vtkMath.RandomSeed(29)
            net = NetMT(
                _voi(),
                V_SIZE,
                dimer,
                lattice,
                5,
                100.0,
                max_tries=20,
                lumen=(spec, [lumen_unit]),
            )
            net.build_network()
            return net

        net1 = _build()
        net2 = _build()

        counts1 = [p.decoration_indices.size for p in net1.pmers_list]
        counts2 = [p.decoration_indices.size for p in net2.pmers_list]
        assert counts1 == counts2
        assert sum(counts1) > 0
        for p1, p2 in zip(net1.pmers_list, net2.pmers_list):
            for i1, i2 in zip(p1.decoration_indices, p2.decoration_indices):
                np.testing.assert_array_equal(
                    p1.get_mmer_center(int(i1)), p2.get_mmer_center(int(i2))
                )

    def test_particles_clear_the_wall_by_distance_to_nearest_dimer(
        self, dimer, lattice, lumen_unit
    ):
        # Weak, honest wall-clearance check: the
        # exact inverse of lattice_to_world is not available to a
        # test, so this checks the distance from a placed particle's
        # centre to its host's *nearest* lattice dimer centre is at
        # least the dimer's own radial_half_extent_A -- necessary,
        # not sufficient, for the particle not to poke into the wall.
        spec = LumenSpec(
            codes=("lum",), prob=1.0, density=(50.0, 50.0), min_gap_A=20.0
        )

        random.seed(31)
        np.random.seed(31)
        net = NetMT(
            _voi(),
            V_SIZE,
            dimer,
            lattice,
            5,
            100.0,
            max_tries=20,
            lumen=(spec, [lumen_unit]),
        )
        net.build_network()

        checked = 0
        for p in net.pmers_list:
            lattice_centers = np.stack(
                [p.get_mmer_center(k) for k in range(p.num_lattice_mmers)]
            )
            for idx in p.decoration_indices:
                c = p.get_mmer_center(int(idx))
                dmin = float(
                    np.min(np.linalg.norm(lattice_centers - c, axis=1))
                )
                assert dmin >= dimer.radial_half_extent_A - 1e-6
                checked += 1
        assert checked > 0
