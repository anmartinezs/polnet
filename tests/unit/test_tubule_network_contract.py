"""Shared NetMT contract tests.

A single ``variant`` fixture (one ``"mt"`` entry) supplies a
``Variant.make_net`` that builds the network class, so the test bodies
below can take another singlet-only variant later without rewriting.
"""

import random
from collections.abc import Callable
from dataclasses import dataclass

import numpy as np
import pytest
import vtk

from polnet.sample.filaments.mt import (
    MTDimer,
    MTLatticeParams,
    NetMT,
)
from tests.conftest import mt_dimer_blob

V_SIZE = 10.0

# ---------------------------------------------------------------------------
# Variant fixture
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class Variant:
    name: str
    make_net: Callable  # make_net(voi, n_dimers=4, occ=5.0, **kw) -> Net
    units_per_dimer: int  # monomers placed per lattice dimer index
    n_pf: int  # polylines get_skel emits: one per protofilament
    bad_lattice: dict  # a non-MTLatticeParams stand-in


@pytest.fixture(scope="module")
def dimer():
    return MTDimer(tomo=mt_dimer_blob(), v_size=V_SIZE, mmer_iso=0.3)


def _voi(shape=(80, 80, 80)):
    return np.ones(shape, dtype=bool)


@pytest.fixture(params=["mt"], scope="module")
def variant(request, dimer):
    lattice = MTLatticeParams(
        n_pf=6,
        start=3,
        mon_len=40.0,
        mon_width=50.0,
        st_pitch=float("inf"),
        st_hand=0,
    )

    def make_net(voi, n_dimers=4, occ=5.0, dimer=dimer, lattice=lattice, **kw):
        return NetMT(
            voi, V_SIZE, dimer, lattice, n_dimers=n_dimers, occ=occ, **kw
        )

    return Variant(
        name="mt",
        make_net=make_net,
        units_per_dimer=lattice.n_pf,
        n_pf=lattice.n_pf,
        bad_lattice={"n_pf": 6},
    )


# ---------------------------------------------------------------------------
# Constructor & validation
# ---------------------------------------------------------------------------


class TestConstructValidation:
    def test_build_succeeds(self, variant):
        net = variant.make_net(_voi(), n_dimers=4, occ=5.0)
        assert net is not None
        assert net.polymer_occupancy == 0
        assert net.num_pmers == 0

    def test_rejects_non_mtdimer(self, variant):
        with pytest.raises(TypeError):
            variant.make_net(_voi(), dimer="not a dimer")

    def test_rejects_non_lattice_params(self, variant):
        with pytest.raises(TypeError):
            variant.make_net(_voi(), lattice=variant.bad_lattice)

    def test_rejects_zero_n_dimers(self, variant):
        with pytest.raises(ValueError):
            variant.make_net(_voi(), n_dimers=0, occ=5.0)

    def test_rejects_negative_n_dimers(self, variant):
        with pytest.raises(ValueError):
            variant.make_net(_voi(), n_dimers=-3, occ=5.0)

    def test_rejects_occ_below_zero(self, variant):
        with pytest.raises(ValueError):
            variant.make_net(_voi(), n_dimers=4, occ=-1.0)

    def test_rejects_occ_above_100(self, variant):
        with pytest.raises(ValueError):
            variant.make_net(_voi(), n_dimers=4, occ=101.0)

    def test_rejects_over_tolerance_out_of_range(self, variant):
        # OverlapTolerance allows 1.0 (it disables the check); use a
        # genuinely out-of-range value here instead.
        with pytest.raises(ValueError):
            variant.make_net(_voi(), n_dimers=4, occ=5.0, over_tolerance=1.5)

    def test_rejects_max_tries_zero(self, variant):
        with pytest.raises(ValueError):
            variant.make_net(_voi(), n_dimers=4, occ=5.0, max_tries=0)


# ---------------------------------------------------------------------------
# Build network — success on roomy VOI
# ---------------------------------------------------------------------------


class TestBuildNetworkSuccess:
    @pytest.fixture(autouse=True)
    def _seed(self):
        random.seed(1234)
        np.random.seed(1234)

    def test_places_at_least_one_polymer(self, variant):
        net = variant.make_net(
            _voi((80, 80, 80)), n_dimers=4, occ=5.0, max_tries=200
        )
        net.build_network()
        assert net.num_pmers >= 1

    def test_occupancy_positive_after_build(self, variant):
        net = variant.make_net(
            _voi((80, 80, 80)), n_dimers=4, occ=5.0, max_tries=200
        )
        net.build_network()
        assert net.polymer_occupancy > 0.0
        assert np.isfinite(net.polymer_occupancy)

    def test_anchors_finite_after_build(self, variant):
        net = variant.make_net(
            _voi((80, 80, 80)), n_dimers=4, occ=5.0, max_tries=200
        )
        net.build_network()
        for pmer in net.pmers_list:
            for k in range(pmer.num_mmers):
                assert np.isfinite(pmer.get_mmer_center(k)).all()

    def test_total_monomer_count(self, variant):
        net = variant.make_net(
            _voi((80, 80, 80)), n_dimers=4, occ=5.0, max_tries=200
        )
        net.build_network()
        expected_per_mt = variant.units_per_dimer * 4
        assert net.num_mmers == net.num_pmers * expected_per_mt


# ---------------------------------------------------------------------------
# Build network — rejection when VOI smaller than the filament bbox
# ---------------------------------------------------------------------------


class TestBuildNetworkRejection:
    @pytest.fixture(autouse=True)
    def _seed(self):
        random.seed(1)
        np.random.seed(1)

    def test_no_placement_when_voi_too_small(self, variant):
        tiny = np.ones((8, 8, 8), dtype=bool)
        net = variant.make_net(tiny, n_dimers=6, occ=5.0, max_tries=30)
        net.build_network()
        assert net.num_pmers == 0
        assert net.pmer_fails == 30


# ---------------------------------------------------------------------------
# vtp / get_skel wiring
# ---------------------------------------------------------------------------


class TestOutputs:
    @pytest.fixture(autouse=True)
    def _seed(self):
        random.seed(7)
        np.random.seed(7)

    def test_vtp_nonempty(self, variant):
        net = variant.make_net(
            _voi((80, 80, 80)), n_dimers=4, occ=5.0, max_tries=200
        )
        net.build_network()
        assert net.num_pmers >= 1
        vtp = net.vtp
        assert isinstance(vtp, vtk.vtkPolyData)
        assert vtp.GetNumberOfPoints() > 0
        assert vtp.GetNumberOfCells() > 0

    def test_skel_has_polylines_per_pf(self, variant):
        net = variant.make_net(
            _voi((80, 80, 80)), n_dimers=4, occ=5.0, max_tries=200
        )
        net.build_network()
        assert net.num_pmers >= 1
        skel = net.get_skel()
        expected = net.num_pmers * variant.n_pf
        assert skel.GetLines().GetNumberOfCells() == expected


# ---------------------------------------------------------------------------
# Determinism under fixed seed
# ---------------------------------------------------------------------------


class TestDeterminism:
    def test_two_runs_same_seed_match(self, variant):
        def _run():
            random.seed(99)
            np.random.seed(99)
            net = variant.make_net(
                _voi((80, 80, 80)), n_dimers=4, occ=5.0, max_tries=200
            )
            net.build_network()
            return [
                np.stack([p.get_mmer_center(k) for k in range(p.num_mmers)])
                for p in net.pmers_list
            ]

        a, b = _run(), _run()
        assert len(a) == len(b)
        for pa, pb in zip(a, b):
            np.testing.assert_allclose(pa, pb, atol=1e-10)
