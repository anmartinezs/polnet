"""Unit tests for NetMT: whole-microtubule placement network.

Tests under the network contract live in
``test_tubule_network_contract.py``; this file keeps only the
MT-only tests (curl, sampling mode).
"""

import random

import numpy as np
import pytest

from polnet.sample.filaments.mt import (
    Jitter,
    MTDimer,
    MTLatticeParams,
    MTSamplingSpec,
    NetMT,
    PFCurl,
)
from tests.conftest import mt_dimer_blob

V_SIZE = 10.0


# ---------------------------------------------------------------------------
# Fixtures
# ---------------------------------------------------------------------------


@pytest.fixture(scope="module")
def dimer():
    return MTDimer(tomo=mt_dimer_blob(), v_size=V_SIZE, mmer_iso=0.3)


@pytest.fixture
def small_lattice():
    return MTLatticeParams(
        n_pf=6,
        start=3,
        mon_len=40.0,
        mon_width=50.0,
        st_pitch=float("inf"),
        st_hand=0,
    )


def _voi(shape=(80, 80, 80)):
    return np.ones(shape, dtype=bool)


# ---------------------------------------------------------------------------
# Constructor & validation
# ---------------------------------------------------------------------------


class TestConstructValidation:
    def test_rejects_wrong_curl_length(self, dimer, small_lattice):
        with pytest.raises(ValueError):
            NetMT(
                _voi(),
                V_SIZE,
                dimer,
                small_lattice,
                4,
                5.0,
                curl_per_pf=[PFCurl()] * (small_lattice.n_pf - 1),
            )

    def test_accepts_matching_curl_length(self, dimer, small_lattice):
        net = NetMT(
            _voi(),
            V_SIZE,
            dimer,
            small_lattice,
            4,
            5.0,
            curl_per_pf=[PFCurl()] * small_lattice.n_pf,
        )
        assert net is not None

    def test_fixed_mode_accepts_jitter(self, dimer, small_lattice):
        net = NetMT(
            _voi(),
            V_SIZE,
            dimer,
            small_lattice,
            4,
            5.0,
            jitter=Jitter(sigma_trans_A=1.0, sigma_rot_deg=1.0),
        )
        assert net is not None

    def test_fixed_mode_rejects_wrong_jitter_type(self, dimer, small_lattice):
        with pytest.raises(TypeError, match="jitter"):
            NetMT(
                _voi(),
                V_SIZE,
                dimer,
                small_lattice,
                4,
                5.0,
                jitter="not-a-jitter",
            )

    def test_sampling_spec_with_jitter_raises(self, dimer):
        sampling_spec = MTSamplingSpec(n_pf=(13, 14), n_dimers=(3, 5))
        with pytest.raises(ValueError, match="mutually exclusive"):
            NetMT(
                _voi(),
                V_SIZE,
                dimer,
                occ=5.0,
                sampling_spec=sampling_spec,
                jitter=Jitter(sigma_trans_A=1.0),
            )

    def test_sampling_spec_with_site_mask_raises(self, dimer):
        sampling_spec = MTSamplingSpec(n_pf=(13, 14), n_dimers=(3, 5))
        mask = np.ones((14, 5), dtype=bool)
        with pytest.raises(ValueError, match="mutually exclusive"):
            NetMT(
                _voi(),
                V_SIZE,
                dimer,
                occ=5.0,
                sampling_spec=sampling_spec,
                site_mask=mask,
            )

    def test_fixed_mode_sequence_n_dimers_builds_ragged_mt(
        self, dimer, small_lattice
    ):
        seq = [4, 4, 3, 4, 2, 4]
        assert len(seq) == small_lattice.n_pf
        net = NetMT(
            _voi(),
            V_SIZE,
            dimer,
            small_lattice,
            seq,
            5.0,
        )
        net.build_network()
        assert net.num_pmers >= 1
        for pmer in net.pmers_list:
            assert list(pmer.n_dimers_per_pf) == seq

    def test_fixed_mode_site_mask_passes_through(self, dimer, small_lattice):
        mask = np.ones((small_lattice.n_pf, 4), dtype=bool)
        mask[0, 1] = False
        net = NetMT(
            _voi(),
            V_SIZE,
            dimer,
            small_lattice,
            4,
            5.0,
            site_mask=mask,
        )
        net.build_network()
        assert net.num_pmers >= 1
        for pmer in net.pmers_list:
            assert pmer.num_mmers == mask.sum()

    def test_fixed_mode_wrong_shape_site_mask_raises(
        self, dimer, small_lattice
    ):
        mask = np.ones((small_lattice.n_pf - 1, 4), dtype=bool)
        with pytest.raises(ValueError, match="site_mask"):
            NetMT(
                _voi(),
                V_SIZE,
                dimer,
                small_lattice,
                4,
                5.0,
                site_mask=mask,
            )


# ---------------------------------------------------------------------------
# Sampled mode
# ---------------------------------------------------------------------------


class TestSamplingMode:
    """NetMT in sampled mode — per-MT lattice/curl draws."""

    @pytest.fixture
    def sampling_spec(self):
        return MTSamplingSpec(
            n_pf=(13, 14),
            n_dimers=(3, 5),
            mon_len=20.0,
            mon_width=20.0,
        )

    def test_rejects_sampling_spec_with_scalar_lattice(
        self, dimer, sampling_spec, small_lattice
    ):
        with pytest.raises(ValueError, match="mutually exclusive"):
            NetMT(
                _voi(),
                V_SIZE,
                dimer,
                lattice_params=small_lattice,
                n_dimers=4,
                occ=5.0,
                sampling_spec=sampling_spec,
            )

    def test_rejects_neither_mode_configured(self, dimer):
        with pytest.raises(ValueError, match="sampling_spec"):
            NetMT(_voi(), V_SIZE, dimer, occ=5.0)

    def test_rejects_non_spec_type(self, dimer):
        with pytest.raises(TypeError, match="sampling_spec"):
            NetMT(
                _voi(),
                V_SIZE,
                dimer,
                occ=5.0,
                sampling_spec={"n_pf": (13, 14)},
            )

    def test_build_places_polymers_with_varying_lattice(
        self, dimer, sampling_spec
    ):
        random.seed(42)
        np.random.seed(42)
        net = NetMT(
            _voi((120, 120, 120)),
            V_SIZE,
            dimer,
            occ=5.0,
            max_tries=400,
            sampling_spec=sampling_spec,
        )
        net.build_network()
        assert net.num_pmers >= 2
        # At least one MT should have a different n_pf or n_dimers than
        # another under this seed + range.
        sigs = {
            (p.lattice_params.n_pf, tuple(p.n_dimers_per_pf.tolist()))
            for p in net.pmers_list
        }
        assert len(sigs) >= 2

    def test_all_pfs_of_one_mt_share_n_dimers(self, dimer, sampling_spec):
        """The fixture's spec has no end spread and no holes: every PF
        gets the same n_dimers and every site of every PF survives."""
        random.seed(7)
        np.random.seed(7)
        net = NetMT(
            _voi((120, 120, 120)),
            V_SIZE,
            dimer,
            occ=5.0,
            max_tries=200,
            sampling_spec=sampling_spec,
        )
        net.build_network()
        for pmer in net.pmers_list:
            n_pf = pmer.lattice_params.n_pf
            m_per_pf = pmer.n_dimers_per_pf
            assert pmer.num_mmers == pmer.site_mask.sum()
            assert pmer.num_mmers == n_pf * m_per_pf[0]

    def test_sampled_end_spread_produces_ragged_pfs(self, dimer):
        """A nonzero end_spread yields at least one MT with unequal PF
        lengths, over enough placement attempts under a fixed seed."""
        random.seed(3)
        np.random.seed(3)
        spec = MTSamplingSpec(
            n_pf=(13, 14),
            n_dimers=(6, 6),
            mon_len=20.0,
            mon_width=20.0,
            end_spread=(2, 2),
        )
        net = NetMT(
            _voi((120, 120, 120)),
            V_SIZE,
            dimer,
            occ=5.0,
            max_tries=400,
            sampling_spec=spec,
        )
        net.build_network()
        assert net.num_pmers >= 1
        assert any(
            len(set(pmer.n_dimers_per_pf.tolist())) > 1
            for pmer in net.pmers_list
        )
