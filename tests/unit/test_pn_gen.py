"""Unit tests for PnGen: construction, properties, scale, and from_params."""

import pytest

from polnet.sample.pns.pn import PnGen
from polnet.templates import cache as template_cache
from tests.conftest import V_SIZE

# ---------------------------------------------------------------------------
# Minimal params dict for PnGen.from_params
# ---------------------------------------------------------------------------


def _pn_params(mmer_id="pdb_1bxn", occ=0.01):
    """Build a minimal PnGen params dict, keyed on a real registry code."""
    return {
        "MMER_ID": mmer_id,
        "MMER_ISO": 0.5,
        "PMER_L": 1.5,
        "PMER_L_MAX": 200.0,
        "PMER_OCC": occ,
        "PMER_OVER_TOL": 0.0,
    }


# ---------------------------------------------------------------------------
# PnGen direct construction
# ---------------------------------------------------------------------------


class TestPnGenInit:
    def _make_gen(self, dummy_density_map):
        return PnGen(
            surf_dec=0.9,
            mmer_id="test_protein",
            model=dummy_density_map,
            mmer_iso=0.5,
            pmer_l=1.5,
            pmer_l_max=200.0,
            pmer_occ_rg=(0.01, 0.02),
            pmer_over_tol=0.0,
        )

    def test_mask_is_bool_array(self, dummy_density_map):
        gen = self._make_gen(dummy_density_map)
        assert gen.mask.dtype == bool

    def test_mask_shape_matches_model(self, dummy_density_map):
        gen = self._make_gen(dummy_density_map)
        assert gen.mask.shape == gen.model.shape

    def test_rnd_occ_in_range(self, dummy_density_map):
        gen = self._make_gen(dummy_density_map)
        values = [gen.rnd_occ() for _ in range(200)]
        assert all(0.01 <= v <= 0.02 for v in values)

    def test_surf_diam_positive(self, dummy_density_map):
        gen = self._make_gen(dummy_density_map)
        assert gen.surf_diam > 0.0

    def test_set_scale_changes_surf_diam(self, dummy_density_map):
        gen = self._make_gen(dummy_density_map)
        diam_before = gen.surf_diam
        gen.set_scale(V_SIZE * 2)
        # Diameter should change (roughly double)
        assert gen.surf_diam != pytest.approx(diam_before, rel=0.01)


# ---------------------------------------------------------------------------
# PnGen.from_params
# ---------------------------------------------------------------------------


class TestPnGenFromParams:
    @pytest.fixture(autouse=True)
    def _patch_footprint(self, monkeypatch, dummy_density_map):
        """Pin template_cache.footprint to the dummy density map."""

        def _fake_footprint(registry, code, v_size, cache_root=None):
            return dummy_density_map

        monkeypatch.setattr(template_cache, "footprint", _fake_footprint)

    def test_from_params_stores_pmer_l(self, registry):
        params = _pn_params()
        gen = PnGen.from_params(
            params, registry=registry, surf_dec=0.9, v_size=V_SIZE
        )
        assert gen.pmer_l == pytest.approx(params["PMER_L"])

    def test_from_params_stores_pmer_l_max(self, registry):
        params = _pn_params()
        gen = PnGen.from_params(
            params, registry=registry, surf_dec=0.9, v_size=V_SIZE
        )
        assert gen.pmer_l_max == pytest.approx(params["PMER_L_MAX"])

    def test_from_params_scalar_occ_becomes_tuple(self, registry):
        """A scalar PMER_OCC should be promoted to a (v, v) tuple."""
        params = _pn_params(occ=0.05)
        gen = PnGen.from_params(
            params, registry=registry, surf_dec=0.9, v_size=V_SIZE
        )
        # rnd_occ should always return the fixed value when occ was scalar
        assert gen.rnd_occ() == pytest.approx(0.05)

    def test_from_params_mmer_svol_raises(self, registry):
        params = _pn_params()
        params["MMER_SVOL"] = "volume.mrc"
        with pytest.raises(ValueError):
            PnGen.from_params(
                params, registry=registry, surf_dec=0.9, v_size=V_SIZE
            )
