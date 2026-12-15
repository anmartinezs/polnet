"""Integration tests for add_set_cproteins and add_set_mb_proteins."""

import random

import numpy as np
import pytest

from polnet.sample.pms.pm import PmGen
from polnet.templates import cache as template_cache
from tests.conftest import (
    LIPID_SPHERE_PARAMS,
    V_SIZE,
    add_lipid_sphere,
    assert_sample_invariants,
)

# ---------------------------------------------------------------------------
# Fixtures and helpers
# ---------------------------------------------------------------------------


def _seed(s=42):
    random.seed(s)
    np.random.seed(s)


def _pn_params(mmer_id="pdb_1bxn", occ=0.01):
    return {
        "MMER_ID": mmer_id,
        "MMER_ISO": 0.5,
        "PMER_L": 1.5,
        "PMER_L_MAX": 300.0,
        "PMER_OCC": occ,
        "PMER_OVER_TOL": 0.0,
    }


def _pm_params(mmer_id="pdb_mb_5wek", occ=0.01):
    return {
        "MMER_ID": mmer_id,
        "MMER_ISO": 0.5,
        "PMER_L": 1.5,
        "PMER_L_MAX": 300.0,
        "PMER_OCC": occ,
        "PMER_OVER_TOL": 0.0,
        "PMER_REVERSE_NORMALS": True,
    }


@pytest.fixture(autouse=True)
def _patch_footprint(monkeypatch, dummy_density_map):
    """Pin template_cache.footprint to the dummy density map."""

    def _fake_footprint(registry, code, v_size, cache_root=None):
        return dummy_density_map

    monkeypatch.setattr(template_cache, "footprint", _fake_footprint)


# ---------------------------------------------------------------------------
# Cytosolic proteins (add_set_cproteins)
# ---------------------------------------------------------------------------


class TestAddCProteins:
    def test_invariants_hold(self, basic_sample, registry):
        params = _pn_params()
        _seed()
        basic_sample.add_set_cproteins(params, registry=registry, surf_dec=0.9)
        assert_sample_invariants(basic_sample)

    def test_registry_type_is_cprotein_if_placed(self, basic_sample, registry):
        params = _pn_params()
        _seed()
        basic_sample.add_set_cproteins(params, registry=registry, surf_dec=0.9)
        motifs = basic_sample.motifs
        if len(motifs) > 0:
            label_reg = {e["label"]: e for e in basic_sample.label_registry}
            assert all(
                label_reg[l]["type"] == "cprotein" for l in motifs["label"]
            )

    def test_motifs_code_matches_mmer_id(self, basic_sample, registry):
        params = _pn_params()
        _seed()
        basic_sample.add_set_cproteins(params, registry=registry, surf_dec=0.9)
        motifs = basic_sample.motifs
        if len(motifs) > 0:
            label_reg = {e["label"]: e for e in basic_sample.label_registry}
            assert all(
                label_reg[l]["code"] == "pdb_1bxn" for l in motifs["label"]
            )

    def test_mmer_svol_raises(self, basic_sample, registry):
        params = _pn_params()
        params["MMER_SVOL"] = "volume.mrc"
        with pytest.raises(ValueError):
            basic_sample.add_set_cproteins(params, registry=registry)

    def test_registry_entry_added_if_proteins_placed(
        self, basic_sample, registry
    ):
        params = _pn_params()
        _seed()
        basic_sample.add_set_cproteins(params, registry=registry, surf_dec=0.9)
        if basic_sample._entity_id_counter > 1:
            assert len(basic_sample.label_registry) == 1
            assert basic_sample.label_registry[0]["code"] == "pdb_1bxn"
            # Regression: voi_before must be read before
            # build_network() (which carves the VOI), or the delta
            # is silently zero.
            assert basic_sample._voxel_counts["cprotein"] > 0

    def test_two_protein_species_accumulate(self, basic_sample, registry):
        p1 = _pn_params(occ=0.01)
        p2 = _pn_params(occ=0.01)
        p2["MMER_ID"] = "pdb_1f4a"
        _seed(42)
        basic_sample.add_set_cproteins(p1, registry=registry)
        n1 = basic_sample._entity_id_counter
        _seed(99)
        basic_sample.add_set_cproteins(p2, registry=registry)
        n2 = basic_sample._entity_id_counter
        assert n2 >= n1


# ---------------------------------------------------------------------------
# Membrane-bound proteins (add_set_mb_proteins)
# ---------------------------------------------------------------------------


# The four tests that place a lipid sphere first are in the slow set
# (on-demand, no CI): membrane proteins at the sample level, not the lipid
# engine, behind a sphere placed on the GPU per test (~3 s alone, 15-18 s in
# a default run whose workers share the GPU). The field path of the membrane
# proteins (tests/integration/test_mb_proteins_field.py) stays in the default
# run, and so does the first test here, which places nothing.
class TestAddMbProteins:
    def test_skips_silently_without_membranes(self, basic_sample, registry):
        """Without membranes, add_set_mb_proteins warns and returns."""
        params = _pm_params()
        _seed()
        # Should not raise; just skip placement
        basic_sample.add_set_mb_proteins(params, registry=registry)
        # Nothing placed
        assert len(basic_sample.label_registry) == 0

    @pytest.mark.slow
    def test_invariants_after_membrane_then_mb_protein(
        self, basic_sample, registry
    ):
        # First add membrane surface
        _seed(42)
        add_lipid_sphere(basic_sample, registry)
        # Then add membrane-bound protein
        params = _pm_params()
        _seed(99)
        basic_sample.add_set_mb_proteins(params, registry=registry)
        assert_sample_invariants(basic_sample)

    @pytest.mark.slow
    def test_registry_type_is_mbprotein_if_placed(
        self, basic_sample, registry
    ):
        _seed(42)
        add_lipid_sphere(basic_sample, registry)
        params = _pm_params()
        _seed(99)
        basic_sample.add_set_mb_proteins(params, registry=registry)
        motifs = basic_sample.motifs
        label_reg = {e["label"]: e for e in basic_sample.label_registry}
        # the lipid rows (type "membrane") are in the table too
        types = {label_reg[l]["type"] for l in np.unique(motifs["label"])}
        assert types <= {"membrane", "mbprotein"}
        prot = motifs[
            [label_reg[l]["type"] == "mbprotein" for l in motifs["label"]]
        ]
        assert len(prot) > 0
        # membrane-bound proteins sit on the lipid mid-surface (the
        # sphere of radius 100 A around the centre)
        xyz = np.stack([prot["x"], prot["y"], prot["z"]], 1)
        r = np.linalg.norm(
            xyz - np.array(LIPID_SPHERE_PARAMS["MB_CENTER_A"]), axis=1
        )
        assert np.all(np.abs(r - LIPID_SPHERE_PARAMS["MB_RADIUS_A"]) < 30.0)

    @pytest.mark.slow
    def test_mmer_svol_raises(self, basic_sample, registry):
        _seed(42)
        add_lipid_sphere(basic_sample, registry)
        params = _pm_params()
        params["MMER_SVOL"] = "volume.mrc"
        with pytest.raises(ValueError):
            basic_sample.add_set_mb_proteins(params, registry=registry)

    @pytest.mark.slow
    def test_code_without_membrane_block_raises(self, basic_sample, registry):
        _seed(42)
        add_lipid_sphere(basic_sample, registry)
        params = _pm_params(mmer_id="pdb_1bxn")
        with pytest.raises(ValueError):
            basic_sample.add_set_mb_proteins(params, registry=registry)


# ---------------------------------------------------------------------------
# PmGen.from_params: membrane-domain height by frame source
# ---------------------------------------------------------------------------


class TestMbZHeightByFrameSource:
    """The domain threshold always derives from ``half_thickness_A``.

    ``pdb_mb_5wek`` (OPM, half_thickness_A=16.5) and ``pdb_mb_5ide``
    (local_fit, half_thickness_A=15.0) are built from the
    same dummy density map; the OPM threshold is at least as high
    (voxel 11 vs 10-or-11 at v_size=10), so its ``mb_domain`` point
    set is never smaller.
    """

    def _domain_sum(self, code, registry):
        params = _pm_params(mmer_id=code)
        gen = PmGen.from_params(
            params, registry=registry, surf_dec=0.9, v_size=V_SIZE
        )
        arr = gen.surf.GetPointData().GetArray("mb_domain")
        return sum(arr.GetValue(i) for i in range(arr.GetNumberOfTuples()))

    def test_opm_domain_at_least_local_fit_domain(self, registry):
        opm_sum = self._domain_sum("pdb_mb_5wek", registry)
        local_fit_sum = self._domain_sum("pdb_mb_5ide", registry)
        assert opm_sum >= local_fit_sum

    def test_explicit_mb_z_height_wins(self, registry):
        params = _pm_params(mmer_id="pdb_mb_5wek")
        params["MB_Z_HEIGHT"] = 0
        gen = PmGen.from_params(
            params, registry=registry, surf_dec=0.9, v_size=V_SIZE
        )
        arr = gen.surf.GetPointData().GetArray("mb_domain")
        forced_sum = sum(
            arr.GetValue(i) for i in range(arr.GetNumberOfTuples())
        )
        assert forced_sum < self._domain_sum("pdb_mb_5wek", registry)
