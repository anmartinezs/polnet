"""Unit tests for the MT ``.flms`` builder, via FlmsFactory.create."""

import pytest

from polnet.sample.filaments.flms_factory import FlmsFactory, UnitSpec
from polnet.sample.filaments.flms_gen import FlmsParamGen
from polnet.sample.filaments.mt import (
    LumenSpec,
    MTDimer,
    MTSamplingSpec,
    NetMT,
)
from polnet.sample.polymers import OverlapTolerance
from tests.conftest import V_SIZE

_DECORATIONS = (
    {
        "code": "3j8y_kinesin",
        "site": "dimer",
        "prob": 0.4,
        "coverage": (0.0, 0.8),
        "run": (2, 20),
    },
    {
        "code": "3jar_eb3",
        "site": "vertex",
        "prob": 0.3,
        "coverage": (0.0, 0.5),
        "run": (2, 10),
        "gradient_A": 2000.0,
    },
)

# ---------------------------------------------------------------------------
# MT dispatch
# ---------------------------------------------------------------------------


class TestFlmsFactoryDispatchMT:
    def test_create_mt_param_gen_is_flmsparamgen(self, mt_params, registry):
        _, param_gen, _, _ = FlmsFactory.create(
            "mt", mt_params, V_SIZE, occ=1.0, registry=registry
        )
        assert isinstance(param_gen, FlmsParamGen)

    def test_create_mt_network_cls_is_netmt(self, mt_params, registry):
        _, _, NetworkCls, _ = FlmsFactory.create(
            "mt", mt_params, V_SIZE, occ=1.0, registry=registry
        )
        assert NetworkCls is NetMT

    def test_create_mt_net_kwargs_has_dimer_and_spec(
        self, mt_params, registry
    ):
        units, _, _, net_kwargs = FlmsFactory.create(
            "mt", mt_params, V_SIZE, occ=1.0, registry=registry
        )
        assert isinstance(net_kwargs["dimer"], MTDimer)
        assert net_kwargs["dimer"] is units[0].unit
        assert isinstance(net_kwargs["sampling_spec"], MTSamplingSpec)
        assert "lattice_params" not in net_kwargs
        assert "n_dimers" not in net_kwargs

    def test_create_mt_sampling_spec_matches_scalar_config(
        self, mt_params, registry
    ):
        _, _, _, net_kwargs = FlmsFactory.create(
            "mt", mt_params, V_SIZE, occ=1.0, registry=registry
        )
        spec = net_kwargs["sampling_spec"]
        assert spec.n_pf == (mt_params["MT_N_PF"], mt_params["MT_N_PF"])
        assert spec.n_dimers == (
            mt_params["MT_N_DIMERS"],
            mt_params["MT_N_DIMERS"],
        )
        assert spec.mon_len == mt_params["MT_MON_LEN"]
        assert spec.mon_width == mt_params["MT_MON_WIDTH"]
        assert spec.curl_prob == 0.0

    def test_create_mt_sampling_spec_accepts_ranges(self, mt_params, registry):
        mt_params["MT_N_PF"] = (13, 14)
        mt_params["MT_N_DIMERS"] = (10, 20)
        _, _, _, net_kwargs = FlmsFactory.create(
            "mt", mt_params, V_SIZE, occ=1.0, registry=registry
        )
        spec = net_kwargs["sampling_spec"]
        assert spec.n_pf == (13, 14)
        assert spec.n_dimers == (10, 20)

    def test_create_mt_sampling_spec_picks_up_curl_keys(
        self, mt_params, registry
    ):
        mt_params["MT_CURL_PROB"] = 0.4
        mt_params["MT_CURL_FRACTION"] = (0.1, 0.3)
        mt_params["MT_CURL_KAPPA"] = (0.001, 0.003)
        mt_params["MT_CURL_RAMP_FRAC"] = (0.3, 0.6)
        _, _, _, net_kwargs = FlmsFactory.create(
            "mt", mt_params, V_SIZE, occ=1.0, registry=registry
        )
        spec = net_kwargs["sampling_spec"]
        assert spec.curl_prob == 0.4
        assert spec.curl_fraction == (0.1, 0.3)
        assert spec.curl_kappa == (0.001, 0.003)
        assert spec.curl_ramp_frac == (0.3, 0.6)

    def test_create_mt_jitter_defaults_to_d1_values(self, mt_params, registry):
        """Absent MT_JITTER_TRANS/MT_JITTER_ROT fall back to (0.5, 2.0)."""
        _, _, _, net_kwargs = FlmsFactory.create(
            "mt", mt_params, V_SIZE, occ=1.0, registry=registry
        )
        spec = net_kwargs["sampling_spec"]
        assert spec.jitter_trans == (0.5, 2.0)
        assert spec.jitter_rot == (0.5, 2.0)

    def test_create_mt_sampling_spec_picks_up_jitter_keys(
        self, mt_params, registry
    ):
        mt_params["MT_JITTER_TRANS"] = (1.0, 3.0)
        mt_params["MT_JITTER_ROT"] = (0.2, 1.5)
        _, _, _, net_kwargs = FlmsFactory.create(
            "mt", mt_params, V_SIZE, occ=1.0, registry=registry
        )
        spec = net_kwargs["sampling_spec"]
        assert spec.jitter_trans == (1.0, 3.0)
        assert spec.jitter_rot == (0.2, 1.5)

    def test_create_mt_rejects_negative_jitter_trans(
        self, mt_params, registry
    ):
        mt_params["MT_JITTER_TRANS"] = (-1.0, 2.0)
        with pytest.raises(ValueError, match="MT_JITTER_TRANS"):
            FlmsFactory.create(
                "mt", mt_params, V_SIZE, occ=1.0, registry=registry
            )

    def test_create_mt_rejects_negative_jitter_rot(self, mt_params, registry):
        mt_params["MT_JITTER_ROT"] = (-1.0, 2.0)
        with pytest.raises(ValueError, match="MT_JITTER_ROT"):
            FlmsFactory.create(
                "mt", mt_params, V_SIZE, occ=1.0, registry=registry
            )

    def test_create_mt_end_spread_and_holes_default_to_d3_values(
        self, mt_params, registry
    ):
        """Absent MT_END_SPREAD/MT_HOLE_RATE/MT_HOLE_SIZE fall back to
        their defaults."""
        _, _, _, net_kwargs = FlmsFactory.create(
            "mt", mt_params, V_SIZE, occ=1.0, registry=registry
        )
        spec = net_kwargs["sampling_spec"]
        assert spec.end_spread == (0, 4)
        assert spec.hole_rate == 1.0
        assert spec.hole_size == ((1, 2), (1, 3))

    def test_create_mt_sampling_spec_picks_up_end_spread_and_hole_keys(
        self, mt_params, registry
    ):
        mt_params["MT_END_SPREAD"] = (1, 3)
        mt_params["MT_HOLE_RATE"] = 2.5
        mt_params["MT_HOLE_SIZE"] = ((1, 4), (2, 5))
        _, _, _, net_kwargs = FlmsFactory.create(
            "mt", mt_params, V_SIZE, occ=1.0, registry=registry
        )
        spec = net_kwargs["sampling_spec"]
        assert spec.end_spread == (1, 3)
        assert spec.hole_rate == 2.5
        assert spec.hole_size == ((1, 4), (2, 5))

    def test_create_mt_rejects_negative_end_spread(self, mt_params, registry):
        mt_params["MT_END_SPREAD"] = (-1, 2)
        with pytest.raises(ValueError, match="MT_END_SPREAD"):
            FlmsFactory.create(
                "mt", mt_params, V_SIZE, occ=1.0, registry=registry
            )

    def test_create_mt_rejects_negative_hole_rate(self, mt_params, registry):
        mt_params["MT_HOLE_RATE"] = -0.5
        with pytest.raises(ValueError, match="MT_HOLE_RATE"):
            FlmsFactory.create(
                "mt", mt_params, V_SIZE, occ=1.0, registry=registry
            )

    def test_create_mt_rejects_zero_in_hole_size_n_pf_range(
        self, mt_params, registry
    ):
        mt_params["MT_HOLE_SIZE"] = ((0, 2), (1, 3))
        with pytest.raises(ValueError, match="MT_HOLE_SIZE"):
            FlmsFactory.create(
                "mt", mt_params, V_SIZE, occ=1.0, registry=registry
            )

    def test_create_mt_rejects_zero_in_hole_size_n_dimer_range(
        self, mt_params, registry
    ):
        mt_params["MT_HOLE_SIZE"] = ((1, 2), (0, 3))
        with pytest.raises(ValueError, match="MT_HOLE_SIZE"):
            FlmsFactory.create(
                "mt", mt_params, V_SIZE, occ=1.0, registry=registry
            )

    def test_create_mt_rejects_n_pf_below_range(self, mt_params, registry):
        mt_params["MT_N_PF"] = 10
        with pytest.raises(ValueError, match="n_pf"):
            FlmsFactory.create(
                "mt", mt_params, V_SIZE, occ=1.0, registry=registry
            )

    def test_create_mt_rejects_n_pf_above_range(self, mt_params, registry):
        mt_params["MT_N_PF"] = 17
        with pytest.raises(ValueError, match="n_pf"):
            FlmsFactory.create(
                "mt", mt_params, V_SIZE, occ=1.0, registry=registry
            )

    def test_create_mt_net_kwargs_has_occ(self, mt_params, registry):
        _, _, _, net_kwargs = FlmsFactory.create(
            "mt", mt_params, V_SIZE, occ=2.5, registry=registry
        )
        assert net_kwargs["occ"] == 2.5

    def test_create_mt_net_kwargs_has_over_tolerance_and_max_tries(
        self, mt_params, registry
    ):
        _, _, _, net_kwargs = FlmsFactory.create(
            "mt", mt_params, V_SIZE, occ=1.0, registry=registry
        )
        assert net_kwargs["over_tolerance"] == OverlapTolerance.uniform(
            mt_params["MT_OVER_TOL"]
        )
        assert net_kwargs["max_tries"] == mt_params["MT_MAX_TRIES"]

    def test_create_mt_net_kwargs_is_ctor_compatible(
        self, mt_params, registry
    ):
        """All MT net_kwargs are accepted by NetMT's constructor."""
        import numpy as np

        _, _, NetworkCls, net_kwargs = FlmsFactory.create(
            "mt", mt_params, V_SIZE, occ=1.0, registry=registry
        )
        voi = np.ones((60, 60, 60), dtype=bool)
        net = NetworkCls(voi=voi, v_size=V_SIZE, **net_kwargs)
        assert net is not None

    def test_create_mt_uses_mmer_iso_and_surf_dec(self, mt_params, registry):
        mt_params["MT_MMER_ISO"] = 0.2
        mt_params["MT_SURF_DEC"] = 0.5
        units, _, _, _ = FlmsFactory.create(
            "mt", mt_params, V_SIZE, occ=1.0, registry=registry
        )
        assert units[0].unit.mmer_iso == 0.2


# ---------------------------------------------------------------------------
# MT_DECORATIONS
# ---------------------------------------------------------------------------


class TestFlmsFactoryMTDecorations:
    def test_absent_decorations_gives_one_filament_unit(
        self, mt_params, registry
    ):
        units, _, _, net_kwargs = FlmsFactory.create(
            "mt", mt_params, V_SIZE, occ=1.0, registry=registry
        )
        assert len(units) == 1
        assert units[0].role == "filament"
        assert "decorations" not in net_kwargs

    def test_two_species_gives_three_units_with_expected_roles_and_codes(
        self, mt_params, registry
    ):
        mt_params["MT_DECORATIONS"] = _DECORATIONS
        units, _, _, net_kwargs = FlmsFactory.create(
            "mt", mt_params, V_SIZE, occ=1.0, registry=registry
        )
        assert [u.role for u in units] == [
            "filament",
            "decoration",
            "decoration",
        ]
        assert [u.code for u in units] == [
            mt_params["MT_DIMER_CODE"],
            "3j8y_kinesin",
            "3jar_eb3",
        ]
        assert all(isinstance(u, UnitSpec) for u in units)
        decorations = net_kwargs["decorations"]
        assert len(decorations) == 2
        for (spec, unit), u in zip(decorations, units[1:]):
            assert spec.code == u.code
            assert unit is u.unit

    def test_gradient_a_defaults_to_inf_and_reads_given_value(
        self, mt_params, registry
    ):
        mt_params["MT_DECORATIONS"] = _DECORATIONS
        _, _, _, net_kwargs = FlmsFactory.create(
            "mt", mt_params, V_SIZE, occ=1.0, registry=registry
        )
        specs = [spec for spec, _ in net_kwargs["decorations"]]
        assert specs[0].gradient_A == float("inf")
        assert specs[1].gradient_A == 2000.0

    def test_unknown_key_raises_value_error(self, mt_params, registry):
        mt_params["MT_DECORATIONS"] = (
            {
                "code": "3j8y_kinesin",
                "site": "dimer",
                "prob": 0.4,
                "coverage": (0.0, 0.8),
                "run": (2, 20),
                "bogus_key": 1,
            },
        )
        with pytest.raises(ValueError, match="bogus_key"):
            FlmsFactory.create(
                "mt", mt_params, V_SIZE, occ=1.0, registry=registry
            )

    def test_bad_site_raises_value_error(self, mt_params, registry):
        mt_params["MT_DECORATIONS"] = (
            {
                "code": "3j8y_kinesin",
                "site": "equator",
                "prob": 0.4,
                "coverage": (0.0, 0.8),
                "run": (2, 20),
            },
        )
        with pytest.raises(ValueError, match="dimer.*vertex"):
            FlmsFactory.create(
                "mt", mt_params, V_SIZE, occ=1.0, registry=registry
            )

    def test_coverage_above_one_raises_value_error(self, mt_params, registry):
        mt_params["MT_DECORATIONS"] = (
            {
                "code": "3j8y_kinesin",
                "site": "dimer",
                "prob": 0.4,
                "coverage": (0.0, 1.5),
                "run": (2, 20),
            },
        )
        with pytest.raises(ValueError, match="MT_DECORATIONS coverage"):
            FlmsFactory.create(
                "mt", mt_params, V_SIZE, occ=1.0, registry=registry
            )

    def test_coverage_below_zero_raises_value_error(self, mt_params, registry):
        mt_params["MT_DECORATIONS"] = (
            {
                "code": "3j8y_kinesin",
                "site": "dimer",
                "prob": 0.4,
                "coverage": (-0.1, 0.5),
                "run": (2, 20),
            },
        )
        with pytest.raises(ValueError, match="MT_DECORATIONS coverage"):
            FlmsFactory.create(
                "mt", mt_params, V_SIZE, occ=1.0, registry=registry
            )


# ---------------------------------------------------------------------------
# MT_LUMEN
# ---------------------------------------------------------------------------

_LUMEN = {
    "codes": ("pdb_1bxn", "pdb_3gl1"),
    "prob": 0.5,
    "density": (0.5, 4.0),
    "min_gap_A": 80.0,
}


class TestCreateMTLumen:
    def test_absent_lumen_gives_no_lumen_units_or_kwarg(
        self, mt_params, registry
    ):
        units, _, _, net_kwargs = FlmsFactory.create(
            "mt", mt_params, V_SIZE, occ=1.0, registry=registry
        )
        assert all(u.role != "lumen" for u in units)
        assert "lumen" not in net_kwargs

    def test_two_codes_gives_filament_and_lumen_units_in_order(
        self, mt_params, registry
    ):
        mt_params["MT_LUMEN"] = _LUMEN
        units, _, _, net_kwargs = FlmsFactory.create(
            "mt", mt_params, V_SIZE, occ=1.0, registry=registry
        )
        assert [u.role for u in units] == ["filament", "lumen", "lumen"]
        assert [u.code for u in units] == [
            mt_params["MT_DIMER_CODE"],
            "pdb_1bxn",
            "pdb_3gl1",
        ]
        spec, lumen_units = net_kwargs["lumen"]
        assert isinstance(spec, LumenSpec)
        assert spec.codes == ("pdb_1bxn", "pdb_3gl1")
        assert len(lumen_units) == 2
        assert [u.unit for u in units[1:]] == lumen_units

    def test_decorations_and_lumen_give_five_units_with_lumen_ids(
        self, mt_params, registry
    ):
        mt_params["MT_DECORATIONS"] = _DECORATIONS
        mt_params["MT_LUMEN"] = _LUMEN
        units, _, _, net_kwargs = FlmsFactory.create(
            "mt", mt_params, V_SIZE, occ=1.0, registry=registry
        )
        assert [u.role for u in units] == [
            "filament",
            "decoration",
            "decoration",
            "lumen",
            "lumen",
        ]
        # mmer_id of a unit is its index in the returned list:
        # the two lumen codes therefore stamp ids 3 and 4 (1 +
        # n_decorations + c).
        assert units.index(units[3]) == 3
        assert units.index(units[4]) == 4
        assert "decorations" in net_kwargs
        assert "lumen" in net_kwargs

    def test_unknown_key_raises_value_error(self, mt_params, registry):
        mt_params["MT_LUMEN"] = dict(_LUMEN, bogus_key=1)
        with pytest.raises(ValueError, match="bogus_key"):
            FlmsFactory.create(
                "mt", mt_params, V_SIZE, occ=1.0, registry=registry
            )

    def test_density_lo_above_hi_raises_value_error(self, mt_params, registry):
        mt_params["MT_LUMEN"] = dict(_LUMEN, density=(4.0, 0.5))
        with pytest.raises(ValueError, match="MT_LUMEN density"):
            FlmsFactory.create(
                "mt", mt_params, V_SIZE, occ=1.0, registry=registry
            )


# ---------------------------------------------------------------------------
# MT schema validation
# ---------------------------------------------------------------------------


class TestFlmsFactoryMTLegacySchema:
    def test_rejects_legacy_mt_rad(self, mt_params, registry):
        mt_params["MT_RAD"] = 100.5
        with pytest.raises(ValueError, match=r"1\.x MT schema"):
            FlmsFactory.create(
                "mt", mt_params, V_SIZE, occ=1.0, registry=registry
            )

    def test_rejects_legacy_mt_nunits(self, mt_params, registry):
        """MT_NUNITS is rejected, and the message names MT_N_PF as the
        number of protofilaments."""
        mt_params["MT_NUNITS"] = 13
        with pytest.raises(
            ValueError,
            match=r"1\.x MT schema.*MT_NUNITS: the number of "
            r"protofilaments is MT_N_PF",
        ):
            FlmsFactory.create(
                "mt", mt_params, V_SIZE, occ=1.0, registry=registry
            )

    def test_rejects_legacy_mt_st_hand(self, mt_params, registry):
        mt_params["MT_ST_HAND"] = -1
        with pytest.raises(ValueError, match=r"1\.x MT schema"):
            FlmsFactory.create(
                "mt", mt_params, V_SIZE, occ=1.0, registry=registry
            )

    def test_rejects_both_legacy_keys(self, mt_params, registry):
        mt_params["MT_RAD"] = 100.5
        mt_params["MT_NUNITS"] = 13
        with pytest.raises(ValueError, match=r"1\.x MT schema"):
            FlmsFactory.create(
                "mt", mt_params, V_SIZE, occ=1.0, registry=registry
            )

    def test_rejects_legacy_mt_dimer_mrc(self, mt_params, registry):
        """MT_DIMER_MRC is rejected: the dimer density comes from the
        template registry via MT_DIMER_CODE."""
        mt_params["MT_DIMER_MRC"] = "/mmers/dimer.mrc"
        with pytest.raises(ValueError, match=r"1\.x MT schema"):
            FlmsFactory.create(
                "mt", mt_params, V_SIZE, occ=1.0, registry=registry
            )

    def test_rejects_legacy_mt_pdb_to_local(self, mt_params, registry):
        """MT_PDB_TO_LOCAL is rejected: an orientation fix belongs in
        the local_frame of the template registry."""
        mt_params["MT_PDB_TO_LOCAL"] = (1.0, 0.0, 0.0, 0.0)
        with pytest.raises(ValueError, match=r"1\.x MT schema"):
            FlmsFactory.create(
                "mt", mt_params, V_SIZE, occ=1.0, registry=registry
            )

    def test_rejects_legacy_hx_den_cf_rg(self, mt_params, registry):
        """HX_DEN_CF_RG is rejected: the sample stage builds no density
        volume."""
        mt_params["HX_DEN_CF_RG"] = (0.3, 0.5)
        with pytest.raises(ValueError, match=r"1\.x MT schema"):
            FlmsFactory.create(
                "mt", mt_params, V_SIZE, occ=1.0, registry=registry
            )

    def test_rejects_legacy_mt_start(self, mt_params, registry):
        """MT_START is rejected: the start number is derived from
        MT_N_PF."""
        mt_params["MT_START"] = 3
        with pytest.raises(ValueError, match="MT_START"):
            FlmsFactory.create(
                "mt", mt_params, V_SIZE, occ=1.0, registry=registry
            )

    def test_rejects_legacy_mt_st_pitch(self, mt_params, registry):
        """MT_ST_PITCH is rejected: the pitch is derived from MT_N_PF
        and the dimer geometry by the lattice-closure rule."""
        mt_params["MT_ST_PITCH"] = 58000.0
        with pytest.raises(ValueError, match="MT_ST_PITCH"):
            FlmsFactory.create(
                "mt", mt_params, V_SIZE, occ=1.0, registry=registry
            )
