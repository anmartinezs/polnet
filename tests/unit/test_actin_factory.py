"""Unit tests for the actin ``.flms`` builder, via FlmsFactory.create."""

import pytest

from polnet.sample.filaments.actin import (
    ActinSubunit,
    Arp23Unit,
    HxParamGenBranched,
    NetHelixFiberB,
)
from polnet.sample.filaments.actin import rules
from polnet.sample.filaments.actin.rules import period_from_twist
from polnet.sample.filaments.flms_factory import FlmsFactory
from polnet.sample.polymers import OverlapTolerance
from tests.conftest import V_SIZE

# ---------------------------------------------------------------------------
# Actin dispatch
# ---------------------------------------------------------------------------


class TestFlmsFactoryDispatchActin:
    def test_create_actin_fiber_unit_is_actin_subunit(
        self, actin_params, registry
    ):
        """mmer_id 0 (subunit) indexes the returned UnitSpec list."""
        units, _, _, _ = FlmsFactory.create(
            "actin", actin_params, V_SIZE, occ=1.0, registry=registry
        )
        assert isinstance(units[0].unit, ActinSubunit)
        assert units[0].role == "filament"
        assert units[0].code == actin_params["ACT_MONOMER_CODE"]

    def test_create_actin_fiber_unit_arp_is_arp23unit(
        self, actin_params, registry
    ):
        """mmer_id 1 (Arp2/3 complex) indexes the returned UnitSpec
        list."""
        units, _, _, _ = FlmsFactory.create(
            "actin", actin_params, V_SIZE, occ=1.0, registry=registry
        )
        assert isinstance(units[1].unit, Arp23Unit)
        assert units[1].role == "arp23"
        assert units[1].code == actin_params["ACT_ARP_CODE"]

    def test_create_actin_param_gen_is_branched(self, actin_params, registry):
        _, param_gen, _, _ = FlmsFactory.create(
            "actin", actin_params, V_SIZE, occ=1.0, registry=registry
        )
        assert isinstance(param_gen, HxParamGenBranched)

    def test_create_actin_network_cls_is_nethelixfiberb(
        self, actin_params, registry
    ):
        _, _, NetworkCls, _ = FlmsFactory.create(
            "actin", actin_params, V_SIZE, occ=1.0, registry=registry
        )
        assert NetworkCls is NetHelixFiberB

    def test_create_actin_net_kwargs_has_b_prop(self, actin_params, registry):
        _, _, _, net_kwargs = FlmsFactory.create(
            "actin", actin_params, V_SIZE, occ=1.0, registry=registry
        )
        assert "b_prop" in net_kwargs
        assert net_kwargs["b_prop"] == actin_params["A_BPROP"]

    def test_create_actin_net_kwargs_has_max_p_branch(
        self, actin_params, registry
    ):
        _, _, _, net_kwargs = FlmsFactory.create(
            "actin", actin_params, V_SIZE, occ=1.0, registry=registry
        )
        assert "max_p_branch" in net_kwargs
        assert net_kwargs["max_p_branch"] == int(
            actin_params["A_MAX_P_BRANCH"]
        )

    def test_create_actin_net_kwargs_p_len_scale_defaults_to_zero(
        self, actin_params, registry
    ):
        """HX_P_LEN_SCALE is optional; absent, the persistence length
        is fixed at HX_MIN_P_LEN (no spread)."""
        assert "HX_P_LEN_SCALE" not in actin_params
        _, _, _, net_kwargs = FlmsFactory.create(
            "actin", actin_params, V_SIZE, occ=1.0, registry=registry
        )
        assert net_kwargs["p_len_scale"] == 0.0
        assert net_kwargs["min_p_len"] == actin_params["HX_MIN_P_LEN"]

    def test_create_actin_net_kwargs_reads_p_len_scale(
        self, actin_params, registry
    ):
        actin_params["HX_P_LEN_SCALE"] = 2.5e4
        _, _, _, net_kwargs = FlmsFactory.create(
            "actin", actin_params, V_SIZE, occ=1.0, registry=registry
        )
        assert net_kwargs["p_len_scale"] == 2.5e4

    def test_create_actin_net_kwargs_has_occ(self, actin_params, registry):
        _, _, _, net_kwargs = FlmsFactory.create(
            "actin", actin_params, V_SIZE, occ=7.5, registry=registry
        )
        assert net_kwargs["occ"] == 7.5

    def test_create_actin_net_kwargs_has_no_l_length(
        self, actin_params, registry
    ):
        """The worm-like-chain contour step is HX_MZ_LEN itself;
        there is no separate link-length kwarg."""
        _, _, _, net_kwargs = FlmsFactory.create(
            "actin", actin_params, V_SIZE, occ=1.0, registry=registry
        )
        assert "l_length" not in net_kwargs

    def test_create_actin_rejects_legacy_key(self, actin_params, registry):
        actin_params["HX_MMER_RAD"] = 25.0
        with pytest.raises(ValueError, match="1.x actin schema"):
            FlmsFactory.create(
                "actin",
                actin_params,
                V_SIZE,
                occ=1.0,
                registry=registry,
            )

    def test_create_actin_rejects_dimer_map_key(self, actin_params, registry):
        """ACT_DIMER_MRC is rejected: the tile is one subunit, so a
        dimer map would tile at half the correct rise."""
        actin_params["ACT_DIMER_MRC"] = "/mmers/dimer.mrc"
        with pytest.raises(ValueError, match="1.x actin schema"):
            FlmsFactory.create(
                "actin",
                actin_params,
                V_SIZE,
                occ=1.0,
                registry=registry,
            )

    @pytest.mark.parametrize(
        "key,value",
        [
            ("ACT_MONOMER_MRC", "/mmers/8f8p_monomer.mrc"),
            ("ACT_ARP_MRC", "/mmers/7tpt.mrc"),
        ],
    )
    def test_create_actin_rejects_legacy_mrc_keys(
        self, actin_params, registry, key, value
    ):
        """ACT_MONOMER_MRC / ACT_ARP_MRC are rejected: the density
        comes from the template registry via
        ACT_MONOMER_CODE / ACT_ARP_CODE."""
        actin_params[key] = value
        with pytest.raises(ValueError, match="1.x actin schema"):
            FlmsFactory.create(
                "actin",
                actin_params,
                V_SIZE,
                occ=1.0,
                registry=registry,
            )

    @pytest.mark.parametrize(
        "key,value", [("ACT_BR_ANGLE", 70.0), ("ACT_BR_OFFSET", 70.0)]
    )
    def test_create_actin_rejects_retired_branch_keys(
        self, actin_params, registry, key, value
    ):
        """ACT_BR_ANGLE / ACT_BR_OFFSET are rejected: both come from
        the 7TPT fit (arp23/geom.py) and are not configurable."""
        actin_params[key] = value
        with pytest.raises(ValueError, match="1.x actin schema"):
            FlmsFactory.create(
                "actin",
                actin_params,
                V_SIZE,
                occ=1.0,
                registry=registry,
            )

    def test_create_actin_rejects_pdb_to_local(self, actin_params, registry):
        """ACT_PDB_TO_LOCAL is rejected: an orientation fix belongs in
        the template registry's local_frame."""
        actin_params["ACT_PDB_TO_LOCAL"] = (1.0, 0.0, 0.0, 0.0)
        with pytest.raises(ValueError, match="1.x actin schema"):
            FlmsFactory.create(
                "actin",
                actin_params,
                V_SIZE,
                occ=1.0,
                registry=registry,
            )

    def test_create_actin_rejects_hx_den_cf_rg(self, actin_params, registry):
        """HX_DEN_CF_RG is rejected: the sample stage builds no density
        volume, so the key has no consumer."""
        actin_params["HX_DEN_CF_RG"] = (0.3, 0.5)
        with pytest.raises(ValueError, match="1.x actin schema"):
            FlmsFactory.create(
                "actin",
                actin_params,
                V_SIZE,
                occ=1.0,
                registry=registry,
            )

    def test_create_actin_rejects_br_angle_std(self, actin_params, registry):
        """ACT_BR_ANGLE_STD is rejected: the standard deviation of the
        Arp2/3 tilt is ACT_ARP_TILT_STD_DEG, and the message names it."""
        actin_params["ACT_BR_ANGLE_STD"] = 7.0
        with pytest.raises(ValueError, match="ACT_ARP_TILT_STD_DEG"):
            FlmsFactory.create(
                "actin",
                actin_params,
                V_SIZE,
                occ=1.0,
                registry=registry,
            )

    def test_create_actin_reads_arp_tilt_std_deg(self, actin_params, registry):
        actin_params["ACT_ARP_TILT_STD_DEG"] = 3.5
        _, _, _, net_kwargs = FlmsFactory.create(
            "actin",
            actin_params,
            V_SIZE,
            occ=1.0,
            registry=registry,
        )
        assert net_kwargs["arp_tilt_std_deg"] == 3.5

    def test_create_actin_net_kwargs_is_ctor_compatible(
        self, actin_params, registry
    ):
        """All actin net_kwargs are accepted by NetHelixFiberB's ctor."""
        import numpy as np

        _, _, NetworkCls, net_kwargs = FlmsFactory.create(
            "actin", actin_params, V_SIZE, occ=1.0, registry=registry
        )
        voi = np.ones((60, 60, 60), dtype=bool)
        net = NetworkCls(voi=voi, v_size=V_SIZE, **net_kwargs)
        assert net is not None


# ---------------------------------------------------------------------------
# Derived rules: ACT_TWIST_DEG -> hp_len, intra-overlap floor
# ---------------------------------------------------------------------------


class TestFlmsFactoryActinDerivedRules:
    def test_create_actin_rejects_hx_hp_len(self, actin_params, registry):
        """HX_HP_LEN is rejected: the axial period is derived from
        ACT_TWIST_DEG."""
        actin_params["HX_HP_LEN"] = 51.7
        with pytest.raises(ValueError, match="1.x actin schema"):
            FlmsFactory.create(
                "actin",
                actin_params,
                V_SIZE,
                occ=1.0,
                registry=registry,
            )

    def test_create_actin_net_kwargs_hp_len_is_derived(
        self, actin_params, registry
    ):
        _, _, _, net_kwargs = FlmsFactory.create(
            "actin", actin_params, V_SIZE, occ=1.0, registry=registry
        )
        expected = period_from_twist(
            actin_params["HX_MZ_LEN"], actin_params["ACT_TWIST_DEG"]
        )
        assert net_kwargs["hp_len"] == pytest.approx(expected)

    def test_create_actin_rejects_act_link_len(self, actin_params, registry):
        """ACT_LINK_LEN is rejected: the WLC contour step is HX_MZ_LEN
        itself, so a separate link length has no meaning."""
        actin_params["ACT_LINK_LEN"] = 15.3
        with pytest.raises(ValueError, match="1.x actin schema"):
            FlmsFactory.create(
                "actin",
                actin_params,
                V_SIZE,
                occ=1.0,
                registry=registry,
            )

    def test_create_actin_rejects_hx_mz_len_f(self, actin_params, registry):
        """HX_MZ_LEN_F is rejected: a WLC tangent walk has no use
        for a z-axis elevation factor."""
        actin_params["HX_MZ_LEN_F"] = 0.2
        with pytest.raises(ValueError, match="1.x actin schema"):
            FlmsFactory.create(
                "actin",
                actin_params,
                V_SIZE,
                occ=1.0,
                registry=registry,
            )

    def test_create_actin_rejects_hx_over_tol(self, actin_params, registry):
        """HX_OVER_TOL is rejected: the intra fraction is derived from
        the template, and the other two are ACT_OVER_TOL_INTER /
        ACT_OVER_TOL_VOI."""
        actin_params["HX_OVER_TOL"] = 0.25
        with pytest.raises(ValueError, match="1.x actin schema"):
            FlmsFactory.create(
                "actin",
                actin_params,
                V_SIZE,
                occ=1.0,
                registry=registry,
            )

    def test_create_actin_over_tolerance_is_an_overlap_tolerance(
        self, actin_params, registry
    ):
        # Defaults, absent ACT_OVER_TOL_INTER / ACT_OVER_TOL_VOI.
        del actin_params["ACT_OVER_TOL_INTER"]
        del actin_params["ACT_OVER_TOL_VOI"]
        units, _, _, net_kwargs = FlmsFactory.create(
            "actin", actin_params, V_SIZE, occ=1.0, registry=registry
        )
        tolerance = net_kwargs["over_tolerance"]
        assert isinstance(tolerance, OverlapTolerance)
        expected_floor = rules.intra_overlap_floor(
            units[0].unit.vtp,
            net_kwargs["mz_len"],
            net_kwargs["hp_len"],
        )
        assert tolerance.intra == pytest.approx(expected_floor)
        assert tolerance.inter == pytest.approx(0.0)
        assert tolerance.boundary == pytest.approx(0.0)

    def test_create_actin_over_tolerance_reads_inter_and_boundary_keys(
        self, actin_params, registry
    ):
        actin_params["ACT_OVER_TOL_INTER"] = 0.1
        actin_params["ACT_OVER_TOL_VOI"] = 0.2
        units, _, _, net_kwargs = FlmsFactory.create(
            "actin", actin_params, V_SIZE, occ=1.0, registry=registry
        )
        tolerance = net_kwargs["over_tolerance"]
        expected_floor = rules.intra_overlap_floor(
            units[0].unit.vtp,
            net_kwargs["mz_len"],
            net_kwargs["hp_len"],
        )
        assert tolerance.intra == pytest.approx(expected_floor)
        assert tolerance.inter == pytest.approx(0.1)
        assert tolerance.boundary == pytest.approx(0.2)
