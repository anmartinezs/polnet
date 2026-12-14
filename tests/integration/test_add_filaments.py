"""Integration tests for SyntheticSample.add_helicoidal_network."""

import random

import numpy as np
import pytest
from vtk.util.numpy_support import vtk_to_numpy

from polnet.sample.filaments.actin.ends.polarity import (
    ACT_END_STR,
    END_BARBED,
    END_POINTED,
    END_POINTED_ARP,
)
from polnet.sample.polymers.network import NET_TYPE_STR
from polnet.sample.sample import SyntheticSample
from polnet.templates import cache as template_cache
from polnet.templates.cache import footprint as _real_footprint
from tests.conftest import (
    ACTIN_PARAMS,
    MT_PARAMS,
    OFFSET,
    TINY_SHAPE,
    V_SIZE,
    add_lipid_sphere,
    assert_sample_invariants,
    lumen_sphere_blob,
    mt_dimer_blob,
)


def _seed(s=42):
    random.seed(s)
    np.random.seed(s)


# ---------------------------------------------------------------------------
# Microtubule network
# ---------------------------------------------------------------------------


@pytest.fixture(scope="class")
def mt_sample(registry):
    """One MT network, seed 42, shared by every read-only test below."""
    with pytest.MonkeyPatch.context() as mp:
        blob = mt_dimer_blob()
        mp.setattr(template_cache, "footprint", lambda *a, **k: blob)
        _seed(42)
        sample = SyntheticSample(
            shape=TINY_SHAPE, v_size=V_SIZE, offset=OFFSET
        )
        sample.add_helicoidal_network(dict(MT_PARAMS), registry=registry)
    return sample


class TestAddMTNetwork:
    def test_invariants_hold(self, mt_sample):
        assert len(mt_sample.motifs) > 0
        assert_sample_invariants(mt_sample)

    def test_registry_type_is_filament(self, mt_sample):
        motifs = mt_sample.motifs
        assert len(motifs) > 0
        registry = {e["label"]: e for e in mt_sample.label_registry}
        assert all(registry[l]["type"] == "filament" for l in motifs["label"])

    def test_registry_code_is_mt(self, mt_sample):
        motifs = mt_sample.motifs
        assert len(motifs) > 0
        registry = {e["label"]: e for e in mt_sample.label_registry}
        assert all(registry[l]["code"] == "mt" for l in motifs["label"])

    def test_skel_vtp_set(self, mt_sample):
        assert mt_sample._entity_id_counter > 1
        assert mt_sample.skel_vtp is not None

    def test_label_value_uses_microtubule_output_label(self, mt_sample):
        """VTP Type array uses OUTPUT_LABELS["microtubule"] (== 3).

        OUTPUT_LABELS is attached to the polydata's ``Type`` array via
        ``add_label_to_poly``, keyed by ``type_key`` -- distinct from
        the motif table's ``label``, the per-entity id.
        """
        expected = SyntheticSample.OUTPUT_LABELS["microtubule"]  # == 3
        pd = mt_sample.poly_vtp
        arr = pd.GetCellData().GetArray("Type") or pd.GetPointData().GetArray(
            "Type"
        )
        vals = set(vtk_to_numpy(arr).tolist())
        assert vals, "expected a non-empty Type array"
        assert vals == {expected}

    def test_output_labels_mt_decoration_is_7_and_lumen_8(self):
        assert SyntheticSample.OUTPUT_LABELS["mt_decoration"] == 7
        assert SyntheticSample.OUTPUT_LABELS["mt_lumen"] == 8


# ---------------------------------------------------------------------------
# Decorated microtubule network (MT_DECORATIONS)
# ---------------------------------------------------------------------------

MT_DECORATIONS_FULL = (
    {
        "code": "3j8y_kinesin",
        "site": "dimer",
        "prob": 1.0,
        "coverage": (1.0, 1.0),
        "run": (2, 20),
    },
    {
        "code": "3jar_eb3",
        "site": "vertex",
        "prob": 1.0,
        "coverage": (1.0, 1.0),
        "run": (2, 10),
        "gradient_A": 2000.0,
    },
)

_MT_DECORATION_CODES = {"3j8y_kinesin", "3jar_eb3"}


@pytest.fixture(scope="class")
def mt_dec_sample(registry):
    """One decorated MT network, seed 42: both shipped species at
    ``prob = 1.0`` and ``coverage = (1.0, 1.0)`` (every eligible
    site occupied), under the synthetic blob footprint."""
    with pytest.MonkeyPatch.context() as mp:
        blob = mt_dimer_blob()
        mp.setattr(template_cache, "footprint", lambda *a, **k: blob)
        _seed(42)
        sample = SyntheticSample(
            shape=TINY_SHAPE, v_size=V_SIZE, offset=OFFSET
        )
        params = dict(MT_PARAMS)
        params["MT_DECORATIONS"] = MT_DECORATIONS_FULL
        sample.add_helicoidal_network(params, registry=registry)
    return sample


class TestAddMTDecoratedNetwork:
    """End-to-end MT_DECORATIONS commit through
    add_helicoidal_network: the loop over units
    must split a decorated build's motif rows and label mask into
    one component per species (``mt`` plus one entry per decoration
    species), the same entity-id-ordering trap as the actin/arp23
    split above.
    """

    def test_registry_has_mt_and_a_decoration_code(self, mt_dec_sample):
        motifs = mt_dec_sample.motifs
        assert len(motifs) > 0
        registry = {e["label"]: e for e in mt_dec_sample.label_registry}
        codes = {registry[l]["code"] for l in motifs["label"]}
        assert "mt" in codes
        found = codes & _MT_DECORATION_CODES
        assert found, "expected at least one decoration species code"
        for entry in mt_dec_sample.label_registry:
            if entry["code"] in _MT_DECORATION_CODES:
                assert entry["template"] == entry["code"]

    def test_decoration_entries_carry_labels_distinct_from_mt(
        self, mt_dec_sample
    ):
        registry = mt_dec_sample.label_registry
        mt_labels = {e["label"] for e in registry if e["code"] == "mt"}
        dec_labels = {
            e["label"] for e in registry if e["code"] in _MT_DECORATION_CODES
        }
        assert mt_labels, "expected at least one mt registry entry"
        assert dec_labels, "expected at least one decoration entry"
        assert mt_labels.isdisjoint(dec_labels)

    def test_type_array_carries_mt_decoration_label(self, mt_dec_sample):
        expected = SyntheticSample.OUTPUT_LABELS["mt_decoration"]  # == 7
        pd = mt_dec_sample.poly_vtp
        arr = pd.GetCellData().GetArray("Type") or pd.GetPointData().GetArray(
            "Type"
        )
        vals = set(vtk_to_numpy(arr).tolist())
        assert expected in vals

    def test_mt_skeleton_line_count_unaffected_by_decorations(
        self, mt_dec_sample, mt_sample
    ):
        """The decoration pass runs strictly after MT placement and
        adds no skeleton lines of its own: an undecorated and
        a decorated build of the same seed/config place identical
        microtubules, so their skel_vtp line counts must match."""
        assert (
            mt_dec_sample.skel_vtp.GetNumberOfLines()
            == mt_sample.skel_vtp.GetNumberOfLines()
        )


# ---------------------------------------------------------------------------
# Luminal-particle microtubule network (MT_LUMEN)
# ---------------------------------------------------------------------------

MT_LUMEN_FULL = {
    "codes": ("pdb_1bxn", "pdb_3gl1"),
    "prob": 1.0,
    "density": (30.0, 30.0),
    "min_gap_A": 80.0,
}

_MT_LUMEN_CODES = {"pdb_1bxn", "pdb_3gl1"}


def _lumen_footprint(registry, code, v_size, cache_root=None):
    """Code-dependent footprint: ``pdb_*`` -> sphere, else -> MT blob.

    Same patch as the ``lumen_blob_footprint`` conftest fixture
    written out here so this module's
    class-scoped fixtures below can drive the monkeypatch themselves
    (pytest's built-in ``monkeypatch`` fixture is function-scoped and
    cannot be requested by a class-scoped one).
    """
    if code.startswith("pdb_"):
        return lumen_sphere_blob()
    return mt_dimer_blob()


@pytest.fixture(scope="class")
def mt_lumen_sample(registry):
    """One lumen MT network, seed 42: MT_PARAMS + MT_LUMEN at
    ``prob = 1.0`` and a high density, under the same code-dependent
    footprint patch as the ``lumen_blob_footprint`` conftest fixture
    (see ``_lumen_footprint`` above): a
    ``pdb_*`` code resolves to a small centred sphere small enough
    that the lumen radial inset lands it on the inner wall of the
    test lattice, rather than the single shared MT-dimer blob (too
    wide for the inset to ever place a particle, under any seed)."""
    with pytest.MonkeyPatch.context() as mp:
        mp.setattr(template_cache, "footprint", _lumen_footprint)
        _seed(42)
        sample = SyntheticSample(
            shape=TINY_SHAPE, v_size=V_SIZE, offset=OFFSET
        )
        params = dict(MT_PARAMS)
        params["MT_LUMEN"] = MT_LUMEN_FULL
        sample.add_helicoidal_network(params, registry=registry)
    return sample


class TestAddMTLumenNetwork:
    """End-to-end MT_LUMEN commit through add_helicoidal_network:
    same loop-over-units split as ``TestAddMTDecoratedNetwork``
    above, one component per lumen species."""

    def test_registry_has_a_lumen_code_with_matching_template(
        self, mt_lumen_sample
    ):
        motifs = mt_lumen_sample.motifs
        assert len(motifs) > 0
        registry = {e["label"]: e for e in mt_lumen_sample.label_registry}
        codes = {registry[l]["code"] for l in motifs["label"]}
        found = codes & _MT_LUMEN_CODES
        assert found, "expected at least one lumen species code"
        for entry in mt_lumen_sample.label_registry:
            if entry["code"] in _MT_LUMEN_CODES:
                assert entry["template"] == entry["code"]

    def test_lumen_entries_carry_labels_distinct_from_mt(
        self, mt_lumen_sample
    ):
        registry = mt_lumen_sample.label_registry
        mt_labels = {e["label"] for e in registry if e["code"] == "mt"}
        lumen_labels = {
            e["label"] for e in registry if e["code"] in _MT_LUMEN_CODES
        }
        assert mt_labels, "expected at least one mt registry entry"
        assert lumen_labels, "expected at least one lumen entry"
        assert mt_labels.isdisjoint(lumen_labels)

    def test_type_array_carries_mt_lumen_label(self, mt_lumen_sample):
        expected = SyntheticSample.OUTPUT_LABELS["mt_lumen"]  # == 8
        pd = mt_lumen_sample.poly_vtp
        arr = pd.GetCellData().GetArray("Type") or pd.GetPointData().GetArray(
            "Type"
        )
        vals = set(vtk_to_numpy(arr).tolist())
        assert expected in vals

    def test_mt_skeleton_line_count_unaffected_by_lumen(
        self, mt_lumen_sample, mt_sample
    ):
        """The lumen pass runs strictly after MT placement and adds
        no skeleton lines of its own: an undecorated and a
        lumen build of the same seed/config place identical
        microtubules, so their skel_vtp line counts must match."""
        assert (
            mt_lumen_sample.skel_vtp.GetNumberOfLines()
            == mt_sample.skel_vtp.GetNumberOfLines()
        )


# ---------------------------------------------------------------------------
# Actin network
# ---------------------------------------------------------------------------


@pytest.fixture(scope="class")
def actin_sample(registry):
    """One actin network (real footprint), seed 42, shared below."""
    _seed(42)
    sample = SyntheticSample(shape=TINY_SHAPE, v_size=V_SIZE, offset=OFFSET)
    sample.add_helicoidal_network(dict(ACTIN_PARAMS), registry=registry)
    return sample


class TestAddActinNetwork:
    def test_invariants_hold(self, actin_sample):
        assert len(actin_sample.motifs) > 0
        assert_sample_invariants(actin_sample)

    def test_registry_code_is_actin(self, actin_sample):
        motifs = actin_sample.motifs
        assert len(motifs) > 0
        # A branch also emits an "arp23" row for its Arp2/3 complex;
        # this test only pins that actin filaments themselves still
        # carry "actin" (dedicated Arp2/3 bookkeeping coverage is
        # elsewhere).
        registry = {e["label"]: e for e in actin_sample.label_registry}
        codes = {registry[l]["code"] for l in motifs["label"]}
        assert codes <= {"actin", "arp23"}
        assert "actin" in codes


# ---------------------------------------------------------------------------
# Actin + Arp2/3 branch junction
# ---------------------------------------------------------------------------


@pytest.fixture(scope="class")
def arp23_sample(registry):
    """One branching build, seed 0.

    ``A_BPROP`` is forced to 1.0 (rather than the ``ACTIN_PARAMS``
    default of 0.5): this class needs a branch -- and thus an arp23
    row -- to actually occur, not merely to be possible.
    """
    params = dict(ACTIN_PARAMS)
    params["A_BPROP"] = 1.0
    _seed(0)
    sample = SyntheticSample(shape=TINY_SHAPE, v_size=V_SIZE, offset=OFFSET)
    sample.add_helicoidal_network(params, registry=registry)
    return sample


class TestAddActinArp23Network:
    """End-to-end mixed-species commit through add_helicoidal_network.

    The unit suites (test_arp23_unit.py, test_arp23_junction.py)
    already cover the junction geometry; these tests exercise the
    config -> factory -> NetHelixFiberB -> stamp -> commit wiring, in
    particular the caller-side split of a branching
    build's motif rows and label mask into two separately-committed
    components (``actin``, ``arp23``), rather than letting the Arp2/3
    complex fold into the actin entity, or (the ordering trap) let it
    inherit the actin entity's own label because
    ``_collect_network_motifs`` read ``_entity_id_counter`` before
    the second ``_commit_component`` incremented it.
    """

    def test_registry_contains_arp23_code(self, arp23_sample):
        motifs = arp23_sample.motifs
        assert len(motifs) > 0
        registry = {e["label"]: e for e in arp23_sample.label_registry}
        codes = {registry[l]["code"] for l in motifs["label"]}
        assert {"actin", "arp23"} <= codes

    def test_arp23_rows_carry_a_different_entity_label(self, arp23_sample):
        """Pin the ordering trap: arp23 registry entries must
        carry a different entity label from the actin entries, not
        inherit the actin commit's label."""
        registry = arp23_sample.label_registry
        actin_labels = {e["label"] for e in registry if e["code"] == "actin"}
        arp_labels = {e["label"] for e in registry if e["code"] == "arp23"}
        assert actin_labels, "expected at least one actin registry entry"
        assert arp_labels, "expected at least one arp23 registry entry"
        assert actin_labels.isdisjoint(arp_labels)

    def test_output_labels_arp23_is_6(self):
        assert SyntheticSample.OUTPUT_LABELS["arp23"] == 6


# ---------------------------------------------------------------------------
# Cumulative MT + Actin
# ---------------------------------------------------------------------------


@pytest.fixture(scope="class")
def mt_then_actin_sample(registry):
    """MT under the synthetic blob footprint, then actin under the
    real, atom-rendered footprint (captured at import time, before
    any monkeypatch), on the same sample -- shared by the two
    read-only tests below.
    """
    with pytest.MonkeyPatch.context() as mp:
        blob = mt_dimer_blob()
        mp.setattr(template_cache, "footprint", lambda *a, **k: blob)
        _seed(42)
        sample = SyntheticSample(
            shape=TINY_SHAPE, v_size=V_SIZE, offset=OFFSET
        )
        sample.add_helicoidal_network(dict(MT_PARAMS), registry=registry)

        mp.setattr(template_cache, "footprint", _real_footprint)
        # Seed 0, not 99: with the real atom-rendered actin footprint
        # seed 99 does not survive placement in this tiny VOI.
        _seed(0)
        sample.add_helicoidal_network(dict(ACTIN_PARAMS), registry=registry)
    return sample


class TestMTThenActin:
    """MT is placed under the synthetic blob footprint (``mt_params``
    depends on ``blob_footprint``, a session-shared monkeypatch of
    ``template_cache.footprint``); actin needs its own real,
    atom-rendered footprint, so each build restores the real
    ``footprint`` function (captured at import time, before any
    monkeypatch) before the actin call.
    """

    @staticmethod
    def _add_actin(basic_sample, actin_params, registry, monkeypatch, seed):
        monkeypatch.setattr(template_cache, "footprint", _real_footprint)
        _seed(seed)
        basic_sample.add_helicoidal_network(actin_params, registry=registry)

    def test_registry_contains_both_codes(self, mt_then_actin_sample):
        motifs = mt_then_actin_sample.motifs
        assert len(motifs) > 0
        registry = {e["label"]: e for e in mt_then_actin_sample.label_registry}
        codes = {registry[l]["code"] for l in motifs["label"]}
        # actin_params has branching on, so a build may also emit
        # "arp23" rows for the Arp2/3 complex at each branch.
        assert codes <= {"mt", "actin", "arp23"}
        assert {"mt", "actin"} <= codes

    def test_invariants_hold_after_both(self, mt_then_actin_sample):
        assert len(mt_then_actin_sample.motifs) > 0
        assert_sample_invariants(mt_then_actin_sample)

    def test_entity_counter_can_advance_twice(
        self,
        basic_sample,
        mt_params,
        actin_params,
        registry,
        monkeypatch,
    ):
        # Reads the entity counter before, between and after the two
        # builds, so it keeps its own build rather than the shared
        # ``mt_then_actin_sample`` fixture.
        ctr_start = basic_sample._entity_id_counter
        _seed(42)
        basic_sample.add_helicoidal_network(mt_params, registry=registry)
        ctr_mid = basic_sample._entity_id_counter
        # Seed 0, not 99: see mt_then_actin_sample above.
        self._add_actin(basic_sample, actin_params, registry, monkeypatch, 0)
        ctr_end = basic_sample._entity_id_counter
        # Strict: both networks place at least one fiber at these seeds,
        # so the counter must advance on each call, not just hold steady.
        assert ctr_end > ctr_mid > ctr_start


# ---------------------------------------------------------------------------
# Mixed sample: membranes + MT + actin, merge_polys array preservation
# ---------------------------------------------------------------------------


@pytest.fixture(scope="class")
def membrane_mt_actin_sample(registry):
    """Membranes, then an MT network, then an actin network, seed 42.

    Guards the merge of components with different point arrays: skel_vtp
    accumulates
    a membrane component (no act_end/net_type arrays), an MT component
    (net_type only) and an actin component (net_type and act_end), so
    a naive vtkAppendPolyData-based merge would drop act_end and
    net_type as soon as a non-actin component merged in.
    """
    with pytest.MonkeyPatch.context() as mp:
        blob = mt_dimer_blob()
        mp.setattr(template_cache, "footprint", lambda *a, **k: blob)
        _seed(42)
        sample = SyntheticSample(
            shape=TINY_SHAPE, v_size=V_SIZE, offset=OFFSET
        )
        add_lipid_sphere(sample, registry)
        _seed(43)
        sample.add_helicoidal_network(dict(MT_PARAMS), registry=registry)
    _seed(44)
    sample.add_helicoidal_network(dict(ACTIN_PARAMS), registry=registry)
    return sample


class TestMixedSampleArraysPreserved:
    def test_act_end_array_exists(self, membrane_mt_actin_sample):
        pd = membrane_mt_actin_sample.skel_vtp.GetPointData()
        assert pd.GetArray(ACT_END_STR) is not None

    def test_act_end_barbed_and_pointed_counts_match_filament_count(
        self, membrane_mt_actin_sample
    ):
        """One barbed end per filament, and one pointed end (free or
        occupied by Arp2/3) per filament, so the two counts must be
        equal; the sample does not expose the underlying Network, so
        the filament count itself is not independently checked here.
        """
        arr = membrane_mt_actin_sample.skel_vtp.GetPointData().GetArray(
            ACT_END_STR
        )
        vals = vtk_to_numpy(arr)
        n_barbed = int(np.count_nonzero(vals == END_BARBED))
        n_pointed = int(np.count_nonzero(vals == END_POINTED)) + int(
            np.count_nonzero(vals == END_POINTED_ARP)
        )
        assert n_barbed == n_pointed > 0

    def test_non_actin_points_carry_the_merge_sentinel(
        self, membrane_mt_actin_sample
    ):
        arr = membrane_mt_actin_sample.skel_vtp.GetPointData().GetArray(
            ACT_END_STR
        )
        vals = vtk_to_numpy(arr)
        # Every point that is not a labelled actin end is either an
        # actin interior point (END_INTERIOR == 0, a real label) or a
        # non-actin (membrane/MT) point padded with the merge
        # sentinel (-1); no other value should appear.
        remaining = vals[
            (vals != END_BARBED)
            & (vals != END_POINTED)
            & (vals != END_POINTED_ARP)
        ]
        assert set(np.unique(remaining).tolist()) <= {0, -1}
        assert -1 in remaining

    def test_net_type_cell_array_exists(self, membrane_mt_actin_sample):
        cd = membrane_mt_actin_sample.skel_vtp.GetCellData()
        assert cd.GetArray(NET_TYPE_STR) is not None


# ---------------------------------------------------------------------------
# Error handling
# ---------------------------------------------------------------------------


class TestAddFilamentsErrors:
    def test_missing_flms_type_raises(self, basic_sample):
        with pytest.raises(KeyError):
            basic_sample.add_helicoidal_network({})

    def test_unknown_flms_type_raises(self, basic_sample):
        with pytest.raises(ValueError):
            basic_sample.add_helicoidal_network(
                {"FLMS_TYPE": "collagen", "HX_PMER_OCC": 0.1}
            )
