"""Unit tests of the lipid packing (``sample/membranes/packing.py``).

The packing is the default and ``MB_LIPID_PACKING = off`` opts out.

What is pinned: the flag is on by default and the off path neither draws
nor records anything; the selection in context keeps the sites (count,
order, tail axes) and lowers the overlap; the relaxation keeps the count,
every phosphorus within its normal bound of ``d = +/-offset`` (exactly on
it when the bound is zero), every tilt within its bound, the record
identity ``positions == anchor + (template - P) @ R.T``, and lowers the
overlap further; the whole thing is a deterministic function of the seed
whatever the thread count (and ``swap_batch``); the compact pair list gives
the brute-force forces; the cap skips with a record; the ``.mbs`` keys
round-trip and bad values are refused.

The packed bits are **not** pinned against a stored reference: an
optimisation of the sweeps or of the pair list may change them. What is
pinned instead are the invariants of a packing with the default
parameters (overlap, tilt, D_PP, count), within tolerances set from their
spread over seeds, on two seeds and on two runs of one seed
(``test_default_packing_meets_its_invariants``).

The placements use the committed POPC ensemble on small spheres (r = 60
A at the 10 A VOI voxel, ~1500 lipids, with short schedules; r = 40 A,
~700 lipids, with a shorter one for the determinism of the default run;
r = 100 A, ~4000 lipids, with the default schedule for the invariants);
skipped cleanly when the ensemble is absent.

Default run and ``-m slow`` (no CI: the slow set runs by hand, before a
change to the packing is merged): the default run holds the determinism
on the r = 40 A sphere, the GPU backend's invariants on the r = 100 A
sphere (the full case, ~3 s a run) and every GPU parity test; the slow set
holds the same determinism on the r = 60 A sphere and the CPU backend's
invariants (three default-schedule CPU packings of the r = 100 A sphere,
~150 s). The invariants cannot shrink: their bounds are the r = 100 A
sphere's, and a smaller sphere packs worse (see ``INVARIANTS``).

The GPU backend (last section, skipped without warp-lang and a CUDA
device): kernel parity with the CPU pair forces and the candidate scores,
one iteration and one sweep against the CPU's, the selection in context
giving the CPU's records bit for bit (its dependency levels, its
fallbacks) and the invariants on the GPU.
"""

import logging
import sys

import numpy as np
import pytest
from scipy.spatial import cKDTree

from polnet.sample.membranes import lipids as lp
from polnet.sample.membranes import packing_gpu
from polnet.sample.membranes.field import ScalarField
from polnet.sample.membranes.lipid import DEFAULT_OFFSET_A, anchor, heavy_mask
from polnet.sample.membranes.lipids import packing_geometry
from polnet.sample.membranes.overlap import overlap_energy
from polnet.sample.membranes.packing import (
    BACKENDS,
    MBS_KEY,
    PackingParams,
    ensemble_arrays,
    geometry_stats,
    pair_forces,
    pose,
    relax_rigid,
    rotations_align,
)
from polnet.sample.membranes.placement import (
    BilayerPlacement,
    place_bilayer_on_field,
)
from polnet.sample.membranes.selection import candidate_rotations
from tests.conftest import POPC_ENSEMBLE_PDB as ENSEMBLE


def placement_geometry_stats(
    placement: BilayerPlacement,
    ensemble,
    field: ScalarField,
    offset_a: float = DEFAULT_OFFSET_A,
) -> dict:
    """Overlap, tilt and phosphorus-depth statistics of a placement.

    :func:`~polnet.sample.membranes.packing.geometry_stats` over both
    leaflets: the numbers the packing record carries (``before`` /
    ``after``), computable for any placement, packed or not.
    """
    local, axes = ensemble_arrays(
        (ensemble,) if hasattr(ensemble, "positions") else tuple(ensemble)
    )
    records = list(placement.outer) + list(placement.inner)
    if not records:
        return dict(n_lipids=0)
    anchors = np.array([record.anchor for record in records], dtype=np.float64)
    rotations = np.array(
        [record.rotation for record in records], dtype=np.float64
    )
    conformer = np.array(
        [record.conformer_index for record in records], dtype=np.int64
    )
    leaflet = np.concatenate(
        [
            np.zeros(len(placement.outer), dtype=np.int64),
            np.ones(len(placement.inner), dtype=np.int64),
        ]
    )
    return geometry_stats(
        local,
        axes,
        conformer,
        rotations,
        anchors,
        leaflet,
        packing_geometry(field, offset_a),
    )


OFFSET = 19.55
DEPTH = 15.133
AREA = 64.0
SHAPE = (40, 40, 40)
V_SIZE = 10.0
CENTRE = (200.0, 200.0, 200.0)
RADIUS = 60.0
SEED = [42, 1, 1]

#: Short schedule for the tests: two stages, fifteen iterations, two sweeps.
FAST = dict(
    n_candidates=10,
    rc_schedule=((4.0, 5), (3.0, 10)),
    swap_every=5,
    swap_start=5,
    swap_frac=0.2,
)


def _rng():
    return lp.lipid_rng(*SEED)


def _arrays(placement):
    records = list(placement.outer) + list(placement.inner)
    anchors = np.array([r.anchor for r in records])
    rotations = np.array([r.rotation for r in records])
    conformer = np.array([r.conformer_index for r in records])
    leaflet = np.array([0] * len(placement.outer) + [1] * len(placement.inner))
    return anchors, rotations, conformer, leaflet


@pytest.fixture(scope="module")
def field():
    return lp.quantise_field(
        lp.sphere_distance_field(CENTRE, RADIUS, SHAPE, V_SIZE)
    )


@pytest.fixture(scope="module")
def plain(popc_ensemble, field):
    return lp.place_lipids(
        field,
        popc_ensemble,
        offset_a=OFFSET,
        area_per_lipid_a2=AREA,
        sampling_depth_a=DEPTH,
        rng=_rng(),
    )


@pytest.fixture(scope="module")
def selected(popc_ensemble, field):
    """Return the selection in context only: a schedule of zero iterations."""
    params = PackingParams(
        n_candidates=10, rc_schedule=((3.0, 0),), swap_every=0
    )
    return lp.place_lipids(
        field,
        popc_ensemble,
        offset_a=OFFSET,
        area_per_lipid_a2=AREA,
        sampling_depth_a=DEPTH,
        rng=_rng(),
        packing=params,
    )


@pytest.fixture(scope="module")
def packed(popc_ensemble, field):
    return lp.place_lipids(
        field,
        popc_ensemble,
        offset_a=OFFSET,
        area_per_lipid_a2=AREA,
        sampling_depth_a=DEPTH,
        rng=_rng(),
        packing=PackingParams(**FAST),
    )


# --- the flag ---------------------------------------------------------------


def test_packing_is_on_by_default_and_the_off_path_records_nothing(plain):
    # on by default, with the default knobs and the backend resolved to one of
    # the two that run
    default = lp.packing_params({})
    assert default is not None and default.backend in BACKENDS
    assert default == PackingParams(backend=default.backend)
    assert (
        lp.packing_params({MBS_KEY: True})
        == lp.packing_params({MBS_KEY: "on"})
        == default
    )
    # ``off`` (in any of its spellings) is the comparison mode: no packing,
    # nothing recorded
    for off in (False, "false", "off", "OFF", "no", "0", 0):
        assert lp.packing_params({MBS_KEY: off}) is None
    with pytest.raises(ValueError, match="MB_LIPID_PACKING"):
        lp.packing_params({MBS_KEY: "maybe"})
    assert plain.packing is None
    entry = lp.lipid_registry_entry(
        label=1,
        code="popc",
        templates=["popc_c001"],
        d_max_a=25.5,
        d_max_apriori_a=25.4,
        envelope_a=25.5,
        n_components=1,
        placement=plain,
        n_rows=len(plain),
        n_dropped=0,
        geometry=lp.field_geometry(V_SIZE, SHAPE, None),
        params=dict(
            ensemble="e",
            offset_a=OFFSET,
            sampling_depth_a=DEPTH,
            area_per_lipid_a2=AREA,
        ),
        ensemble_path=ENSEMBLE,
        v_size=V_SIZE,
        seeds=SEED,
    )
    assert "packing" not in entry["lipid"]


def test_mbs_keys_round_trip_and_bad_values_are_refused():
    params = lp.packing_params(
        {
            MBS_KEY: True,
            "MB_LIPID_PACKING_K": 20,
            "MB_LIPID_PACKING_TILT_MAX_DEG": 10,
            "MB_LIPID_PACKING_SCHEDULE": ((3.5, 10), (3.0, 20)),
            "MB_LIPID_PACKING_NORMAL_A": 0,
            "MB_LIPID_PACKING_SWAP_EVERY": 0,
            "MB_LIPID_PACKING_SWAP_BATCH": 8,
            "MB_LIPID_PACKING_WORKERS": 2,
            "MB_LIPID_PACKING_BACKEND": "cpu",
        }
    )
    assert params == PackingParams(
        n_candidates=20,
        tilt_max_deg=10.0,
        rc_schedule=((3.5, 10), (3.0, 20)),
        normal_freedom_a=0.0,
        swap_every=0,
        swap_batch=8,
        workers=2,
    )
    assert (
        params.n_threads == 2
        and PackingParams().workers == -1
        and PackingParams().n_threads >= 1
    )
    assert params.n_iterations == 30
    assert PackingParams.from_record(params.to_record()) == params
    with pytest.raises(ValueError):
        lp.packing_params({MBS_KEY: True, "MB_LIPID_PACKING_BOGUS": 1})
    with pytest.raises(ValueError):
        PackingParams(n_candidates=0)
    with pytest.raises(ValueError):
        PackingParams(rc_schedule=())
    with pytest.raises(ValueError):
        PackingParams(tilt_max_deg=120.0)
    with pytest.raises(ValueError):
        PackingParams.from_record({"not_a_field": 1})
    for bad in (
        dict(swap_batch=0),
        dict(workers=0),
        dict(workers=-2),
        dict(backend="tpu"),
    ):
        with pytest.raises(ValueError):
            PackingParams(**bad)
    # the backend key: the dataclass is the CPU, the .mbs is ``auto`` (resolved
    # when read: the GPU when its probe answers, else the CPU), "gpu" / "cpu"
    # as the .mbs writes them (a bare word, any case)
    assert PackingParams().backend == "cpu"
    gpu = lp.packing_params({MBS_KEY: True, "MB_LIPID_PACKING_BACKEND": "GPU"})
    assert (
        gpu.backend == "gpu"
        and PackingParams.from_record(gpu.to_record()) == gpu
    )
    assert (
        lp.packing_params({"MB_LIPID_PACKING_BACKEND": " Cpu "}).backend
        == "cpu"
    )
    auto = lp.packing_params({"MB_LIPID_PACKING_BACKEND": "auto"})
    assert auto == lp.packing_params({}) and auto.backend in BACKENDS
    assert auto.backend == ("gpu" if packing_gpu.available() else "cpu")
    with pytest.raises(ValueError, match="MB_LIPID_PACKING_BACKEND"):
        lp.packing_params({"MB_LIPID_PACKING_BACKEND": "tpu"})
    with pytest.raises(ValueError):
        PackingParams(
            backend="auto"
        )  # the dataclass holds a resolved backend only


def test_rotations_align_covers_the_collinear_branches():
    a = np.array([[0.0, 0.0, 1.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]])
    b = np.array([[0.0, 0.0, 1.0], [0.0, 0.0, -1.0], [0.0, 1.0, 0.0]])
    rot = rotations_align(a, b)
    np.testing.assert_allclose(np.einsum("nij,nj->ni", rot, a), b, atol=1e-12)
    np.testing.assert_allclose(rot[0], np.eye(3), atol=1e-12)
    np.testing.assert_allclose(np.linalg.det(rot), 1.0, atol=1e-12)


# --- selection in context ---------------------------------------------------


def test_selection_keeps_the_sites_and_lowers_the_overlap(
    plain, selected, popc_ensemble, field
):
    assert len(selected.outer) == len(plain.outer) and len(
        selected.inner
    ) == len(plain.inner)
    assert selected.outer.n_skipped == plain.outer.n_skipped
    np.testing.assert_array_equal(selected.outer.anchors, plain.outer.anchors)
    np.testing.assert_array_equal(selected.inner.anchors, plain.inner.anchors)
    for a, b in zip(
        list(plain.outer) + list(plain.inner),
        list(selected.outer) + list(selected.inner),
    ):
        assert a.point_index == b.point_index
    before = placement_geometry_stats(plain, popc_ensemble, field, OFFSET)
    after = placement_geometry_stats(selected, popc_ensemble, field, OFFSET)
    assert 0.1 < before["overlap_lt_2A"] < 0.5
    assert after["overlap_lt_2A"] < 0.8 * before["overlap_lt_2A"]
    # no relaxation ran: the record says so and the axes are still on the
    # normal
    assert selected.packing["applied"] and selected.packing["iterations"] == 0
    assert after["tilt_max_deg"] < 1.0 and after["P_depth_max_dev_A"] < 0.5


# --- rigid-body relaxation --------------------------------------------------


def test_relaxation_keeps_the_count_and_respects_its_bounds(
    plain, packed, popc_ensemble, field
):
    assert len(packed.outer) == len(plain.outer) and len(packed.inner) == len(
        plain.inner
    )
    record = packed.packing
    assert (
        record["applied"]
        and record["iterations"] == 15
        and record["swap_sweeps"] == 2
    )
    stats = placement_geometry_stats(packed, popc_ensemble, field, OFFSET)
    assert stats["overlap_lt_2A"] < record["before"]["overlap_lt_2A"] < 0.5
    assert stats["tilt_max_deg"] <= PackingParams().tilt_max_deg + 1e-6
    assert (
        stats["P_depth_max_dev_A"] <= PackingParams().normal_freedom_a + 1e-6
    )
    # each leaflet's mean phosphorus depth is recentred on its level set: D_PP
    # intact
    for leaflet in (packed.outer, packed.inner):
        depth = np.abs(lp.field_values_at(field, leaflet.anchors))
        assert depth.mean() == pytest.approx(OFFSET, abs=2e-3)
        assert depth.std() > 0.05
    for key in ("overlap_lt_2A", "tilt_mean_deg", "P_depth_sd_A"):
        assert stats[key] == pytest.approx(record["after"][key])
    assert 0 < record["n_conformer_changes"] <= len(packed)
    assert record["energy"][1] < record["energy"][0]


def test_the_records_rebuild_from_rotation_anchor_and_conformer(
    packed, popc_ensemble
):
    for leaflet in (packed.outer, packed.inner):
        for rec in leaflet:
            template = popc_ensemble[rec.conformer_index]
            expected = (
                rec.anchor
                + (template.positions - anchor(template)) @ rec.rotation.T
            )
            np.testing.assert_allclose(
                rec.lipid.positions, expected, atol=1e-9
            )
            np.testing.assert_allclose(
                rec.lipid.positions[rec.lipid.head_index],
                rec.anchor,
                atol=1e-9,
            )
            assert rec.lipid.elements == template.elements
            assert 0 <= rec.conformer_index < len(popc_ensemble)
            np.testing.assert_allclose(
                rec.rotation @ rec.rotation.T, np.eye(3), atol=1e-9
            )


def test_the_rows_and_the_registry_entry_carry_the_packing(packed):
    bg_voi = np.ones(SHAPE, dtype=bool)
    motifs, n_dropped = lp.to_motifs(
        packed, label=1, bg_voi=bg_voi, v_size=V_SIZE
    )
    assert len(motifs) + n_dropped == len(packed)
    assert set(np.unique(motifs["polymer"]).tolist()) <= {0, 1}
    entry = lp.lipid_registry_entry(
        label=1,
        code="popc",
        templates=["popc_c001"],
        d_max_a=25.5,
        d_max_apriori_a=25.4,
        envelope_a=25.5,
        n_components=1,
        placement=packed,
        n_rows=len(motifs),
        n_dropped=n_dropped,
        geometry=lp.field_geometry(V_SIZE, SHAPE, None),
        params=dict(
            ensemble="e",
            offset_a=OFFSET,
            sampling_depth_a=DEPTH,
            area_per_lipid_a2=AREA,
        ),
        ensemble_path=ENSEMBLE,
        v_size=V_SIZE,
        seeds=SEED,
    )
    block = entry["lipid"]["packing"]
    assert (
        block["applied"]
        and block["params"] == PackingParams(**FAST).to_record()
    )
    # the construction knobs a run is reproduced with
    assert (
        block["params"]["swap_batch"] == 24
        and block["params"]["workers"] == -1
    )
    assert (
        block["backend_used"] == "cpu"
        and block["selection_backend_used"] == "cpu"
    )
    # the wall time stays out of the table (two runs of one seed write one
    # parquet)
    assert "wall_s" in packed.packing and "wall_s" not in block
    assert set(block["after"]) >= {
        "overlap_lt_2A",
        "overlap_lt_3A",
        "tilt_mean_deg",
        "tilt_p95_deg",
        "tilt_max_deg",
        "P_depth_sd_A",
        "P_depth_max_dev_A",
        "slide_median_A",
        "slide_max_A",
    }
    assert PackingParams.from_record(block["params"]) == PackingParams(**FAST)


def _assert_deterministic_whatever_the_threads_and_the_batch(
    packed, popc_ensemble, field, schedule
):
    """``packed`` again with one thread, and with another ``swap_batch``.

    ``packed`` ran ``schedule`` on every core; both runs give the same bits.
    """
    # same seed, one thread instead of every core, another swap_batch (which
    # only the GPU's batches scheme reads): the same bits
    for knobs in (dict(workers=1), dict(swap_batch=1)):
        again = lp.place_lipids(
            field,
            popc_ensemble,
            offset_a=OFFSET,
            area_per_lipid_a2=AREA,
            sampling_depth_a=DEPTH,
            rng=_rng(),
            packing=PackingParams(**schedule, **knobs),
        )
        for a, b in zip(_arrays(packed), _arrays(again)):
            np.testing.assert_array_equal(a, b)
        assert again.packing["after"] == packed.packing["after"]
    assert packed.packing["swap_scheme"] == "colouring"
    assert (
        packed.packing["after"]["overlap_lt_2A"]
        < packed.packing["before"]["overlap_lt_2A"]
    )
    assert (
        packed.packing["after"]["tilt_max_deg"]
        <= PackingParams().tilt_max_deg + 1e-6
    )


#: The determinism case of the default run: r = 40 A (591 + 115 lipids, ~37 000
#: heavy atoms, so the atom-wise thread ranges still split as on the r = 60 A
#: sphere; neither sphere reaches the 2 000 lipids that split the lipid-wise
#: ones) and two stages of three iterations with one swap sweep (FAST: two of
#: five and ten, two sweeps).
SMALL_RADIUS = 40.0
SHORT = dict(
    n_candidates=10,
    rc_schedule=((4.0, 3), (3.0, 3)),
    swap_every=3,
    swap_start=2,
    swap_frac=0.2,
)


@pytest.fixture(scope="module")
def small_field():
    return lp.quantise_field(
        lp.sphere_distance_field(CENTRE, SMALL_RADIUS, SHAPE, V_SIZE)
    )


@pytest.fixture(scope="module")
def small_packed(popc_ensemble, small_field):
    return lp.place_lipids(
        small_field,
        popc_ensemble,
        offset_a=OFFSET,
        area_per_lipid_a2=AREA,
        sampling_depth_a=DEPTH,
        rng=_rng(),
        packing=PackingParams(**SHORT),
    )


def test_packing_is_deterministic_on_a_small_sphere(
    small_packed, popc_ensemble, small_field
):
    # the case stays one the threads could change: the atom-wise ranges split,
    # a sweep swaps conformers
    from polnet.sample.membranes.overlap import _MIN_ROWS

    local, _ = ensemble_arrays(popc_ensemble)
    assert len(small_packed) * local.shape[1] >= 2 * _MIN_ROWS
    assert (
        small_packed.packing["swap_sweeps"] >= 1
        and small_packed.packing["n_conformer_changes"] > 0
    )
    _assert_deterministic_whatever_the_threads_and_the_batch(
        small_packed, popc_ensemble, small_field, SHORT
    )


@pytest.mark.slow
def test_packing_is_deterministic_whatever_the_threads_and_the_batch(
    packed, popc_ensemble, field
):
    # on-demand (no CI): run by hand before a change to the packing; the
    # default run holds the r = 40 A case
    _assert_deterministic_whatever_the_threads_and_the_batch(
        packed, popc_ensemble, field, FAST
    )


def test_the_candidate_scores_do_not_depend_on_the_threads():
    rng = np.random.default_rng(7)
    candidates = rng.uniform(0.0, 30.0, size=(64, 52, 3))
    neighbours = rng.uniform(0.0, 30.0, size=(4000, 3))
    one = overlap_energy(candidates, neighbours, 3.0, workers=1)
    every = overlap_energy(candidates, neighbours, 3.0, workers=-1)
    np.testing.assert_array_equal(one, every)
    assert one.min() >= 0.0 and one.max() > 0.0


def test_the_compact_pair_list_gives_the_brute_force_forces():
    rng = np.random.default_rng(3)
    n_lipids, n_atoms = 60, 6
    lipid_id = np.repeat(np.arange(n_lipids), n_atoms)
    flat = rng.uniform(0.0, 25.0, size=(n_lipids * n_atoms, 3))
    cutoff = 3.5
    forces, energy, hits = pair_forces(
        flat, lipid_id, cutoff, k=4
    )  # k = 4 forces the re-query path
    difference = flat[:, None, :] - flat[None, :, :]
    distance = np.linalg.norm(difference, axis=2)
    foreign = lipid_id[:, None] != lipid_id[None, :]
    close = foreign & (distance < cutoff)
    weight = np.where(
        close, (cutoff - distance) / np.where(close, distance, 1.0), 0.0
    )
    np.testing.assert_allclose(
        forces, np.einsum("ab,abj->aj", weight, difference), rtol=0, atol=1e-12
    )
    assert energy == pytest.approx(
        0.25 * float(((cutoff - distance[close]) ** 2).sum()), rel=1e-12
    )
    for c, fraction in hits.items():
        assert fraction == pytest.approx(
            float((foreign & (distance < c)).any(axis=1).mean()), abs=0
        )


def test_a_zero_normal_freedom_pins_the_phosphorus_on_its_level_set(
    popc_ensemble, field
):
    params = PackingParams(
        **{**FAST, "normal_freedom_a": 0.0, "swap_every": 0}
    )
    placement = lp.place_lipids(
        field,
        popc_ensemble,
        offset_a=OFFSET,
        area_per_lipid_a2=AREA,
        sampling_depth_a=DEPTH,
        rng=_rng(),
        packing=params,
    )
    anchors, _, _, _ = _arrays(placement)
    depth = lp.field_values_at(field, anchors)
    np.testing.assert_allclose(np.abs(depth), OFFSET, atol=1e-6)
    assert placement.packing["after"]["P_depth_max_dev_A"] < 1e-6


def test_a_zero_tilt_bound_keeps_the_axis_on_the_normal(popc_ensemble, field):
    params = PackingParams(**{**FAST, "tilt_max_deg": 0.0, "swap_every": 0})
    placement = lp.place_lipids(
        field,
        popc_ensemble,
        offset_a=OFFSET,
        area_per_lipid_a2=AREA,
        sampling_depth_a=DEPTH,
        rng=_rng(),
        packing=params,
    )
    # arccos near 1 resolves ~1e-8 rad: the clamp lands within 1e-4 deg of the
    # normal
    assert placement.packing["after"]["tilt_max_deg"] < 1e-4


def test_the_cap_leaves_the_membrane_as_placed_and_says_so(
    popc_ensemble, field
):
    params = PackingParams(**{**FAST, "max_lipids": 10})
    capped = lp.place_lipids(
        field,
        popc_ensemble,
        offset_a=OFFSET,
        area_per_lipid_a2=AREA,
        sampling_depth_a=DEPTH,
        rng=_rng(),
        packing=params,
    )
    unrelaxed = place_bilayer_on_field(
        field,
        popc_ensemble,
        offset=OFFSET,
        area_per_lipid_a2=AREA,
        sampling_depth_a=DEPTH,
        rng=_rng(),
        packing=params,
    )
    assert (
        capped.packing["applied"] is False
        and "MB_LIPID_PACKING_MAX_LIPIDS" in capped.packing["reason"]
    )
    for a, b in zip(_arrays(capped), _arrays(unrelaxed)):
        np.testing.assert_array_equal(a, b)


def test_a_gpu_backend_without_warp_falls_back_to_the_cpu_bits(
    packed, popc_ensemble, field, monkeypatch, caplog
):
    # ``import warp`` fails whatever is installed: the GPU backend is asked for
    # and cannot run
    monkeypatch.setitem(sys.modules, "warp", None)
    with caplog.at_level(logging.WARNING, logger="polnet"):
        run = lp.place_lipids(
            field,
            popc_ensemble,
            offset_a=OFFSET,
            area_per_lipid_a2=AREA,
            sampling_depth_a=DEPTH,
            rng=_rng(),
            packing=PackingParams(**FAST, backend="gpu"),
        )
    assert any(
        "GPU backend unavailable" in record.message
        for record in caplog.records
    )
    # one warning per leaflet's selection in context, one for the relaxation
    assert (
        sum(
            "Lipid selection in context" in record.message
            for record in caplog.records
        )
        == 2
    )
    assert (
        run.packing["params"]["backend"] == "gpu"
        and run.packing["backend_used"] == "cpu"
    )
    assert (
        packed.packing["params"]["backend"] == "cpu"
        and packed.packing["backend_used"] == "cpu"
    )
    assert run.outer.selection_backend == run.inner.selection_backend == "cpu"
    assert (
        run.packing["selection_backend_used"]
        == packed.packing["selection_backend_used"]
        == "cpu"
    )
    # the same bits as the CPU backend, record included
    for a, b in zip(_arrays(run), _arrays(packed)):
        np.testing.assert_array_equal(a, b)
    for mine, theirs in zip(
        list(run.outer) + list(run.inner),
        list(packed.outer) + list(packed.inner),
    ):
        np.testing.assert_array_equal(
            mine.lipid.positions, theirs.lipid.positions
        )
    assert {
        k: v for k, v in run.packing.items() if k not in ("params", "wall_s")
    } == {
        k: v
        for k, v in packed.packing.items()
        if k not in ("params", "wall_s")
    }


def test_geometry_stats_agree_between_the_adapter_and_the_engine(
    packed, popc_ensemble, field
):
    local, axes = ensemble_arrays(popc_ensemble)
    anchors, rotations, conformer, leaflet = _arrays(packed)
    direct = geometry_stats(
        local,
        axes,
        conformer,
        rotations,
        anchors,
        leaflet,
        lp.packing_geometry(field, OFFSET),
    )
    via_adapter = placement_geometry_stats(
        packed, popc_ensemble, field, OFFSET
    )
    assert direct == via_adapter


# --- invariants of the default packing ---------------------------------------

#: The invariants sphere: r = 100 A (~4000 lipids), the default parameters.
INVARIANT_RADIUS = 100.0
INVARIANT_SEEDS = ([42, 1, 1], [43, 1, 1])

#: ``(low, high)`` per statistic of the default packing on that sphere, from
#: its spread over seeds 42-46 (mean +/- sd, range): every bound at least
#: 4 sd outside the range seen. The sphere is more curved than one of
#: r = 200 A, so it packs a little worse than that one. The bounds are this
#: sphere's only: a smaller one packs worse still (seeds 42-46: r = 80 A out
#: of them on 3 seeds of 5 on the CPU and 2 on the GPU, seed 43 among them on
#: both; r = 90 A inside on the CPU but < 2 A up to 0.54 %, under 4 sd from
#: 0.56 %, and still ~41 s a packing; r = 70, 60 and 50 A out on every seed
#: on the GPU, < 2 A up to 1.1 %, < 3 A up to 26 %),
#: which is why the invariants run on the full sphere and the CPU's are slow.
INVARIANTS = {
    "overlap_lt_2A": (0.0, 0.0056),  # 0.475 +/- 0.016 %, 0.450-0.489 %
    "overlap_lt_3A": (0.20, 0.225),  # 21.21 +/- 0.22 %, 20.97-21.43 %
    "tilt_mean_deg": (8.9, 9.9),  # 9.37 +/- 0.08, 9.25-9.48
    "tilt_p95_deg": (
        18.4,
        19.9,
    ),  # 19.15 +/- 0.14, 18.96-19.34 (the bound is 20)
}
#: D_PP: each leaflet's mean phosphorus depth is recentred on its level set.
D_PP_TOL = 0.1


def _place_on(sphere, popc_ensemble, seed, packing):
    return lp.place_lipids(
        sphere,
        popc_ensemble,
        offset_a=OFFSET,
        area_per_lipid_a2=AREA,
        sampling_depth_a=DEPTH,
        rng=lp.lipid_rng(*seed),
        packing=packing,
    )


@pytest.fixture(scope="module")
def default_plain_runs(popc_ensemble):
    """Return the invariants sphere and the plain placements of its runs.

    Each run is a ``(seed, plain placement)`` pair. The runs are the packed
    ones: seed 42 twice, seed 43 once. The plain placements alone (~0.3 s
    each), so that the GPU tests, which pack on the device or read the seed
    42 placement only, do not wait for the CPU's default packings of
    ``default_runs`` (~50 s each).
    """
    sphere = lp.quantise_field(
        lp.sphere_distance_field(CENTRE, INVARIANT_RADIUS, SHAPE, V_SIZE)
    )
    runs = []
    for seed, repeats in zip(INVARIANT_SEEDS, (2, 1)):
        plain_run = _place_on(sphere, popc_ensemble, seed, None)
        runs += [(seed, plain_run)] * repeats
    return sphere, runs


@pytest.fixture(scope="module")
def default_runs(default_plain_runs, popc_ensemble):
    """Plain and default-packed placements of the invariants sphere.

    Seed 42 twice, seed 43 once.
    """
    sphere, plain_runs = default_plain_runs
    return sphere, [
        (
            seed,
            plain_run,
            _place_on(sphere, popc_ensemble, seed, PackingParams()),
        )
        for seed, plain_run in plain_runs
    ]


def _assert_default_invariants(sphere, runs, popc_ensemble, backend="cpu"):
    """Count, area, overlap, tilt, depth and D_PP of default-packed runs.

    Two runs of one seed give the same bits.
    """
    for seed, plain_run, packed_run in runs:
        record = packed_run.packing
        assert (
            record["applied"]
            and record["iterations"] == PackingParams().n_iterations
        )
        assert (
            record["backend_used"]
            == record["selection_backend_used"]
            == backend
        )
        assert record["n_conformer_changes"] > 0
        assert record["swap_scheme"] == "colouring"
        # count and area per lipid untouched
        assert (len(packed_run.outer), len(packed_run.inner)) == (
            len(plain_run.outer),
            len(plain_run.inner),
        )
        assert packed_run.outer_mesh_area_a2 == plain_run.outer_mesh_area_a2
        assert packed_run.inner_mesh_area_a2 == plain_run.inner_mesh_area_a2
        stats = placement_geometry_stats(
            packed_run, popc_ensemble, sphere, OFFSET
        )
        for key, (low, high) in INVARIANTS.items():
            assert low <= stats[key] <= high, (seed, key, stats[key])
        assert stats["tilt_max_deg"] <= PackingParams().tilt_max_deg + 1e-6
        assert (
            stats["P_depth_max_dev_A"]
            <= PackingParams().normal_freedom_a + 1e-6
        )
        d_pp = (
            np.abs(lp.field_values_at(sphere, packed_run.outer.anchors)).mean()
            + np.abs(
                lp.field_values_at(sphere, packed_run.inner.anchors)
            ).mean()
        )
        assert d_pp == pytest.approx(2 * OFFSET, abs=D_PP_TOL), seed
    # two runs of one seed: the same statistics (the same bits, at a fixed
    # swap_batch)
    (_, _, first), (_, _, second) = runs[0], runs[1]
    assert first.packing["after"] == second.packing["after"]
    for a, b in zip(_arrays(first), _arrays(second)):
        np.testing.assert_array_equal(a, b)


@pytest.mark.slow
def test_default_packing_meets_its_invariants(default_runs, popc_ensemble):
    # on-demand (no CI): run by hand before a change to the packing. The CPU
    # backend's three default packings take ~150 s and cannot shrink
    # (INVARIANTS); the default run holds the same invariants on the GPU
    # backend, at full size (test_the_gpu_backend_meets_the_packing_invariants,
    # skipped without a CUDA device)
    sphere, runs = default_runs
    _assert_default_invariants(sphere, runs, popc_ensemble)


# --- the GPU backend (skipped without warp-lang and a CUDA device) -----------


def _gpu_or_skip():
    """Return ``packing_gpu`` if the backend can run here, else skip."""
    pytest.importorskip("warp")
    reason = packing_gpu.unavailable_reason()
    if reason is not None:
        pytest.skip(f"GPU backend unavailable: {reason}")
    return packing_gpu


def test_the_gpu_pair_forces_agree_with_the_cpu_kernel(
    default_plain_runs, popc_ensemble
):
    # the plain placement of the invariants sphere (seed 42), posed as the
    # relaxation poses it
    packing_gpu = _gpu_or_skip()
    sphere, runs = default_plain_runs
    _, plain = runs[0]
    local, axes = ensemble_arrays(tuple(popc_ensemble))
    anchors, rotations, conformer, leaflet = _arrays(plain)
    n_lipids, n_heavy = len(anchors), local.shape[1]
    lipid_id = np.repeat(np.arange(n_lipids), n_heavy)
    posed = pose(local, conformer, rotations, anchors)
    engine = packing_gpu._Engine(
        local,
        axes,
        conformer,
        rotations,
        anchors,
        leaflet,
        packing_geometry(sphere, OFFSET),
    )
    engine.pose()
    for cutoff in (4.0, 3.0):
        forces_ref, energy_ref, fractions_ref = pair_forces(
            posed.reshape(-1, 3), lipid_id, cutoff, PackingParams().neighbours
        )
        energy, fractions = engine.forces(cutoff)
        force, torque = engine.force.numpy(), engine.torque.numpy()
        # energy to 1e-6, the overlap fractions to 4 decimals, the per-lipid
        # forces and torques to 0.5 % of the largest
        assert energy == pytest.approx(energy_ref, rel=1e-6)
        for c in (2.0, 3.0):
            assert abs(fractions[c] - fractions_ref[c]) <= 1e-4
        per_lipid = forces_ref.reshape(n_lipids, n_heavy, 3)
        force_ref = per_lipid.sum(axis=1)
        torque_ref = np.cross(posed - anchors[:, None, :], per_lipid).sum(
            axis=1
        )
        assert (
            np.abs(force - force_ref).max() <= 5e-3 * np.abs(force_ref).max()
        )
        assert (
            np.abs(torque - torque_ref).max()
            <= 5e-3 * np.abs(torque_ref).max()
        )


def test_a_gpu_iteration_matches_the_cpu_iteration(
    default_plain_runs, popc_ensemble
):
    # the whole pose update (slide, re-projection, transport, rotation, tilt
    # clamp, recentring) on the device, statement for statement the CPU's: on
    # the same forces it reproduces the CPU anchors to 1e-9 A; here the forces
    # are the device's own (float32 positions, 1e-5 relative), so after one and
    # after three iterations of the plain placement the anchors agree to 1e-4 A
    # and the rotations to 1e-5
    packing_gpu = _gpu_or_skip()
    sphere, runs = default_plain_runs
    _, plain = runs[0]
    local, axes = ensemble_arrays(tuple(popc_ensemble))
    anchors, rotations, conformer, leaflet = _arrays(plain)
    geom = packing_geometry(sphere, OFFSET)
    for n_iterations in (1, 3):
        params = PackingParams(
            rc_schedule=((4.0, n_iterations),), swap_every=0
        )
        rot_cpu, anc_cpu, conf_cpu, hist_cpu = relax_rigid(
            local, axes, conformer, rotations, anchors, leaflet, geom, params
        )
        rot_gpu, anc_gpu, conf_gpu, hist_gpu = packing_gpu.relax_rigid_gpu(
            local, axes, conformer, rotations, anchors, leaflet, geom, params
        )
        np.testing.assert_array_equal(conf_gpu, conf_cpu)
        assert np.abs(anc_gpu - anc_cpu).max() <= 1e-4
        assert np.abs(rot_gpu - rot_cpu).max() <= 1e-5
        for a, b in zip(hist_gpu, hist_cpu):
            assert a["energy"] == pytest.approx(b["energy"], rel=1e-6)
    # the statistics of the device state are the CPU's
    stats_gpu = packing_gpu.geometry_stats_gpu(
        local, axes, conf_gpu, rot_gpu, anc_gpu, leaflet, geom
    )
    stats_cpu = geometry_stats(
        local, axes, conf_gpu, rot_gpu, anc_gpu, leaflet, geom
    )
    assert set(stats_gpu) == set(stats_cpu)
    for key, value in stats_cpu.items():
        assert stats_gpu[key] == pytest.approx(value, rel=1e-4, abs=1e-5), key


def test_a_gpu_swap_sweep_agrees_with_the_cpu_sweep(
    plain, popc_ensemble, field
):
    # one sweep on the placed r = 60 A sphere, both batching schemes against
    # ``swap_sweep``: about the same number of swaps, most of the same
    # conformer choices, and an energy as low as the CPU's
    packing_gpu = _gpu_or_skip()
    from polnet.sample.membranes.packing import swap_sweep

    local, axes = ensemble_arrays(tuple(popc_ensemble))
    anchors, rotations, conformer, leaflet = _arrays(plain)
    geom = packing_geometry(field, OFFSET)
    params = PackingParams(**FAST)
    lipid_id = np.repeat(np.arange(len(anchors)), local.shape[1])

    def energy(conf, rot):
        return pair_forces(
            pose(local, conf, rot, anchors).reshape(-1, 3),
            lipid_id,
            4.0,
            params.neighbours,
        )[1]

    conf_cpu, rot_cpu, n_cpu = swap_sweep(
        local,
        axes,
        conformer.copy(),
        rotations.copy(),
        anchors.copy(),
        leaflet,
        geom,
        params,
        4.0,
    )
    assert n_cpu > 0
    for scheme in packing_gpu.SWAP_SCHEMES:
        engine = packing_gpu._Engine(
            local, axes, conformer, rotations, anchors, leaflet, geom
        )
        n_gpu = engine.sweep(params, 4.0, scheme)
        conf_gpu, rot_gpu, anchors_gpu = engine.download()
        np.testing.assert_array_equal(anchors_gpu, anchors)
        assert abs(n_gpu - n_cpu) <= 0.1 * n_cpu, (scheme, n_gpu, n_cpu)
        assert (conf_gpu == conf_cpu).mean() >= 0.9, scheme
        assert (
            energy(conf_gpu, rot_gpu)
            <= 1.02 * energy(conf_cpu, rot_cpu)
            < energy(conformer, rotations)
        ), scheme


def test_the_gpu_dependency_levels_order_the_sites_as_the_cpu_sequence_does(
    plain, popc_ensemble
):
    """Levels: every earlier neighbour sits strictly below.

    Every earlier neighbour within the context radius sits strictly below,
    and exactly one below the highest.
    """
    packing_gpu = _gpu_or_skip()
    local, axes = ensemble_arrays(popc_ensemble)
    sites = plain.outer.anchors
    n = len(sites)
    tails = np.array(
        [r.rotation @ axes[r.conformer_index] for r in plain.outer]
    )
    engine = packing_gpu._SelectionEngine(
        local,
        axes,
        sites,
        tails,
        np.zeros((n, 1), dtype=np.int64),
        np.zeros((n, 1)),
        PackingParams().context_radius_a,
        PackingParams().score_cutoff_a,
    )
    level = engine.levels()
    pairs = cKDTree(sites).query_pairs(
        PackingParams().context_radius_a, output_type="ndarray"
    )  # earlier, later
    assert len(pairs) > 10 * n
    assert (level[pairs[:, 1]] > level[pairs[:, 0]]).all()
    expected = np.zeros(n, dtype=np.int64)
    np.maximum.at(expected, pairs[:, 1], level[pairs[:, 0]] + 1)
    np.testing.assert_array_equal(level, expected)
    # a few hundred levels at most for the sampler's (spatially random) order:
    # the wavefront is shallow; the in-place Jacobi steps converge within
    # depth + 1 passes (a neighbour read mid-pass may be ahead already)
    assert (
        20 < level.max() + 1 < 400
        and 1 <= engine.level_iterations <= level.max() + 1
    )
    # the fixed point is unique: a second engine computes the same levels
    again = packing_gpu._SelectionEngine(
        local,
        axes,
        sites,
        tails,
        np.zeros((n, 1), dtype=np.int64),
        np.zeros((n, 1)),
        PackingParams().context_radius_a,
        PackingParams().score_cutoff_a,
    )
    np.testing.assert_array_equal(again.levels(), level)


def test_the_gpu_context_scores_agree_with_the_cpu_kernel(
    plain, popc_ensemble
):
    """Every candidate's energy on the device is ``overlap_energy``'s.

    Against the CPU's context (8 nearest, cut-off).
    """
    packing_gpu = _gpu_or_skip()
    local, axes = ensemble_arrays(popc_ensemble)
    params = PackingParams()
    radius, cutoff = params.context_radius_a, params.score_cutoff_a
    rng = np.random.default_rng(5)
    n_candidates = 6
    inner, outer = list(plain.inner), list(plain.outer)
    sites = plain.inner.anchors
    n = len(sites)
    tails = np.array([r.rotation @ axes[r.conformer_index] for r in inner])
    choices = rng.integers(0, len(popc_ensemble), size=(n, n_candidates))
    azimuths = rng.uniform(0.0, 2.0 * np.pi, size=(n, n_candidates))
    other_anchors = plain.outer.anchors
    other_xyz = np.stack(
        [r.lipid.positions[heavy_mask(r.lipid.elements)] for r in outer]
    )
    engine = packing_gpu._SelectionEngine(
        local,
        axes,
        sites,
        tails,
        choices,
        azimuths,
        radius,
        cutoff,
        other_anchors,
        other_xyz,
    )
    chosen = rng.integers(0, n_candidates, size=n)
    # the given state to score against: candidate chosen[i] at every site i
    wp, device = engine.wp, engine.device
    engine._apply(
        wp.array(np.arange(n, dtype=np.int32), dtype=int, device=device),
        wp.array(chosen.astype(np.int32), dtype=int, device=device),
    )
    probe = np.sort(rng.choice(n, size=48, replace=False))
    gpu = engine.scores(probe)
    # the CPU: the inner leaflet at its chosen candidates, the outer as placed,
    # every other lipid within the radius
    conformer = choices[np.arange(n), chosen]
    rotations = np.stack(
        [
            candidate_rotations(
                axes[[conformer[i]]], tails[i], [azimuths[i, chosen[i]]]
            )[0]
            for i in range(n)
        ]
    )
    own_xyz = pose(local, conformer, rotations, sites)
    own_tree, other_tree = cKDTree(sites), cKDTree(other_anchors)
    n_capped = n_atoms = 0
    for row, i in enumerate(probe):
        own = np.array(
            [j for j in own_tree.query_ball_point(sites[i], radius) if j != i],
            dtype=np.int64,
        )
        others = np.asarray(
            other_tree.query_ball_point(sites[i], radius), dtype=np.int64
        )
        neighbours = np.concatenate(
            [own_xyz[own].reshape(-1, 3), other_xyz[others].reshape(-1, 3)]
        )
        candidates = pose(
            local,
            choices[i],
            candidate_rotations(axes[choices[i]], tails[i], azimuths[i]),
            np.broadcast_to(sites[i], (n_candidates, 3)),
        )
        energies = overlap_energy(candidates, neighbours, cutoff)
        assert energies.max() > 0.0
        np.testing.assert_allclose(gpu[row], energies, rtol=1e-6, atol=1e-9)
        assert int(np.argmin(gpu[row])) == int(np.argmin(energies))
        counts = np.array(
            [
                len(c)
                for c in cKDTree(neighbours).query_ball_point(
                    candidates.reshape(-1, 3), cutoff
                )
            ]
        )
        n_capped += int((counts > 8).sum())
        n_atoms += len(counts)
    # the 8-nearest cap of overlap_energy binds on this unpacked context: the
    # kernel reproduces it, not the exact energy
    assert n_capped > 0


def test_the_gpu_selection_in_context_gives_the_cpu_records(
    popc_ensemble, field
):
    """Same seed, backend gpu: the same choices as the CPU.

    Every site's conformer and azimuth are the CPU's and the records bit
    for bit.
    """
    _gpu_or_skip()
    kw = dict(offset=OFFSET, area_per_lipid_a2=AREA, sampling_depth_a=DEPTH)
    cpu_rng, gpu_rng = _rng(), _rng()
    cpu = place_bilayer_on_field(
        field, popc_ensemble, rng=cpu_rng, packing=PackingParams(**FAST), **kw
    )
    gpu = place_bilayer_on_field(
        field,
        popc_ensemble,
        rng=gpu_rng,
        packing=PackingParams(**FAST, backend="gpu"),
        **kw,
    )
    assert cpu.outer.selection_backend == cpu.inner.selection_backend == "cpu"
    assert gpu.outer.selection_backend == gpu.inner.selection_backend == "gpu"
    assert (len(gpu.outer), len(gpu.inner)) == (
        len(cpu.outer),
        len(cpu.inner),
    ) and len(cpu) > 1000
    for mine, theirs in zip(
        list(gpu.outer) + list(gpu.inner), list(cpu.outer) + list(cpu.inner)
    ):
        assert (mine.conformer_index, mine.azimuth, mine.point_index) == (
            theirs.conformer_index,
            theirs.azimuth,
            theirs.point_index,
        )
        np.testing.assert_array_equal(mine.anchor, theirs.anchor)
        np.testing.assert_array_equal(mine.rotation, theirs.rotation)
        np.testing.assert_array_equal(
            mine.lipid.positions, theirs.lipid.positions
        )
    # the azimuth stream was consumed exactly as the CPU consumed it
    assert gpu_rng.bit_generator.state == cpu_rng.bit_generator.state


def test_a_failing_gpu_selection_falls_back_to_the_cpu_bits(
    popc_ensemble, field, monkeypatch, caplog
):
    packing_gpu = _gpu_or_skip()
    kw = dict(offset=OFFSET, area_per_lipid_a2=AREA, sampling_depth_a=DEPTH)
    cpu = place_bilayer_on_field(
        field, popc_ensemble, rng=_rng(), packing=PackingParams(**FAST), **kw
    )

    def boom(self):
        raise RuntimeError("out of device memory (simulated)")

    monkeypatch.setattr(packing_gpu._SelectionEngine, "run", boom)
    with caplog.at_level(logging.WARNING, logger="polnet"):
        run = place_bilayer_on_field(
            field,
            popc_ensemble,
            rng=_rng(),
            packing=PackingParams(**FAST, backend="gpu"),
            **kw,
        )
    assert (
        sum(
            "GPU backend failed" in record.message for record in caplog.records
        )
        == 2
    )
    assert run.outer.selection_backend == run.inner.selection_backend == "cpu"
    for mine, theirs in zip(
        list(run.outer) + list(run.inner), list(cpu.outer) + list(cpu.inner)
    ):
        assert (mine.conformer_index, mine.azimuth) == (
            theirs.conformer_index,
            theirs.azimuth,
        )
        np.testing.assert_array_equal(
            mine.lipid.positions, theirs.lipid.positions
        )


@pytest.fixture(scope="module")
def gpu_default_runs(default_plain_runs, popc_ensemble):
    """Pack the invariants sphere on the GPU: seed 42 twice, seed 43 once.

    The plain runs are those of ``default_plain_runs``.
    """
    _gpu_or_skip()
    sphere, runs = default_plain_runs
    gpu_runs = []
    for seed, plain_run in runs:
        packed = lp.place_lipids(
            sphere,
            popc_ensemble,
            offset_a=OFFSET,
            area_per_lipid_a2=AREA,
            sampling_depth_a=DEPTH,
            rng=lp.lipid_rng(*seed),
            packing=PackingParams(backend="gpu"),
        )
        gpu_runs.append((seed, plain_run, packed))
    return sphere, gpu_runs


def test_the_gpu_backend_meets_the_packing_invariants(
    gpu_default_runs, popc_ensemble
):
    sphere, runs = gpu_default_runs
    _assert_default_invariants(sphere, runs, popc_ensemble, backend="gpu")
