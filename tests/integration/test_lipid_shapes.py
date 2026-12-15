"""End-to-end test of atomistic lipid membranes on polnet's real shapes.

Runs the mesh signed-distance path on the
``ellipsoid`` and ``toroid`` generators with fixed geometry keys, small
VOIs, through ``SynthTomo`` (sample + save) and a CPU render. Invariants
checked per shape: rows on both leaflets with the leaflet from the sign
of the field; anchors at ``|d| = offset`` against the **analytic**
distance (at the small-radius tolerances of this VOI); leaflet count
ratio against the analytic parallel-surface areas; the band ``.mrc``
reproduces the placement field; labels are the band and the band is
one component. Needs the registered
``popc_c001..popc_c200`` templates; skipped otherwise.
"""

import random
import json
from pathlib import Path

import numpy as np
import pytest

from scipy.ndimage import label as nd_label

from polnet.motifs import sidecar as motif_sidecar
from polnet.motifs import table as motif_table
from polnet.render import RenderConfig, render_tomogram
from polnet.render.density import band_distance
from polnet.sample.membranes import lipids as lp
from polnet.tomogram import SynthTomo
from polnet.utils import lio
from tests.conftest import POPC_LIPID_KEYS as LIPID_KEYS, REPO_ROOT
from tests.unit.parallel_areas import parallel_area

V_SIZE = 10.0
OFFSET = [4, 4, 4]
# Slack of the per-lipid depth bound against the sampled field, in A (see
# test_rows_leaflets_and_geometry).
FIELD_EPS_A = 1e-3
CASES = {
    "ellipsoid": dict(
        shape=[36, 36, 36],
        mbs={
            "MB_TYPE": "ellipsoid",
            "MB_THICK_RG": (30.0, 30.0),
            "MB_MIN_AXIS": 45.0,
            "MB_MAX_ECC": 0.95,
            "MB_CENTER_A": (180.0, 180.0, 180.0),
            "MB_AXES_A": (120.0, 90.0, 70.0),
            "MB_ROT_Q": (0.8, 0.3, -0.4, 0.2),
            **LIPID_KEYS,
        },
    ),
    "toroid": dict(
        shape=[40, 40, 40],
        mbs={
            "MB_TYPE": "toroid",
            "MB_THICK_RG": (30.0, 30.0),
            "MB_MIN_RAD": 45.0,
            "MB_CENTER_A": (200.0, 200.0, 200.0),
            "MB_RADII_A": (100.0, 55.0),
            "MB_ROT_Q": (0.6, -0.5, 0.3, 0.55),
            **LIPID_KEYS,
        },
    ),
}


def _write_config(path: Path, params: dict) -> None:
    with open(path, "w", encoding="utf-8") as fh:
        for key, value in params.items():
            fh.write(f"{key} = {value!r}\n")


@pytest.fixture(scope="module", params=sorted(CASES))
def shape_run(request, tmp_path_factory, registry):
    if "popc_c001" not in registry:
        pytest.skip("lipid conformer templates not registered")
    if not (REPO_ROOT / "data" / LIPID_KEYS["MB_LIPID_ENSEMBLE"]).is_file():
        pytest.skip("POPC ensemble PDB not present")
    case = CASES[request.param]
    tmp_path = tmp_path_factory.mktemp(f"lipid_{request.param}")
    data_path = tmp_path / "data"
    (data_path / "in_mbs").mkdir(parents=True)
    (data_path / "templates").symlink_to(REPO_ROOT / "data" / "templates")
    _write_config(data_path / "in_mbs" / "lipid.mbs", case["mbs"])
    random.seed(1)
    np.random.seed(1)
    tomo_dir = tmp_path / "Tomo001"
    tomo = SynthTomo(
        index=1,
        mbs_file_list=["in_mbs/lipid.mbs"],
        flms_file_list=[],
        pns_file_list=[],
        pms_file_list=[],
        data_path=data_path,
        tomo_dir=tomo_dir,
        shape=list(case["shape"]),
        v_size=V_SIZE,
        offset=list(OFFSET),
        registry=registry,
        seed=1,
    )
    tomo.generate_sample()
    tomo.save()
    motifs, label_registry = motif_table.read_parquet(
        tomo_dir / "tomo_001_motifs.parquet"
    )
    sidecar = motif_sidecar.read_sidecar(tomo_dir / "tomo_001_sidecar.json")
    return dict(
        name=request.param,
        case=case,
        tomo_dir=tomo_dir,
        motifs=motifs,
        entry=label_registry[0],
        sidecar=sidecar,
        registry=registry,
    )


def test_rows_leaflets_and_geometry(shape_run):
    from polnet.sample.membranes.packing import PackingParams

    motifs, entry = shape_run["motifs"], shape_run["entry"]
    geometry = entry["lipid"]["geometry"]
    assert entry["kind"] == motif_table.KIND_LIPID
    assert (
        geometry["type"] == "field"
        and geometry["shape"]["type"] == shape_run["name"]
    )
    assert len(motifs) > 500 and set(motifs["polymer"].tolist()) == {0, 1}
    field = lp.field_from_xyz(
        lio.load_mrc(shape_run["tomo_dir"] / geometry["field"]), V_SIZE
    )
    xyz = np.stack([motifs["x"], motifs["y"], motifs["z"]], 1).astype(
        np.float64
    )
    d_field = lp.field_values_at(field, xyz)
    assert np.array_equal(motifs["polymer"], np.where(d_field > 0, 0, 1))
    # anchors against the analytic distance of the recorded geometry: D_PP and
    # the per-lipid deviation, at this VOI's small curvature radii
    d = lp.analytic_signed_distance(geometry["shape"], xyz)
    outer, inner = motifs["polymer"] == 0, motifs["polymer"] == 1
    assert np.all(d[outer] > 0) and np.all(d[inner] < 0)
    d_pp = np.abs(d[outer]).mean() + np.abs(d[inner]).mean()
    assert abs(d_pp - 39.10) < 0.3
    assert np.percentile(np.abs(np.abs(d) - 19.55), 95) < 1.0
    # The per-lipid bound is checked against the sampled field, not the
    # analytic surface: the packing (on by default) lets a phosphorus leave
    # its level set by up to ``normal_freedom_a``, and it measures that on
    # the sampled distance field it places on. On this 10 A grid the field
    # is up to ~1.3 A off the analytic distance, so the analytic deviation
    # of a lipid at the bound may reach freedom + ~1.3 A (2.09 A on the
    # CPU backend, 1.92 A on the GPU one, whose relaxation differs in the
    # last bits). Against the field the bound is the run's own parameter,
    # read from its record. FIELD_EPS_A covers what separates this
    # measurement from the packing's: the band file is the field in
    # float32 and the Newton step that sets the depth stops early (2e-5 A
    # measured with the freedom at 0, where the deviation is that residual
    # alone).
    freedom = PackingParams.from_record(
        entry["lipid"]["packing"]["params"]
    ).normal_freedom_a
    assert np.abs(np.abs(d_field) - 19.55).max() < freedom + FIELD_EPS_A
    # leaflet counts against the analytic parallel-surface areas
    depth = entry["lipid"]["sampling_depth_A"]
    ratio_area = parallel_area(geometry["shape"], depth) / parallel_area(
        geometry["shape"], -depth
    )
    ratio_count = entry["lipid"]["n_outer"] / entry["lipid"]["n_inner"]
    assert abs(ratio_count / ratio_area - 1.0) < 0.01
    assert entry["band"]["d_max_A"] >= entry["band"]["d_max_apriori_A"]


def test_band_file_reproduces_the_placement(shape_run):
    """The band .mrc is float32 on the VOI grid and re-placing on it gives
    the very same rows (the run is reproducible from the file alone, plus
    the packing record: the membrane is packed by default, and the packing
    is a deterministic function of the seed on the backend that ran)."""
    from polnet.sample.membranes.packing import PackingParams

    motifs, entry = shape_run["motifs"], shape_run["entry"]
    geometry = entry["lipid"]["geometry"]
    field_xyz = lio.load_mrc(shape_run["tomo_dir"] / geometry["field"])
    assert (
        field_xyz.dtype == np.float32
        and list(field_xyz.shape) == shape_run["case"]["shape"]
    )
    field = lp.field_from_xyz(field_xyz, V_SIZE)
    ensemble = lp.load_ensemble(
        REPO_ROOT / "data" / entry["lipid"]["ensemble"]
    )
    record = entry["lipid"]["packing"]
    assert (
        record["applied"]
        and record["backend_used"] == record["params"]["backend"]
    )
    placement = lp.place_lipids(
        field,
        ensemble,
        offset_a=entry["lipid"]["offset_A"],
        area_per_lipid_a2=entry["lipid"]["area_per_lipid_A2"],
        sampling_depth_a=entry["lipid"]["sampling_depth_A"],
        rng=lp.lipid_rng(1, 1, 1),
        packing=PackingParams.from_record(record["params"]),
    )
    assert len(placement) == len(motifs) + entry["lipid"]["n_dropped_border"]
    anchors = np.array(
        [r.anchor for r in [*placement.outer, *placement.inner]]
    )
    rows = np.stack([motifs["x"], motifs["y"], motifs["z"]], 1).astype(
        np.float64
    )
    from scipy.spatial import cKDTree

    dist, _ = cKDTree(anchors).query(rows)
    assert dist.max() < 1e-3


def test_render_labels_are_the_band_and_one_component(shape_run):
    import torch

    entry, motifs = shape_run["entry"], shape_run["motifs"]
    config = RenderConfig(
        v_size=10.0,
        outputs=["density", "labels", "instances"],
        ice_density_g_cm3=0.93,
        band_occupancy="core",
        device="cpu",
    )
    result = render_tomogram(
        shape_run["tomo_dir"], 1, config, shape_run["registry"]
    )
    den = lio.load_mrc(result["density"])
    lbl = lio.load_mrc(result["labels"])
    inst = lio.load_mrc(result["instances"])
    geometry = entry["lipid"]["geometry"]
    field = torch.from_numpy(
        lio.load_mrc(shape_run["tomo_dir"] / geometry["field"]).astype(
            np.float64
        )
    )
    d = band_distance(
        geometry, den.shape, (0, 0, 0), 10.0, "cpu", field=field
    ).numpy()
    band = np.abs(d) <= entry["band"]["d_max_A"]
    # the label is the band inside the placement domain (``label_box_A``,
    # bg_voi): the toroid's band reaches the voi_offset margin, where no
    # lipid was placed, and that margin stays unlabelled background ice
    box = np.zeros(den.shape, dtype=bool)
    box[
        OFFSET[0] : -OFFSET[0], OFFSET[1] : -OFFSET[1], OFFSET[2] : -OFFSET[2]
    ] = True
    assert np.all(lbl[band & box] == 1) and np.all(lbl[~(band & box)] == 0)
    assert np.all(inst[~band] == 0) and 0 < inst.max() <= len(motifs)
    record = json.loads(Path(result["render"]).read_text(encoding="utf-8"))
    margin = band & ~box
    if margin.any():
        # background ice (the edge atoms' smoothed vdW term bleeds a little)
        assert np.all(den[margin] > 0.9 * record["ice_level"])
        assert abs(den[margin].mean() / record["ice_level"] - 1.0) < 0.02
    # the band is one component
    assert nd_label(band, structure=np.ones((3, 3, 3)))[1] == 1
    # the core is dry and the heads carry ice (core mode), inside the box
    core = (np.abs(d) <= 15.0) & box
    no_ice = render_tomogram(
        shape_run["tomo_dir"],
        1,
        RenderConfig(
            v_size=10.0,
            outputs=["density"],
            ice_density_g_cm3=0.0,
            band_occupancy="core",
            device="cpu",
        ),
        shape_run["registry"],
    )
    diff = den - lio.load_mrc(no_ice["density"])
    assert np.abs(diff[core]).max() == 0.0
    assert diff[band & ~core].max() > 0.0
