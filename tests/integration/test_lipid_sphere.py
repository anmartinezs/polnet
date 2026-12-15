"""End-to-end test of an atomistic lipid membrane on a sphere of test.

``SynthTomo`` places the POPC ensemble on a small sphere through the
lipid adapter (``MB_TYPE = lipid_sphere``, an alias of the
``sphere`` generator, on the mesh signed-distance path), saves the
motif table, the sidecar and the band ``.mrc``, and
``render_tomogram`` renders density, labels and instances on the CPU.
Needs the registered ``popc_c001..popc_c200`` templates; skipped
otherwise.
"""

import json
import random
from pathlib import Path

import numpy as np
import pytest

from polnet.motifs import sidecar as motif_sidecar
from polnet.motifs import table as motif_table
from polnet.render import RenderConfig, render_tomogram
from polnet.render.density import band_distance
from polnet.sample.membranes import lipids as lp
from polnet.tomogram import SynthTomo
from polnet.utils import lio
from tests.conftest import POPC_LIPID_KEYS, REPO_ROOT

SHAPE = [30, 30, 30]
V_SIZE = 10.0
OFFSET = [4, 4, 4]
RADIUS = 80.0
CENTRE = (150.0, 150.0, 150.0)
LIPID_MBS = {
    "MB_TYPE": "lipid_sphere",
    "MB_CENTER_A": CENTRE,
    "MB_RADIUS_A": RADIUS,
    **POPC_LIPID_KEYS,
}


def _write_config(path: Path, params: dict) -> None:
    with open(path, "w", encoding="utf-8") as fh:
        for key, value in params.items():
            fh.write(f"{key} = {value!r}\n")


@pytest.fixture(scope="module")
def lipid_tomo_dir(tmp_path_factory, registry):
    if "popc_c001" not in registry:
        pytest.skip("lipid conformer templates not registered")
    ensemble = REPO_ROOT / "data" / LIPID_MBS["MB_LIPID_ENSEMBLE"]
    if not ensemble.is_file():
        pytest.skip("POPC ensemble PDB not present")

    tmp_path = tmp_path_factory.mktemp("lipid_sphere")
    data_path = tmp_path / "data"
    (data_path / "in_mbs").mkdir(parents=True)
    (data_path / "templates").symlink_to(REPO_ROOT / "data" / "templates")
    _write_config(data_path / "in_mbs" / "lipid.mbs", LIPID_MBS)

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
        shape=list(SHAPE),
        v_size=V_SIZE,
        offset=list(OFFSET),
        registry=registry,
        seed=1,
    )
    tomo.generate_sample()
    tomo.save()
    return tomo_dir


def _render(
    tomo_dir,
    registry,
    mode,
    outputs=("density", "labels", "instances"),
    ice=0.93,
):
    config = RenderConfig(
        v_size=10.0,
        outputs=list(outputs),
        ice_density_g_cm3=ice,
        band_occupancy=mode,
        device="cpu",
    )
    return render_tomogram(tomo_dir, 1, config, registry)


class TestLipidSphereSample:
    def test_table_and_sidecar(self, lipid_tomo_dir, registry):
        motifs, label_registry = motif_table.read_parquet(
            lipid_tomo_dir / "tomo_001_motifs.parquet"
        )
        sidecar = motif_sidecar.read_sidecar(
            lipid_tomo_dir / "tomo_001_sidecar.json"
        )
        assert sidecar["schema_version"] == motif_table.SCHEMA_VERSION == "3.2"
        assert set(sidecar) == {
            "schema_version",
            "polnet",
            "seed",
            "extent_A",
            "templates",
            "membranes",
        }
        assert len(label_registry) == 1
        entry = label_registry[0]
        assert entry["kind"] == motif_table.KIND_LIPID
        assert entry["type"] == "membrane" and entry["code"] == "popc"
        assert len(entry["templates"]) == 200
        assert "template" not in entry
        assert (
            entry["band"]["d_max_A"]
            >= entry["band"]["d_max_apriori_A"]
            > 19.55
        )
        assert entry["lipid"]["seed"] == [1, 1, 1]
        assert entry["lipid"]["n_rows"] == len(motifs) > 500

        # rows: one entity, both leaflets, conformers 1..200, P on the sphere
        # shells
        assert set(motifs["label"].tolist()) == {1}
        assert set(motifs["polymer"].tolist()) == {0, 1}
        assert motifs["monomer"].min() >= 1 and motifs["monomer"].max() <= 200
        xyz = np.stack([motifs["x"], motifs["y"], motifs["z"]], 1).astype(
            np.float64
        )
        d = np.linalg.norm(xyz - np.array(CENTRE), axis=1) - RADIUS
        # P shells at |d| = offset: at a 10 A field voxel on this small
        # (r = 80 A) sphere the per-lipid deviation reaches ~0.8 A and
        # the mesh-distance mid-surface sits ~0.2 A inward of the closed
        # form, so each leaflet mean shifts up to ~0.55 A in analytic
        # terms while D_PP stays inside the experimental bar (39.1 +/-
        # 0.8 A). The membrane is packed (the
        # default): a phosphorus may sit up to ``normal_freedom_a`` (2 A)
        # off its level set, and each leaflet's mean depth is recentred on
        # it, so the per-lipid bar widens by that bound and the means hold.
        record = entry["lipid"]["packing"]
        assert record["applied"] and record["backend_used"] in ("cpu", "gpu")
        normal_bound = float(record["params"]["normal_freedom_a"])
        np.testing.assert_allclose(np.abs(d), 19.55, atol=1.0 + normal_bound)
        mean_abs = {
            leaflet: np.abs(d[motifs["polymer"] == leaflet]).mean()
            for leaflet in (0, 1)
        }
        assert all(abs(m - 19.55) < 0.6 for m in mean_abs.values())
        assert abs(mean_abs[0] + mean_abs[1] - 39.10) < 0.5
        assert np.array_equal(motifs["polymer"], np.where(d > 0, 0, 1))

        # sidecar: every conformer template hashed, the membrane as a band
        assert set(entry["templates"]) <= set(sidecar["templates"])
        for code in entry["templates"][:3]:
            assert sidecar["templates"][code] == registry.entry_hash(code)
        assert len(sidecar["membranes"]) == 1
        band = sidecar["membranes"][0]
        assert band["kind"] == "lipid" and "thickness_A" not in band
        assert "_distance" not in band
        geometry = band["geometry"]
        assert geometry["type"] == "field"
        assert geometry["field"] == "tomo_001_band_001.mrc"
        assert (
            geometry["spacing_A"] == V_SIZE and geometry["shape_vox"] == SHAPE
        )
        assert geometry["construction"]["method"] == "mesh_distance"
        assert geometry["shape"]["type"] == "sphere"
        assert geometry["shape"]["radius_A"] == RADIUS
        assert entry["lipid"]["geometry"] == geometry
        assert (
            entry["lipid"]["distance_field"]["construction"] == "mesh_distance"
        )
        assert band["vtp"].endswith("_mbs.vtp")
        assert (lipid_tomo_dir / band["vtp"]).is_file()
        # the band .mrc is the placement field: float32 on the VOI grid,
        # the sphere distance to the mesh-distance error, negative inside
        field_xyz = lio.load_mrc(lipid_tomo_dir / geometry["field"])
        assert (
            field_xyz.shape == tuple(SHAPE) and field_xyz.dtype == np.float32
        )
        oracle = lp.sphere_distance_field(CENTRE, RADIUS, SHAPE, V_SIZE)
        field = lp.field_from_xyz(field_xyz, V_SIZE)
        shell = np.abs(oracle.values) <= 30.0
        assert (
            np.percentile(np.abs(field.values - oracle.values)[shell], 95)
            < 0.5
        )
        assert np.array_equal(field.values < 0, oracle.values < 0)
        # the mid-surface mesh carries inward point normals
        import vtk

        reader = vtk.vtkXMLPolyDataReader()
        reader.SetFileName(str(lipid_tomo_dir / band["vtp"]))
        reader.Update()
        assert reader.GetOutput().GetPointData().GetNormals() is not None

    def test_determinism(self, lipid_tomo_dir, registry, tmp_path):
        """The same seed gives a byte-identical motif table."""
        data_path = lipid_tomo_dir.parent / "data"
        tomo_dir = tmp_path / "Tomo001"
        tomo = SynthTomo(
            index=1,
            mbs_file_list=["in_mbs/lipid.mbs"],
            flms_file_list=[],
            pns_file_list=[],
            pms_file_list=[],
            data_path=data_path,
            tomo_dir=tomo_dir,
            shape=list(SHAPE),
            v_size=V_SIZE,
            offset=list(OFFSET),
            registry=registry,
            seed=1,
        )
        tomo.generate_sample()
        tomo.save()
        a = (lipid_tomo_dir / "tomo_001_motifs.parquet").read_bytes()
        b = (tomo_dir / "tomo_001_motifs.parquet").read_bytes()
        assert a == b


class TestLipidSphereRender:
    @pytest.mark.parametrize("mode", ["full", "core"])
    def test_render_band_labels_and_no_shell(
        self, lipid_tomo_dir, registry, mode
    ):
        result = _render(lipid_tomo_dir, registry, mode)
        motifs, label_registry = motif_table.read_parquet(
            lipid_tomo_dir / "tomo_001_motifs.parquet"
        )
        entry = label_registry[0]
        d_max = entry["band"]["d_max_A"]
        den = lio.load_mrc(result["density"])
        lbl = lio.load_mrc(result["labels"])
        inst = lio.load_mrc(result["instances"])
        record = json.loads(Path(result["render"]).read_text(encoding="utf-8"))
        assert record["schema_version"] == "3.2"
        assert record["band_occupancy"] == mode
        assert record["bands"] == [
            {
                "entity": 1,
                "d_max_A": d_max,
                "geometry": "field",
                "n_components": 1,
            }
        ]
        assert entry["band"]["n_components"] == 1

        import torch

        field = torch.from_numpy(
            lio.load_mrc(
                lipid_tomo_dir / entry["lipid"]["geometry"]["field"]
            ).astype(np.float64)
        )
        d = band_distance(
            entry["lipid"]["geometry"],
            den.shape,
            (0, 0, 0),
            10.0,
            "cpu",
            field=field,
        ).numpy()
        band = np.abs(d) <= d_max
        core = np.abs(d) <= 15.0
        # label: the whole band and nothing else, continuous head to head
        assert np.all(lbl[band] == 1)
        assert np.all(lbl[~band] == 0)
        # instances: lipid rows only inside the band, ids within the table
        assert np.all(inst[~band] == 0)
        assert 0 < inst.max() <= len(motifs)
        # no ice in the core: the density equals the no-ice render there
        no_ice = _render(
            lipid_tomo_dir, registry, mode, outputs=("density",), ice=0.0
        )
        den0 = lio.load_mrc(no_ice["density"])
        diff = den - den0
        assert np.abs(diff[core]).max() == 0.0
        if mode == "full":
            assert np.abs(diff[band]).max() == 0.0
        else:
            assert diff[band & ~core].max() > 0.05 * record["ice_level"]
        # the density inside the band is the lipid atoms alone: no mesh
        # shell term. The render is the independent-atom potential in
        # volts: CH2 tails (about 6 V) sit above water
        # (4.53 V), so the core is above the ice level, and the
        # phosphorus- and oxygen-rich head band is above the core. In
        # "full" mode the band carries no solvent at all (the head band
        # is voids between atoms, about 3 to 4.5 V), so the head > core
        # comparison only holds where water fills the head band
        # ("core" mode).
        assert den[core].mean() > record["ice_level"]
        if mode == "core":
            assert den[band & ~core].mean() > den[core].mean()
        # and outside the band (no atoms, no shell) the no-ice render holds
        # only the kernel's ringing (about 1 % of the peak at a 10 A voxel)
        assert np.abs(den0[np.abs(d) > d_max + 15.0]).max() < 0.02 * den0.max()
