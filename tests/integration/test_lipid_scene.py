"""One membrane is one entity whatever its band pieces, and the membrane
band excludes the rest of a scene.

* A test generator registered in ``MbFactory`` returns a shape field of
  **two disjoint spheres**: the adapter must place both as ONE entity
  (one ``label``), record ``n_components = 2`` in the band block and the
  sidecar, give every row its leaflet by the sign of ``d``, and the
  render must label every band voxel with that one entity.
* A small scene (membrane + cytosolic proteins placed after it): no
  heavy atom of another entity inside ``|d| <= d_max``.

Needs the registered ``popc_c001..popc_c200`` templates.
"""

import json
import random
from pathlib import Path

import numpy as np
import pytest

from scipy.ndimage import label as nd_label

from polnet.motifs import sidecar as motif_sidecar
from polnet.motifs import table as motif_table
from polnet.render import RenderConfig, render_tomogram
from polnet.render.density import Instances, band_distance, transform_atoms
from polnet.sample.membranes import lipids as lp
from polnet.sample.membranes.mb import Mb, MbGen
from polnet.sample.membranes.mb_factory import MbFactory
from polnet.templates import cache as template_cache
from polnet.tomogram import SynthTomo
from polnet.utils import lio
from tests.conftest import POPC_LIPID_KEYS as LIPID_KEYS, REPO_ROOT

V_SIZE = 10.0
SHAPE = [60, 60, 40]
CENTRES = ((180.0, 300.0, 200.0), (420.0, 300.0, 200.0))
RADIUS = 60.0


@MbFactory.register("two_spheres_test")
class TwoSpheresGen(MbGen):
    """Two disjoint spheres in one shape field (test generator)."""

    @classmethod
    def from_params(cls, params):
        return cls(thick_rg=(30.0, 30.0), occ_rg=(0.001, 0.002), over_tol=0.0)

    def _build(self, voi_shape, v_size):
        x, y, z = np.meshgrid(
            *(v_size * np.arange(n) for n in voi_shape), indexing="ij"
        )
        d = np.full(voi_shape, np.inf)
        for c in CENTRES:
            d = np.minimum(
                d,
                np.sqrt((x - c[0]) ** 2 + (y - c[1]) ** 2 + (z - c[2]) ** 2)
                - RADIUS,
            )
        mask = np.abs(d) <= 15.0
        import vtk

        return Mb(
            voi_shape,
            v_size,
            30.0,
            mask,
            vtk.vtkPolyData(),
            shape=d.astype(np.float32),
            geometry={"type": "two_spheres_test"},
        )


def _write_config(path: Path, params: dict) -> None:
    with open(path, "w", encoding="utf-8") as fh:
        for key, value in params.items():
            # bare strings: the .pns loader keeps quotes as part of the code
            fh.write(
                f"{key} = {value if isinstance(value, str) else value!r}\n"
            )


def _tomo(tmp_path, registry, mbs, pns=()):
    data_path = tmp_path / "data"
    (data_path / "in_mbs").mkdir(parents=True)
    (data_path / "templates").symlink_to(REPO_ROOT / "data" / "templates")
    (data_path / "in_pns").mkdir()
    for code in ("pdb_1bxn", "pdb_3j9i"):
        # a denser cytosolic population than data/in_pns, so a few land
        # in this small VOI beside the membrane
        _write_config(
            data_path / "in_pns" / f"{code}.pns",
            {
                "MMER_ID": code,
                "MMER_ISO": 0.1,
                "PMER_L": 1.2,
                "PMER_L_MAX": 3000,
                "PMER_OCC": 3.0,
                "PMER_OVER_TOL": 0.01,
            },
        )
    _write_config(data_path / "in_mbs" / "lipid.mbs", mbs)
    random.seed(1)
    np.random.seed(1)
    tomo_dir = tmp_path / "Tomo001"
    tomo = SynthTomo(
        index=1,
        mbs_file_list=["in_mbs/lipid.mbs"],
        flms_file_list=[],
        pns_file_list=list(pns),
        pms_file_list=[],
        data_path=data_path,
        tomo_dir=tomo_dir,
        shape=list(SHAPE),
        v_size=V_SIZE,
        offset=[4, 4, 4],
        registry=registry,
        seed=1,
    )
    tomo.generate_sample()
    tomo.save()
    return tomo_dir


@pytest.fixture(scope="module")
def registry_ok(registry):
    if "popc_c001" not in registry:
        pytest.skip("lipid conformer templates not registered")
    if not (REPO_ROOT / "data" / LIPID_KEYS["MB_LIPID_ENSEMBLE"]).is_file():
        pytest.skip("POPC ensemble PDB not present")
    return registry


def test_two_pieces_are_one_entity(tmp_path, registry_ok):
    tomo_dir = _tomo(
        tmp_path, registry_ok, {"MB_TYPE": "two_spheres_test", **LIPID_KEYS}
    )
    motifs, label_registry = motif_table.read_parquet(
        tomo_dir / "tomo_001_motifs.parquet"
    )
    sidecar = motif_sidecar.read_sidecar(tomo_dir / "tomo_001_sidecar.json")
    assert len(label_registry) == 1
    entry = label_registry[0]
    assert entry["band"]["n_components"] == 2
    assert sidecar["membranes"][0]["n_components"] == 2
    assert set(motifs["label"].tolist()) == {1}
    # rows on both spheres, leaflet by the sign of d
    xyz = np.stack([motifs["x"], motifs["y"], motifs["z"]], 1).astype(
        np.float64
    )
    field = lp.field_from_xyz(
        lio.load_mrc(tomo_dir / entry["lipid"]["geometry"]["field"]), V_SIZE
    )
    d = lp.field_values_at(field, xyz)
    assert np.array_equal(motifs["polymer"], np.where(d > 0, 0, 1))
    near = [
        np.linalg.norm(xyz - np.asarray(c), axis=1) < RADIUS + 30.0
        for c in CENTRES
    ]
    for sel in near:
        assert sel.sum() > 100 and {0, 1} == set(
            motifs["polymer"][sel].tolist()
        )
    # render: every band voxel carries the single entity, nothing else does
    result = render_tomogram(
        tomo_dir,
        1,
        RenderConfig(
            v_size=10.0,
            outputs=["labels"],
            ice_density_g_cm3=0.93,
            band_occupancy="core",
            device="cpu",
        ),
        registry_ok,
    )
    lbl = lio.load_mrc(result["labels"])
    import torch

    ft = torch.from_numpy(
        lio.load_mrc(tomo_dir / entry["lipid"]["geometry"]["field"]).astype(
            np.float64
        )
    )
    dr = band_distance(
        entry["lipid"]["geometry"], lbl.shape, (0, 0, 0), 10.0, "cpu", field=ft
    ).numpy()
    band = np.abs(dr) <= entry["band"]["d_max_A"]
    assert nd_label(band, structure=np.ones((3, 3, 3)))[1] == 2
    assert np.all(lbl[band] == 1) and np.all(lbl[~band] == 0)
    record = json.loads(Path(result["render"]).read_text(encoding="utf-8"))
    assert record["bands"][0]["n_components"] == 2


def test_j1_other_content_stays_out_of_the_band(tmp_path, registry_ok):
    mbs = {
        "MB_TYPE": "lipid_sphere",
        "MB_CENTER_A": (300.0, 300.0, 200.0),
        "MB_RADIUS_A": 80.0,
        **LIPID_KEYS,
    }
    tomo_dir = _tomo(
        tmp_path,
        registry_ok,
        mbs,
        pns=["in_pns/pdb_1bxn.pns", "in_pns/pdb_3j9i.pns"],
    )
    motifs, label_registry = motif_table.read_parquet(
        tomo_dir / "tomo_001_motifs.parquet"
    )
    lipid = label_registry[0]
    others = [e for e in label_registry if e["kind"] == motif_table.KIND_RIGID]
    assert others and any(
        (motifs["label"] == e["label"]).sum() > 0 for e in others
    )
    field = lp.field_from_xyz(
        lio.load_mrc(tomo_dir / lipid["lipid"]["geometry"]["field"]), V_SIZE
    )
    n_atoms = 0
    for entry in others:
        rows = motifs[motifs["label"] == entry["label"]]
        if len(rows) == 0:
            continue
        atom_set = template_cache.atoms(registry_ok, entry["template"])
        inst = Instances(
            atoms=atom_set,
            positions=np.stack([rows["x"], rows["y"], rows["z"]], 1).astype(
                np.float32
            ),
            quaternions=np.stack(
                [rows["q1"], rows["q2"], rows["q3"], rows["q4"]], 1
            ).astype(np.float32),
            entity=int(entry["label"]),
            row_index=np.arange(len(rows), dtype=np.int32),
        )
        xyz = transform_atoms(inst, "cpu")[0].cpu().numpy().reshape(-1, 3)
        d = lp.field_values_at(field, xyz)
        n_atoms += len(xyz)
        assert int((np.abs(d) <= lipid["band"]["d_max_A"]).sum()) == 0, entry[
            "code"
        ]
    assert n_atoms > 0
