"""Integration tests for ``polnet.render.engine.render_tomogram``.

Builds a tiny sample (lipid sphere membrane + MT network) via ``SynthTomo``
exactly as ``test_tomogram_save.py`` does, then renders it through the
whole render pipeline: tile planning, halo, label/instance volumes,
and the render record.
"""

import hashlib
import json
import random
import shutil
from pathlib import Path

import mrcfile
import numpy as np
import pytest
import torch

from polnet.motifs import sidecar as motif_sidecar
from polnet.motifs import table as motif_table
from polnet.render import RenderConfig, render_tomogram
from polnet.render import density as render_density
from polnet.render import tiles as render_tiles
from polnet.templates import cache as template_cache
from polnet.tem import recon
from polnet.tomogram import SynthTomo
from polnet.utils import lio
from tests.conftest import (
    LIPID_SPHERE_PARAMS,
    MT_PARAMS,
    OFFSET,
    REPO_ROOT,
    TINY_SHAPE,
    V_SIZE,
    mt_dimer_blob,
)

DEFAULT_TEM = REPO_ROOT / "data" / "in_tem" / "default.tem"


def _write_config(path: Path, params: dict) -> None:
    """Write a dict as a minimal ``.mbs``/``.flms`` key-value file."""
    with open(path, "w", encoding="utf-8") as fh:
        for key, value in params.items():
            fh.write(f"{key} = {value!r}\n")


@pytest.fixture(scope="module")
def rendered_tomo_dir(tmp_path_factory, registry):
    """Build and save a tiny sphere + MT tomogram; force 8+ tiles.

    Mirrors ``tests/integration/test_tomogram_save.py``'s
    ``tomo_data_path``/``_build_tomo``. ``tiles.tile_edge`` is
    monkeypatched to 32 so the ``(100, 100, 80)`` collision box is
    covered by several tiles (4 x 4 x 3 = 48 at edge 32) instead of
    the one tile a 4 GB budget would otherwise give it. Both patches
    are applied through one ``MonkeyPatch.context()``, held open for
    the whole module (via ``yield`` from inside the ``with`` block) so
    ``tile_edge`` stays patched while every test in this file renders,
    not only while the sample above is built.

    ``SynthTomo``'s own ``seed`` argument is provenance only; it
    does not seed the sample stage's RNG (``pipeline.py`` does that
    before building a ``SynthTomo`` in production). Without an
    explicit seed here, the MT helicoidal network occasionally draws
    zero dimers by chance, which is a legitimate but useless sample
    for this test (every assertion below needs at least one rigid
    row), so both global RNGs are seeded to a value measured to give
    a stable 25-dimer network with the lipid sphere in the VOI.
    """
    with pytest.MonkeyPatch.context() as mp:
        blob = mt_dimer_blob()
        mp.setattr(template_cache, "footprint", lambda *a, **k: blob)
        mp.setattr(
            render_tiles, "tile_edge", lambda gb, halo, supersample=1: 32
        )

        random.seed(42)
        np.random.seed(42)

        tmp_path = tmp_path_factory.mktemp("render_engine")
        data_path = tmp_path / "data"
        (data_path / "in_mbs").mkdir(parents=True)
        (data_path / "in_flms").mkdir(parents=True)
        # the lipid ensemble path is resolved against data_path
        (data_path / "templates").symlink_to(REPO_ROOT / "data" / "templates")
        _write_config(data_path / "in_mbs" / "sphere.mbs", LIPID_SPHERE_PARAMS)
        _write_config(data_path / "in_flms" / "mt.flms", dict(MT_PARAMS))

        tomo_dir = tmp_path / "Tomo001"
        tomo = SynthTomo(
            index=1,
            mbs_file_list=["in_mbs/sphere.mbs"],
            flms_file_list=["in_flms/mt.flms"],
            pns_file_list=[],
            pms_file_list=[],
            data_path=data_path,
            tomo_dir=tomo_dir,
            shape=list(TINY_SHAPE),
            v_size=V_SIZE,
            offset=list(OFFSET),
            registry=registry,
            seed=42,
        )
        tomo.generate_sample()
        tomo.save()

        yield tomo_dir


def _render_config(device: str) -> RenderConfig:
    return RenderConfig(
        v_size=10.0,
        outputs=["density", "labels", "instances"],
        resolution_A=10.0,
        gaussian_sigma_factor=0.6,
        ice_density_g_cm3=0.0,
        device=device,
        tile_budget_gb=4.0,
    )


def _load_outputs(result: dict) -> dict:
    return {
        name: lio.load_mrc(result[name]).copy()
        for name in ("density", "labels", "instances")
    }


_RENDER_BLOCK_KEYS = {
    "schema_version",
    "v_size",
    "outputs",
    "density_model",
    "resolution_A",
    "gaussian_sigma_factor",
    "b_factor_A2",
    "ice_density_g_cm3",
    "ice_texture_amplitude",
    "ice_texture_length_A",
    "label_occupancy",
    "fold_hydrogens",
    "device",
    "tile_budget_gb",
    "tem",
    "tem_sha256",
    "unit",
    "ice_level",
    "slab_thickness_A",
    "box_shape_voxels",
    "halo_voxels",
    "tile_edge",
    "chunk_atoms",
    "n_tiles",
    "devices",
    "polnet",
    "snr",
    "peak_device_bytes",
    "output_files",
}


def _last_label(mrc) -> str:
    """Return the MRC header's last text label (the one ``finalize`` adds)."""
    n = int(mrc.header.nlabl)
    return mrc.header.label[n - 1].tobytes().decode().rstrip("\x00 ")


class TestRenderTomogram:
    """One tiny render, checked against the motif table and the sidecar."""

    def test_label_without_hydrogen_folding(
        self, tmp_path_factory, rendered_tomo_dir, registry
    ):
        tomo_dir = tmp_path_factory.mktemp("nofold") / "tomo"
        shutil.copytree(rendered_tomo_dir, tomo_dir)
        config = _render_config("auto")
        config.fold_hydrogens = False
        result = render_tomogram(tomo_dir, 1, config, registry)
        with mrcfile.open(result["density"], permissive=True) as mrc:
            label = _last_label(mrc)
        assert label.endswith("h=none")
        record = json.loads(Path(result["render"]).read_text(encoding="utf-8"))
        assert record["fold_hydrogens"] is False

    def test_outputs_shapes_modes_labels_sidecar(
        self, rendered_tomo_dir, registry
    ):
        tomo_dir = rendered_tomo_dir
        result = render_tomogram(tomo_dir, 1, _render_config("auto"), registry)

        assert set(result.keys()) == {
            "density",
            "labels",
            "instances",
            "render",
        }

        for name, mode in (("density", 2), ("labels", 6), ("instances", 2)):
            with mrcfile.open(result[name], permissive=True) as mrc:
                assert mrc.header.mode == mode
                assert mrc.data.shape == tuple(reversed(TINY_SHAPE))
            assert lio.load_mrc(result[name]).shape == TINY_SHAPE

        lbl = lio.load_mrc(result["labels"])
        inst = lio.load_mrc(result["instances"])

        render_block = json.loads(
            Path(result["render"]).read_text(encoding="utf-8")
        )

        motifs, label_registry = motif_table.read_parquet(
            tomo_dir / "tomo_001_motifs.parquet"
        )
        reg_labels = {e["label"] for e in label_registry}
        present = set(np.unique(lbl).tolist()) - {0}
        assert present, "expected at least one labelled voxel"
        assert present <= reg_labels

        membrane_entries = [e for e in label_registry if e["kind"] == "lipid"]
        assert len(membrane_entries) == 1
        assert membrane_entries[0]["label"] in present

        n_rows = len(motifs)
        inst_ids = set(int(i) for i in np.unique(inst).tolist()) - {0}
        assert inst_ids
        assert all(1 <= i <= n_rows for i in inst_ids)

        # Every voxel carrying instance id k has the entity of motif
        # table row k - 1 (the instance id is row_index + 1).
        nz = np.nonzero(inst)
        k = inst[nz].astype(np.int64)
        expected_entity = motifs["label"][k - 1]
        assert np.array_equal(lbl[nz].astype(np.int64), expected_entity)

        assert _RENDER_BLOCK_KEYS <= set(render_block.keys())
        assert render_block["schema_version"] == "3.2"
        assert render_block["tem"] is None
        assert render_block["tem_sha256"] is None
        assert render_block["label_occupancy"] == 0.5
        assert render_block["fold_hydrogens"] is True
        with mrcfile.open(result["density"], permissive=True) as mrc:
            assert _last_label(mrc).endswith("h=fold")
        assert render_block["snr"] is None
        assert render_block["polnet"]["version"]
        assert render_block["outputs"] == ["density", "labels", "instances"]
        assert render_block["output_files"] == {
            "density": result["density"].name,
            "labels": result["labels"].name,
            "instances": result["instances"].name,
        }
        assert set(render_block["peak_device_bytes"].keys()) == set(
            render_block["devices"]
        )

    def test_tem_provenance_recorded(self, rendered_tomo_dir, registry):
        """A configured ``.tem`` is recorded, not just run.

        ``outputs=["density"]`` alone never reaches the ``mics``/
        ``rec`` IMOD path (``RenderConfig.validate`` only requires
        ``tem`` when one of those is requested), so this exercises
        the ``config.tem is not None`` branch in ``render_tomogram``
        without spawning any IMOD process.
        """
        config = _render_config("cpu")
        config.outputs = ["density"]
        config.tem = str(DEFAULT_TEM)

        result = render_tomogram(rendered_tomo_dir, 1, config, registry)

        render_block = json.loads(
            Path(result["render"]).read_text(encoding="utf-8")
        )
        assert render_block["tem"] == "default.tem"
        assert (
            render_block["tem_sha256"]
            == hashlib.sha256(DEFAULT_TEM.read_bytes()).hexdigest()
        )

    def test_cpu_matches_auto_within_float32_tolerance(
        self, rendered_tomo_dir, registry
    ):
        auto = _load_outputs(
            render_tomogram(
                rendered_tomo_dir, 1, _render_config("auto"), registry
            )
        )
        cpu = _load_outputs(
            render_tomogram(
                rendered_tomo_dir, 1, _render_config("cpu"), registry
            )
        )

        peak = float(np.abs(auto["density"]).max())
        assert np.allclose(auto["density"], cpu["density"], atol=1e-3 * peak)
        mismatch = (auto["labels"] != cpu["labels"]).mean()
        assert mismatch < 0.01
        mismatch = (auto["instances"] != cpu["instances"]).mean()
        assert mismatch < 0.01

    def test_label_occupancy_gates_atoms_not_the_membrane(
        self, rendered_tomo_dir, registry
    ):
        """Only the atom threshold is a user knob.

        The lipid membrane is labelled by its band, whatever
        ``label_occupancy`` is, so its voxel count must not move between
        the two renders; the MT entity is atom-labelled, so a lower
        ``label_occupancy`` must grow it.
        """
        tomo_dir = rendered_tomo_dir

        def _render_labels(label_occupancy: float) -> np.ndarray:
            config = _render_config("cpu")
            config.outputs = ["density", "labels"]
            config.label_occupancy = label_occupancy
            result = render_tomogram(tomo_dir, 1, config, registry)
            return lio.load_mrc(result["labels"]).copy()

        lbl_hi = _render_labels(0.5)
        lbl_lo = _render_labels(0.25)

        _, label_registry = motif_table.read_parquet(
            tomo_dir / "tomo_001_motifs.parquet"
        )
        membrane_label = next(
            e["label"] for e in label_registry if e["kind"] == "lipid"
        )
        mt_label = next(
            e["label"] for e in label_registry if e["kind"] == "rigid"
        )

        membrane_hi = int((lbl_hi == membrane_label).sum())
        membrane_lo = int((lbl_lo == membrane_label).sum())
        mt_hi = int((lbl_hi == mt_label).sum())
        mt_lo = int((lbl_lo == mt_label).sum())

        assert membrane_hi > 0
        assert membrane_hi == membrane_lo
        assert mt_lo > mt_hi

    def test_two_device_matches_one_device_bitwise(
        self, rendered_tomo_dir, registry
    ):
        if torch.cuda.device_count() < 2:
            pytest.skip("needs at least 2 CUDA devices")

        one = _load_outputs(
            render_tomogram(
                rendered_tomo_dir, 1, _render_config("cuda:0"), registry
            )
        )
        two = _load_outputs(
            render_tomogram(
                rendered_tomo_dir,
                1,
                _render_config("cuda:0,cuda:1"),
                registry,
            )
        )

        assert np.array_equal(one["density"], two["density"])
        assert np.array_equal(one["labels"], two["labels"])
        assert np.array_equal(one["instances"], two["instances"])


class TestStaleSidecar:
    """A stale sidecar must abort before any output."""

    def test_stale_entry_hash_raises_before_writing(
        self, rendered_tomo_dir, registry, tmp_path
    ):
        # Rewrites the sidecar in place below, so it operates on its
        # own copy rather than the module-shared ``rendered_tomo_dir``.
        tomo_dir = tmp_path / "stale"
        shutil.copytree(rendered_tomo_dir, tomo_dir)

        # Green baseline: render once at v_size=10 (as every other
        # test in this file) to prove the fixture's sidecar is not
        # stale to begin with.
        render_tomogram(tomo_dir, 1, _render_config("cpu"), registry)

        sidecar_path = tomo_dir / "tomo_001_sidecar.json"
        sidecar = motif_sidecar.read_sidecar(sidecar_path)
        code = next(iter(sidecar["templates"]))
        sidecar["templates"][code] = "stale-hash"
        motif_sidecar.write_sidecar(sidecar_path, sidecar)

        # A different v_size than the baseline render, so any output
        # file it would create is new and the "nothing was written"
        # assertion below is meaningful.
        stale_config = _render_config("cpu")
        stale_config.v_size = 20.0

        with pytest.raises(ValueError, match=code) as excinfo:
            render_tomogram(tomo_dir, 1, stale_config, registry)
        message = str(excinfo.value)
        assert "changed after this scene was simulated" in message
        assert "same configuration and seed" in message

        assert not list(tomo_dir.glob("tomo_001_den_20A.mrc"))
        assert not list(tomo_dir.glob("tomo_001_lbl_20A.mrc"))
        assert not list(tomo_dir.glob("tomo_001_inst_20A.mrc"))

    def test_other_sidecar_schema_raises(
        self, rendered_tomo_dir, registry, tmp_path
    ):
        tomo_dir = tmp_path / "other_schema"
        tomo_dir.mkdir()
        shutil.copy(
            rendered_tomo_dir / "tomo_001_sidecar.json",
            tomo_dir / "tomo_001_sidecar.json",
        )
        shutil.copy(
            rendered_tomo_dir / "tomo_001_motifs.parquet",
            tomo_dir / "tomo_001_motifs.parquet",
        )

        sidecar_path = tomo_dir / "tomo_001_sidecar.json"
        sidecar = motif_sidecar.read_sidecar(sidecar_path)
        sidecar["schema_version"] = "2.0"
        motif_sidecar.write_sidecar(sidecar_path, sidecar)

        with pytest.raises(ValueError, match="schema"):
            render_tomogram(tomo_dir, 1, _render_config("cpu"), registry)

    def test_schema_3_1_sidecar_refused(
        self, rendered_tomo_dir, registry, tmp_path
    ):
        """A 3.1 sidecar is refused, not migrated."""
        tomo_dir = tmp_path / "schema_3_1"
        tomo_dir.mkdir()
        for name in ("tomo_001_sidecar.json", "tomo_001_motifs.parquet"):
            shutil.copy(rendered_tomo_dir / name, tomo_dir / name)
        sidecar_path = tomo_dir / "tomo_001_sidecar.json"
        sidecar = motif_sidecar.read_sidecar(sidecar_path)
        sidecar["schema_version"] = "3.1"
        motif_sidecar.write_sidecar(sidecar_path, sidecar)

        with pytest.raises(ValueError, match="schema"):
            render_tomogram(tomo_dir, 1, _render_config("cpu"), registry)

    def test_record_unit_and_ice_level_in_volts(
        self, rendered_tomo_dir, registry, tmp_path
    ):
        """The record says volts and carries the ice level."""
        tomo_dir = tmp_path / "volts"
        shutil.copytree(rendered_tomo_dir, tomo_dir)
        config = _render_config("cpu")
        config.outputs = ["density"]
        config.ice_density_g_cm3 = 0.93

        result = render_tomogram(tomo_dir, 1, config, registry)
        record = json.loads(Path(result["render"]).read_text(encoding="utf-8"))

        assert record["unit"] == "V"
        assert record["ice_level"] == pytest.approx(4.5264, abs=1e-3)


def test_non_lipid_membrane_entry_refused(
    rendered_tomo_dir, registry, tmp_path
):
    """A non-lipid membrane entry aborts before any output file."""
    tomo_dir = tmp_path / "meshkind"
    shutil.copytree(rendered_tomo_dir, tomo_dir)
    for stale in tomo_dir.glob("*_den_*.mrc"):
        stale.unlink()

    sidecar_path = tomo_dir / "tomo_001_sidecar.json"
    sidecar = motif_sidecar.read_sidecar(sidecar_path)
    assert sidecar["membranes"], "fixture has no membrane entry"
    sidecar["membranes"][0]["kind"] = "membrane_mesh"
    motif_sidecar.write_sidecar(sidecar_path, sidecar)

    with pytest.raises(ValueError, match="MB_LIPID_ENSEMBLE"):
        render_tomogram(tomo_dir, 1, _render_config("cpu"), registry)

    assert not list(tomo_dir.glob("*_den_*.mrc"))


def _snapshot(tomo_dir: Path) -> dict:
    """SHA-256 of every file under ``tomo_dir``, by relative path."""
    return {
        str(path.relative_to(tomo_dir)): hashlib.sha256(
            path.read_bytes()
        ).hexdigest()
        for path in sorted(tomo_dir.rglob("*"))
        if path.is_file()
    }


class TestPreconditions:
    """A render that cannot finish must not touch an earlier render.

    Each test renders a copy of the scene once (volumes and record at
    10 A), then asks for a second render that fails one precondition and
    checks that every file of the directory, the record included, is
    byte for byte what the first render left.
    """

    @pytest.fixture()
    def rendered(self, rendered_tomo_dir, registry, tmp_path):
        tomo_dir = tmp_path / "Tomo001"
        shutil.copytree(rendered_tomo_dir, tomo_dir)
        render_tomogram(tomo_dir, 1, _render_config("cpu"), registry)
        before = _snapshot(tomo_dir)
        for name in ("den", "lbl", "inst"):
            assert f"tomo_001_{name}_10A.mrc" in before
        assert "tomo_001_render_10A.json" in before
        return tomo_dir, before

    def test_bad_device_string(self, rendered, registry):
        tomo_dir, before = rendered
        config = _render_config("cuda0")
        with pytest.raises(ValueError) as excinfo:
            render_tomogram(tomo_dir, 1, config, registry)
        message = str(excinfo.value)
        assert "'device'" in message
        assert "'cuda0'" in message
        for valid in ("'auto'", "'cpu'", "'cuda'", "'cuda:<index>'"):
            assert valid in message
        assert _snapshot(tomo_dir) == before

    def test_cuda_unavailable(self, rendered, registry, monkeypatch):
        tomo_dir, before = rendered
        monkeypatch.setattr(torch.cuda, "is_available", lambda: False)
        with pytest.raises(RuntimeError, match="no CUDA device"):
            render_tomogram(tomo_dir, 1, _render_config("cuda"), registry)
        assert _snapshot(tomo_dir) == before

    def test_cuda_index_out_of_range(self, rendered, registry, monkeypatch):
        tomo_dir, before = rendered
        monkeypatch.setattr(torch.cuda, "is_available", lambda: True)
        monkeypatch.setattr(torch.cuda, "device_count", lambda: 1)
        with pytest.raises(RuntimeError, match="'cuda:3'.*1 CUDA device"):
            render_tomogram(
                tomo_dir, 1, _render_config("cuda:0,cuda:3"), registry
            )
        assert _snapshot(tomo_dir) == before

    def test_missing_band_file(self, rendered, registry):
        tomo_dir, _ = rendered
        sidecar = motif_sidecar.read_sidecar(
            tomo_dir / "tomo_001_sidecar.json"
        )
        fields = [
            m["geometry"]["field"]
            for m in sidecar["membranes"]
            if m["geometry"].get("type") == "field"
        ]
        assert fields, "fixture has no distance-field membrane"
        (tomo_dir / fields[0]).unlink()
        before = _snapshot(tomo_dir)

        with pytest.raises(FileNotFoundError, match=fields[0]):
            render_tomogram(tomo_dir, 1, _render_config("cpu"), registry)
        assert _snapshot(tomo_dir) == before

    def test_missing_tem_file(self, rendered, registry, tmp_path):
        tomo_dir, before = rendered
        config = _render_config("cpu")
        config.outputs = ["density", "mics"]
        config.tem = str(tmp_path / "absent.tem")
        with pytest.raises(FileNotFoundError, match="absent.tem"):
            render_tomogram(tomo_dir, 1, config, registry)
        assert _snapshot(tomo_dir) == before

    def test_tem_file_that_does_not_validate(
        self, rendered, registry, tmp_path
    ):
        tomo_dir, before = rendered
        tem_path = tmp_path / "bad.tem"
        tem_path.write_text(
            DEFAULT_TEM.read_text() + "\nRECON_CTF_FLIP = 'yes'\n"
        )
        config = _render_config("cpu")
        config.outputs = ["density", "mics"]
        config.tem = str(tem_path)
        with pytest.raises(ValueError, match="RECON_CTF_FLIP"):
            render_tomogram(tomo_dir, 1, config, registry)
        assert _snapshot(tomo_dir) == before

    def test_tilt_not_on_path(self, rendered, registry, monkeypatch):
        tomo_dir, before = rendered
        monkeypatch.setattr(recon.shutil, "which", lambda name: None)
        config = _render_config("cpu")
        config.outputs = ["density", "rec"]
        config.tem = str(DEFAULT_TEM)
        with pytest.raises(FileNotFoundError, match="'tilt' not on PATH"):
            render_tomogram(tomo_dir, 1, config, registry)
        assert _snapshot(tomo_dir) == before

    def test_ctfphaseflip_not_on_path(
        self, rendered, registry, monkeypatch, tmp_path
    ):
        tomo_dir, before = rendered
        tem_path = tmp_path / "flip.tem"
        tem_path.write_text(
            DEFAULT_TEM.read_text() + "\nRECON_CTF_FLIP = True\n"
        )
        monkeypatch.setattr(
            recon.shutil,
            "which",
            lambda name: None if name == "ctfphaseflip" else f"/x/{name}",
        )
        config = _render_config("cpu")
        config.outputs = ["density", "rec"]
        config.tem = str(tem_path)
        with pytest.raises(
            FileNotFoundError, match="'ctfphaseflip' not on PATH"
        ):
            render_tomogram(tomo_dir, 1, config, registry)
        assert _snapshot(tomo_dir) == before

    def test_mics_alone_does_not_ask_for_imod(
        self, rendered, registry, monkeypatch
    ):
        """IMOD is looked up for ``rec`` only."""
        tomo_dir, _ = rendered
        monkeypatch.setattr(recon.shutil, "which", lambda name: None)
        config = _render_config("cpu")
        config.outputs = ["density", "mics"]
        config.tem = str(DEFAULT_TEM)
        result = render_tomogram(tomo_dir, 1, config, registry)
        assert result["render"].is_file()

    def test_failure_in_the_tile_loop_removes_the_record(
        self, rendered, registry, monkeypatch
    ):
        tomo_dir, before = rendered

        def boom(*args, **kwargs):
            raise RuntimeError("tile failed")

        monkeypatch.setattr(render_density, "render_tile", boom)
        with pytest.raises(RuntimeError, match="tile failed"):
            render_tomogram(tomo_dir, 1, _render_config("cpu"), registry)

        assert not (tomo_dir / "tomo_001_render_10A.json").exists()
        # the volumes are there, zero-filled and not finalized
        after = _snapshot(tomo_dir)
        for name in ("den", "lbl", "inst"):
            key = f"tomo_001_{name}_10A.mrc"
            assert after[key] != before[key]
            assert not lio.load_mrc(tomo_dir / key).any()

    def test_record_of_another_voxel_size_is_kept(
        self, rendered, registry, monkeypatch
    ):
        tomo_dir, before = rendered

        def boom(*args, **kwargs):
            raise RuntimeError("tile failed")

        monkeypatch.setattr(render_density, "render_tile", boom)
        config = _render_config("cpu")
        config.v_size = 20.0
        with pytest.raises(RuntimeError, match="tile failed"):
            render_tomogram(tomo_dir, 1, config, registry)

        after = _snapshot(tomo_dir)
        assert {k: after[k] for k in before} == before
        assert "tomo_001_render_20A.json" not in after
