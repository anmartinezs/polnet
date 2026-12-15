"""Integration tests for the render stage's TEM step (``render.tem_stage``).

``TestRunTem`` exercises ``render.tem_stage.run_tem`` directly on a
tiny synthetic density: ``test_mics_shape_and_snr`` (``gaussian``
mode) needs no IMOD binary, ``test_rec_shape`` is skipped unless
IMOD's ``tilt`` is on ``PATH``, ``test_reproducible`` pins that the
same seed gives ``mics`` files identical in every byte outside the
header's label block (mrcfile stamps label 0 with the wall-clock
creation time, so whole-file comparison flakes across a second
boundary), and
``test_physics_mode`` drives the ``physics`` branch off a
hand-written schema-3.2 render record. A module-level test pins that
``read_physical_scalars`` refuses a record of another schema.
``TestRenderTomosEndToEnd`` builds the tiny render sample (sphere
membrane + MT network, see
``tests/integration/test_render_engine.py``) and drives it through
``pipeline.render_tomos`` with ``outputs: [density]`` only, so it
needs no IMOD binary and never reaches ``run_tem``.
"""

import random
import shutil
from pathlib import Path

import mrcfile
import numpy as np
import pytest
import yaml
from scipy.ndimage import gaussian_filter

from polnet.motifs import sidecar as motif_sidecar
from polnet.pipeline import render_tomos
from polnet.render.tem_stage import read_physical_scalars, run_tem
from polnet.tomogram import SynthTomo
from polnet.utils import lio
from tests.conftest import (
    LIPID_SPHERE_PARAMS,
    MT_PARAMS,
    OFFSET,
    REPO_ROOT,
    TINY_SHAPE,
    V_SIZE,
)

DEFAULT_TEM = REPO_ROOT / "data" / "in_tem" / "default.tem"


# MRC2014 header layout: the ten 80-character labels occupy
# bytes 224 to 1023 of the 1024-byte header; ``nlabl`` and every
# other fixed field sit before them and the data follows.
_MRC_LABELS_START = 224
_MRC_HEADER_BYTES = 1024


def _mrc_bytes_without_labels(path: Path) -> bytes:
    """Return the file's bytes with the header's label block cut out.

    mrcfile writes ``"Created by mrcfile.py <YYYY-mm-dd HH:MM:SS>"``
    into label 0 of every new file, so two otherwise identical
    ``mics`` files written across a second boundary differ there
    and nowhere else.
    """
    raw = path.read_bytes()
    return raw[:_MRC_LABELS_START] + raw[_MRC_HEADER_BYTES:]


def _write_config(path: Path, params: dict) -> None:
    """Write a dict as a minimal ``.mbs``/``.flms`` key-value file."""
    with open(path, "w", encoding="utf-8") as fh:
        for key, value in params.items():
            fh.write(f"{key} = {value!r}\n")


@pytest.fixture
def gaussian_tem(tmp_path) -> Path:
    """Copy ``default.tem`` with ``NOISE_MODE`` set to ``"gaussian"``."""
    text = DEFAULT_TEM.read_text(encoding="utf-8")
    text = text.replace('NOISE_MODE = "physics"', 'NOISE_MODE = "gaussian"')
    path = tmp_path / "gaussian.tem"
    path.write_text(text, encoding="utf-8")
    return path


def _flip_tem(src: Path, dst: Path) -> Path:
    """Copy ``src`` to ``dst`` with ``RECON_CTF_FLIP = True`` added."""
    text = src.read_text(encoding="utf-8")
    dst.write_text(text + "\nRECON_CTF_FLIP = True\n", encoding="utf-8")
    return dst


def _mrc_labels(path: Path) -> list[str]:
    with mrcfile.open(path, permissive=True) as mrc:
        return [
            label.decode("utf-8", "ignore").strip()
            for label in mrc.header.label
        ]


def _write_physics_record(tmp_path: Path) -> Path:
    """Write a hand-written schema-3.2 render record for ``physics`` mode."""
    record_path = tmp_path / "render.json"
    motif_sidecar.write_sidecar(
        record_path,
        {
            "schema_version": "3.2",
            "v_size": 10.0,
            "ice_level": 0.0,
            "slab_thickness_A": 320.0,
        },
    )
    return record_path


def test_read_physical_scalars_rejects_other_schema(tmp_path):
    """A ``schema_version "2.0"`` record is refused, not migrated."""
    record_path = tmp_path / "render.json"
    motif_sidecar.write_sidecar(
        record_path, {"schema_version": "2.0", "v_size": 10.0}
    )

    with pytest.raises(ValueError):
        read_physical_scalars(record_path, 10.0)


class TestRunTem:
    """``run_tem`` on a tiny density, in ``gaussian`` mode."""

    def _tiny_density(self, tmp_path) -> Path:
        rng = np.random.default_rng(0)
        blob = rng.normal(size=(64, 64, 32)).astype(np.float32)
        blob = gaussian_filter(blob, sigma=2.0).astype(np.float32) + 1.0
        density_path = tmp_path / "density.mrc"
        lio.write_mrc(blob, density_path, v_size=10.0)
        return density_path

    def test_mics_shape_and_snr(self, tmp_path, gaussian_tem):
        density_path = self._tiny_density(tmp_path)
        mics_path = tmp_path / "mics.mrc"

        result = run_tem(
            density_path,
            tmp_path / "render.json",
            gaussian_tem,
            10.0,
            tmp_path / "tem_work",
            3,
            1,
            mics_path=mics_path,
            rec_path=None,
        )

        assert mics_path.exists()
        mics = lio.load_mrc(mics_path)
        assert mics.shape[-1] == 41

        with mrcfile.open(mics_path, permissive=True) as mrc:
            assert tuple(mrc.voxel_size.tolist()) == (10.0, 10.0, 10.0)

        assert 1.0 <= result.snr <= 2.0
        assert result.noise_mode == "gaussian"

    @pytest.mark.skipif(
        shutil.which("tilt") is None, reason="requires IMOD's tilt"
    )
    def test_rec_shape(self, tmp_path, gaussian_tem):
        density_path = self._tiny_density(tmp_path)
        rec_path = tmp_path / "rec.mrc"

        run_tem(
            density_path,
            tmp_path / "render.json",
            gaussian_tem,
            10.0,
            tmp_path / "tem_work",
            3,
            1,
            mics_path=None,
            rec_path=rec_path,
        )

        assert rec_path.exists()
        rec = lio.load_mrc(rec_path)
        density = lio.load_mrc(density_path)
        assert rec.shape[:2] == density.shape[:2]

        with mrcfile.open(rec_path, permissive=True) as mrc:
            assert tuple(mrc.voxel_size.tolist()) == (10.0, 10.0, 10.0)

    @pytest.mark.skipif(
        shutil.which("tilt") is None, reason="requires IMOD's tilt"
    )
    def test_commands_default(self, tmp_path, gaussian_tem):
        density_path = self._tiny_density(tmp_path)
        rec_path = tmp_path / "rec.mrc"

        result = run_tem(
            density_path,
            tmp_path / "render.json",
            gaussian_tem,
            10.0,
            tmp_path / "tem_work",
            3,
            1,
            mics_path=None,
            rec_path=rec_path,
        )

        assert len(result.commands) == 1
        argv = result.commands[0]
        assert argv[0] == "tilt"
        assert argv[argv.index("-RADIAL") + 1] == "0.35,0.035"
        labels = _mrc_labels(rec_path)
        assert any("ctfflip=0" in x and "recon=wbp" in x for x in labels)

    @pytest.mark.skipif(
        shutil.which("tilt") is None or shutil.which("ctfphaseflip") is None,
        reason="requires IMOD's tilt and ctfphaseflip",
    )
    def test_commands_ctf_flip(self, tmp_path, gaussian_tem):
        density_path = self._tiny_density(tmp_path)
        rec_path = tmp_path / "rec.mrc"
        flip_tem = _flip_tem(gaussian_tem, tmp_path / "flip.tem")

        result = run_tem(
            density_path,
            tmp_path / "render.json",
            flip_tem,
            10.0,
            tmp_path / "tem_work",
            3,
            1,
            mics_path=None,
            rec_path=rec_path,
        )

        assert len(result.commands) == 2
        assert result.commands[0][0] == "ctfphaseflip"
        tilt = result.commands[1]
        assert tilt[0] == "tilt"
        assert Path(tilt[tilt.index("-input") + 1]).name == "flipped_mics.mrc"
        labels = _mrc_labels(rec_path)
        assert any("ctfflip=1" in x and "recon=wbp" in x for x in labels)

    def test_commands_empty_without_rec(self, tmp_path, gaussian_tem):
        density_path = self._tiny_density(tmp_path)

        result = run_tem(
            density_path,
            tmp_path / "render.json",
            gaussian_tem,
            10.0,
            tmp_path / "tem_work",
            3,
            1,
            mics_path=tmp_path / "mics.mrc",
            rec_path=None,
        )

        assert result.commands == []

    def test_physics_mode(self, tmp_path):
        density_path = self._tiny_density(tmp_path)
        record_path = _write_physics_record(tmp_path)
        mics_path = tmp_path / "mics.mrc"
        has_tilt = shutil.which("tilt") is not None
        rec_path = tmp_path / "rec.mrc" if has_tilt else None

        result = run_tem(
            density_path,
            record_path,
            DEFAULT_TEM,
            10.0,
            tmp_path / "tem_work",
            3,
            1,
            mics_path=mics_path,
            rec_path=rec_path,
        )

        assert mics_path.exists()
        mics = lio.load_mrc(mics_path)
        assert mics.shape[-1] == 41
        assert result.snr > 0.0
        assert result.noise_mode == "physics"

        if has_tilt:
            assert rec_path.exists()
            rec = lio.load_mrc(rec_path)
            density = lio.load_mrc(density_path)
            assert rec.shape[:2] == density.shape[:2]

    def test_reproducible(self, tmp_path, gaussian_tem):
        density_path = self._tiny_density(tmp_path)

        mics_a = tmp_path / "a" / "mics.mrc"
        mics_b = tmp_path / "b" / "mics.mrc"
        mics_a.parent.mkdir()
        mics_b.parent.mkdir()

        for mics_path, work_dir in (
            (mics_a, tmp_path / "a" / "tem_work"),
            (mics_b, tmp_path / "b" / "tem_work"),
        ):
            run_tem(
                density_path,
                tmp_path / "render.json",
                gaussian_tem,
                10.0,
                work_dir,
                3,
                1,
                mics_path=mics_path,
                rec_path=None,
            )

        assert _mrc_bytes_without_labels(mics_a) == (
            _mrc_bytes_without_labels(mics_b)
        )

        with mrcfile.open(mics_a, permissive=True) as mrc_a:
            labels_a = [bytes(label) for label in mrc_a.header.label]
        with mrcfile.open(mics_b, permissive=True) as mrc_b:
            labels_b = [bytes(label) for label in mrc_b.header.label]
        assert labels_a[1:] == labels_b[1:]
        assert labels_a[1].startswith(b"polnet tem: mode=gaussian")


@pytest.fixture
def render_tomos_config(tmp_path):
    """Return a ``folders``/``global``/``render`` config for ``render_tomos``.

    Builds the same tiny sphere + MT tomogram as
    ``test_render_engine.py``'s ``rendered_tomo_dir`` fixture, under
    ``folders.output``, then symlinks ``templates`` onto the repo's
    real template registry so ``render_tomos``'s own registry load
    (mirroring ``gen_tomos``) resolves the real ``6dpv_dimer_tails``
    atoms.
    """
    random.seed(42)
    np.random.seed(42)

    data_path = tmp_path / "data"
    (data_path / "in_mbs").mkdir(parents=True)
    (data_path / "in_flms").mkdir(parents=True)
    _write_config(data_path / "in_mbs" / "sphere.mbs", LIPID_SPHERE_PARAMS)
    _write_config(data_path / "in_flms" / "mt.flms", dict(MT_PARAMS))
    (data_path / "templates").symlink_to(
        REPO_ROOT / "data" / "templates", target_is_directory=True
    )

    from polnet.templates import Registry

    registry = Registry.load(data_path / "templates" / "registry.yaml")

    out_dir = tmp_path / "output"
    tomo_dir = out_dir / "Tomo001"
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

    config_path = tmp_path / "config.yaml"
    config = {
        "folders": {
            "root": str(tmp_path),
            "input": "data",
            "output": "output",
        },
        "global": {"seed": 42},
        "render": {
            "outputs": ["density"],
            "v_size": 10.0,
            "device": "cpu",
        },
    }
    config_path.write_text(yaml.safe_dump(config))
    return config_path, out_dir


# In the slow set (on-demand, no CI: run by hand before a change to the
# render or the TEM stage): each test builds and renders its own tiny
# sample, ~5.5 s alone and up to ~40 s in a default run whose workers
# share the GPU. TestRunTem (the TEM step on its own) stays in the
# default run.
@pytest.mark.slow
class TestRenderTomosEndToEnd:
    """``pipeline.render_tomos`` on the tiny render sample."""

    def test_density_and_render_record_written(self, render_tomos_config):
        config_path, out_dir = render_tomos_config
        with open(config_path, "r", encoding="utf-8") as fh:
            config = yaml.safe_load(fh)

        render_tomos(config, overrides={}, tomo=None)

        tomo_dir = out_dir / "Tomo001"
        den_path = tomo_dir / "tomo_001_den_10A.mrc"
        render_path = tomo_dir / "tomo_001_render_10A.json"

        assert den_path.exists()
        assert render_path.exists()

        record = motif_sidecar.read_sidecar(render_path)
        assert record["snr"] is None

    def test_mics_record_keys(self, render_tomos_config):
        config_path, out_dir = render_tomos_config
        with open(config_path, "r", encoding="utf-8") as fh:
            config = yaml.safe_load(fh)

        data_path = config_path.parent / "data"
        (data_path / "in_tem").mkdir(parents=True, exist_ok=True)
        shutil.copy(DEFAULT_TEM, data_path / "in_tem" / "default.tem")

        render_tomos(
            config,
            overrides={
                "outputs": ["density", "mics"],
                "tem": "in_tem/default.tem",
            },
            tomo=None,
        )

        tomo_dir = out_dir / "Tomo001"
        render_path = tomo_dir / "tomo_001_render_10A.json"
        record = motif_sidecar.read_sidecar(render_path)

        for key in ("snr", "noise_mode", "tilt_angles", "tem_params"):
            assert key in record

        assert record["noise_mode"] == "physics"
        assert len(record["tilt_angles"]) == 41
        assert record["tem_params"]["DOSE_E_PER_A2"] == 120
        assert record["output_files"]["mics"] == "tomo_001_mics_10A.mrc"

        mics_path = tomo_dir / record["output_files"]["mics"]
        with mrcfile.open(mics_path, permissive=True) as mrc:
            labels = [
                label.decode("utf-8", "ignore").strip()
                for label in mrc.header.label
            ]
        assert any(label.startswith("polnet tem:") for label in labels)

    @pytest.mark.skipif(
        shutil.which("tilt") is None or shutil.which("ctfphaseflip") is None,
        reason="requires IMOD's tilt and ctfphaseflip",
    )
    @pytest.mark.parametrize("flip", [False, True])
    def test_rec_commands_record(self, render_tomos_config, flip):
        config_path, out_dir = render_tomos_config
        with open(config_path, "r", encoding="utf-8") as fh:
            config = yaml.safe_load(fh)

        tem_dir = config_path.parent / "data" / "in_tem"
        tem_dir.mkdir(parents=True, exist_ok=True)
        tem_file = tem_dir / "default.tem"
        if flip:
            _flip_tem(DEFAULT_TEM, tem_file)
        else:
            shutil.copy(DEFAULT_TEM, tem_file)

        render_tomos(
            config,
            overrides={
                "outputs": ["density", "mics", "rec"],
                "tem": "in_tem/default.tem",
            },
            tomo=None,
        )

        render_path = out_dir / "Tomo001" / "tomo_001_render_10A.json"
        record = motif_sidecar.read_sidecar(render_path)

        commands = record["tem_commands"]
        assert len(commands) == (2 if flip else 1)
        for argv in commands:
            assert isinstance(argv, list)
            assert all(isinstance(x, str) for x in argv)
        assert commands[-1][0] == "tilt"
        if flip:
            assert commands[0][0] == "ctfphaseflip"
        assert record["tem_params"]["RECON_RADIAL"] == [0.35, 0.035]
