"""Unit tests for the ``polnet.tem.recon`` options, IMOD mocked out."""

import types

import numpy as np
import pytest

from polnet.tem import recon
from polnet.utils import lio


@pytest.fixture
def fake_imod(monkeypatch):
    """Record argv; make ``tilt`` leave a fake ``rec_imod.mrc``."""
    calls = []

    def fake_run(cmd, stdout=None, stderr=None, check=False):
        calls.append(list(cmd))
        if cmd[0] == recon.IMOD_CMD_TILT:
            out = cmd[cmd.index("-output") + 1]
            lio.write_mrc(np.zeros((4, 3, 2), dtype=np.float32), out)
        return types.SimpleNamespace(returncode=0)

    monkeypatch.setattr(recon.shutil, "which", lambda name: "/fake/" + name)
    monkeypatch.setattr(recon.subprocess, "run", fake_run)
    return calls


def _run(tmp_path, options=None, microscope=None):
    angles = np.array([-30.0, 0.0, 30.0])
    stack = np.zeros((3, 8, 8), dtype=np.float32)
    return recon.reconstruct(
        stack,
        angles,
        5.0,
        2,
        tmp_path / "work",
        tmp_path / "rec.mrc",
        options=options,
        microscope=microscope,
    )


def _flag(cmd, name, n=1):
    i = cmd.index(name)
    return cmd[i + 1 : i + 1 + n]


def test_default_argv_has_radial_and_no_sirt(fake_imod, tmp_path):
    commands = _run(tmp_path)
    assert commands == fake_imod
    assert len(commands) == 1
    assert _flag(commands[0], "-RADIAL") == ["0.35,0.035"]
    assert "-FakeSIRTiterations" not in commands[0]


def test_sirt_iters_adds_flag(fake_imod, tmp_path):
    commands = _run(tmp_path, recon.ReconOptions(sirt_iters=30))
    assert _flag(commands[0], "-FakeSIRTiterations") == ["30"]


def test_ctf_flip_runs_two_commands(fake_imod, tmp_path):
    mic = recon.Microscope(
        defocus_A=40000.0,
        voltage_kV=300.0,
        cs_mm=2.7,
        amplitude_contrast=0.07,
        phase_shift_deg=0.0,
    )
    opts = recon.ReconOptions(
        ctf_flip=True,
        ctf_flip_defocus_tol_nm=40,
        ctf_flip_interp_width_px=12,
    )
    commands = _run(tmp_path, opts, mic)
    assert len(commands) == 2
    flip, tilt = commands
    work = tmp_path / "work"
    assert flip[0] == "ctfphaseflip"
    assert _flag(flip, "-InputStack") == [str(work / "contrast_mics.mrc")]
    assert _flag(flip, "-OutputFileName") == [str(work / "flipped_mics.mrc")]
    assert _flag(flip, "-AngleFile") == [str(work / "tangs.tlt")]
    assert _flag(flip, "-DefocusFile") == [str(work / "series.defocus")]
    assert float(_flag(flip, "-PixelSize")[0]) == pytest.approx(0.5)
    assert _flag(flip, "-Voltage") == ["300"]
    assert float(_flag(flip, "-SphericalAberration")[0]) == 2.7
    assert float(_flag(flip, "-AmplitudeContrast")[0]) == 0.07
    assert float(_flag(flip, "-PhaseShiftInDegrees")[0]) == 0.0
    assert _flag(flip, "-DefocusTol") == ["40"]
    assert _flag(flip, "-InterpolationWidth") == ["12"]
    assert tilt[0] == "tilt"
    assert _flag(tilt, "-input") == [str(work / "flipped_mics.mrc")]
    row = (work / "series.defocus").read_text().split("\n")
    assert [r for r in row if r] == ["1 3 -30.00 30.00 4000.00"]


def test_ctf_flip_without_microscope_raises(fake_imod, tmp_path):
    with pytest.raises(ValueError):
        _run(tmp_path, recon.ReconOptions(ctf_flip=True))
    assert fake_imod == []


def test_summary_strings():
    assert (
        recon.ReconOptions().summary()
        == "recon=wbp radial=0.35,0.035 ctfflip=0"
    )
    assert (
        recon.ReconOptions(sirt_iters=30).summary()
        == "recon=sirt30 radial=0.35,0.035 ctfflip=0"
    )
    assert (
        recon.ReconOptions(ctf_flip=True).summary()
        == "recon=wbp radial=0.35,0.035 ctfflip=1"
    )


def test_post_filter_not_implemented(fake_imod, tmp_path):
    with pytest.raises(NotImplementedError, match="post_filter"):
        _run(tmp_path, recon.ReconOptions(post_filter="x"))


def test_defocus_file_without_angles_raises_and_writes_nothing(tmp_path):
    path = tmp_path / "series.defocus"
    with pytest.raises(ValueError, match="at least one tilt angle"):
        recon.write_defocus_file([], 25000.0, path)
    assert not path.exists()


def test_defocus_file_row_spans_the_sorted_angles(tmp_path):
    path = tmp_path / "series.defocus"
    recon.write_defocus_file([10.0, -20.0, 0.0], 25000.0, path)
    assert path.read_text(encoding="utf-8") == "1 3 -20.00 10.00 2500.00\n"
