"""Integration test for ``polnet.tem.recon``, gated on IMOD ``tilt``."""

import shutil

import mrcfile
import numpy as np
import pytest

from polnet.tem import recon
from polnet.tem.ctf import apply_ctf
from polnet.tem.project import project
from polnet.utils import lio


@pytest.mark.skipif(
    shutil.which("tilt") is None, reason="requires IMOD's tilt"
)
def test_reconstruct_centres_a_gaussian_ball(tmp_path):
    nx, ny, nz = 48, 48, 24
    v_size = 10.0
    xg, yg, zg = np.meshgrid(
        np.arange(nx), np.arange(ny), np.arange(nz), indexing="ij"
    )
    cx, cy, cz = (nx - 1) / 2.0, (ny - 1) / 2.0, (nz - 1) / 2.0
    r2 = (xg - cx) ** 2 + (yg - cy) ** 2 + (zg - cz) ** 2
    volume = np.exp(-r2 / (2 * (nz / 6.0) ** 2)).astype(np.float32)

    angles = np.arange(-60, 61, 3, dtype=np.float64)
    stack = project(volume, angles, v_size)

    means = stack.mean(axis=(1, 2), keepdims=True)
    contrast = -(stack - means)

    rec_path = tmp_path / "rec.mrc"
    recon.reconstruct(
        contrast, angles, v_size, nz, tmp_path / "tem_work", rec_path
    )

    rec = lio.load_mrc(rec_path)
    assert rec.shape == (nx, ny, nz)

    with mrcfile.open(rec_path, permissive=True) as mrc:
        assert tuple(mrc.voxel_size.tolist()) == (v_size, v_size, v_size)

    min_idx = np.unravel_index(np.argmin(rec), rec.shape)
    center = np.array([cx, cy, cz])
    assert np.linalg.norm(np.array(min_idx) - center) <= 2.0


_NEEDS_FLIP = pytest.mark.skipif(
    shutil.which("tilt") is None or shutil.which("ctfphaseflip") is None,
    reason="requires IMOD's tilt and ctfphaseflip",
)

_MICROSCOPE = recon.Microscope(
    defocus_A=40000.0,
    voltage_kV=300.0,
    cs_mm=2.7,
    amplitude_contrast=0.07,
)


def _blob_ctf_stack():
    """CTF-modulated contrast stack of a centred Gaussian blob."""
    nx, ny, nz = 160, 160, 32
    v_size = 5.0
    xg, yg, zg = np.meshgrid(
        np.arange(nx), np.arange(ny), np.arange(nz), indexing="ij"
    )
    cx, cy, cz = (nx - 1) / 2.0, (ny - 1) / 2.0, (nz - 1) / 2.0
    sigma = 10.0 / v_size
    r2 = (xg - cx) ** 2 + (yg - cy) ** 2 + (zg - cz) ** 2
    volume = np.exp(-r2 / (2 * sigma**2)).astype(np.float32)

    angles = np.arange(-60, 61, 3, dtype=np.float64)
    stack = project(volume, angles, v_size)
    filtered = np.stack(
        [
            apply_ctf(
                img,
                tilt_angle_deg=ang,
                v_size=v_size,
                defocus_A=_MICROSCOPE.defocus_A,
                voltage_kv=_MICROSCOPE.voltage_kV,
                cs_mm=_MICROSCOPE.cs_mm,
                amplitude_contrast=_MICROSCOPE.amplitude_contrast,
                strip_count=1,
                b_factor=0.0,
            )
            for img, ang in zip(stack, angles)
        ]
    ).astype(np.float32)
    means = filtered.mean(axis=(1, 2), keepdims=True)
    return -(filtered - means), angles, v_size, nz


def _ringing_ratio(rec):
    """``|first negative lobe| / peak`` of the central x profile.

    The profile is oriented so that its largest-magnitude value (the
    blob) is positive: the contrast stack is ``-(proj - mean)`` and
    the CTF may flip signs, so the sign is taken from the data, and
    the same rule is applied to both reconstructions.
    """
    nx, ny, nz = rec.shape
    prof = rec[:, ny // 2, nz // 2].astype(np.float64)
    prof = prof - np.median(prof[:8])
    if prof[np.argmax(np.abs(prof))] < 0:
        prof = -prof
    peak_i = int(np.argmax(prof))
    tail = prof[peak_i:]
    neg = np.nonzero(tail < 0)[0]
    first = neg[0]
    stop = np.nonzero(tail[first:] >= 0)[0]
    end = first + stop[0] if stop.size else len(tail)
    lobe = tail[first:end]
    return float(-lobe.min() / prof[peak_i])


@_NEEDS_FLIP
def test_phase_flip_reduces_ringing_and_sirt_changes_filter(tmp_path):
    contrast, angles, v_size, nz = _blob_ctf_stack()

    wbp_path = tmp_path / "wbp.mrc"
    recon.reconstruct(contrast, angles, v_size, nz, tmp_path / "w0", wbp_path)
    flip_path = tmp_path / "flip.mrc"
    commands = recon.reconstruct(
        contrast,
        angles,
        v_size,
        nz,
        tmp_path / "w1",
        flip_path,
        options=recon.ReconOptions(ctf_flip=True),
        microscope=_MICROSCOPE,
    )
    assert [c[0] for c in commands] == ["ctfphaseflip", "tilt"]
    sirt_path = tmp_path / "sirt.mrc"
    recon.reconstruct(
        contrast,
        angles,
        v_size,
        nz,
        tmp_path / "w2",
        sirt_path,
        options=recon.ReconOptions(sirt_iters=30),
    )

    wbp = lio.load_mrc(wbp_path)
    flipped = lio.load_mrc(flip_path)
    sirt = lio.load_mrc(sirt_path)

    # The flipped reconstruction rings less.
    r_wbp = _ringing_ratio(wbp)
    r_flip = _ringing_ratio(flipped)
    print(f"ringing ratio: unflipped {r_wbp:.4f}, flipped {r_flip:.4f}")
    assert r_flip < r_wbp

    # SIRT-like iterations attenuate high frequencies faster.
    def radial_power(vol):
        vol = vol - vol.mean()
        p = np.abs(np.fft.fftn(vol)) ** 2
        f = [np.fft.fftfreq(n) for n in vol.shape]
        fx, fy, fz = np.meshgrid(*f, indexing="ij")
        return p, np.sqrt(fx**2 + fy**2 + fz**2) / 0.5

    p_wbp, q = radial_power(wbp)
    p_sirt, _ = radial_power(sirt)

    def band(p, lo, hi):
        m = (q >= lo) & (q < hi)
        return p[m].mean()

    low = band(p_sirt, 0.25, 0.5) / band(p_wbp, 0.25, 0.5)
    high = band(p_sirt, 0.5, 1.0) / band(p_wbp, 0.5, 1.0)
    print(f"SIRT/WBP power ratio: 0.25-0.5 Nyq {low:.4g}, 0.5-1 {high:.4g}")
    assert low > high
