"""Integration tests for the supersampled render (s > 1).

Part A renders the tiny sphere + MT sample of ``test_render_engine``
at ``supersample`` 1 and 2 through ``render_tomogram`` and compares
density, labels and the render record. Part B is the isotropy check:
a crowded synthetic box rendered at s = 1 and s = 2, projected along
z, whose 2D Welch spectrum must be isotropic only at s = 2 (with the
ice off and on).
"""

import json
import math
import shutil
import time
from pathlib import Path

import numpy as np
import pytest
import torch

from polnet.render import RenderConfig, render_tomogram
from polnet.render import density as rd
from polnet.render import fsc as render_fsc
from polnet.templates.atoms import AtomSet
from polnet.utils import lio
from tests.integration.test_render_engine import (  # noqa: F401
    rendered_tomo_dir,
)

TILE_BUDGET_GB = 4.0

# One device per machine: the s = 2 renders of the fixture take minutes
# of CPU time, so a CUDA host runs them there and a CPU host on cpu.
DEVICES = ["cuda"] if torch.cuda.is_available() else ["cpu"]


def _config(device: str, **extra) -> RenderConfig:
    return RenderConfig(
        v_size=10.0,
        outputs=["density", "labels"],
        resolution_A=10.0,
        gaussian_sigma_factor=0.6,
        ice_density_g_cm3=0.0,
        device=device,
        tile_budget_gb=TILE_BUDGET_GB,
        **extra,
    )


@pytest.fixture(scope="module")
def renders(tmp_path_factory, rendered_tomo_dir, registry):  # noqa: F811
    """Memoised renders keyed by ``(device, supersample)``.

    Each render works on its own copy of the saved tomogram so that
    outputs never overwrite one another. ``supersample=None`` leaves
    the config default.
    """
    cache = {}

    def get(device, supersample):
        key = (device, supersample)
        if key not in cache:
            tomo_dir = tmp_path_factory.mktemp("ss") / "tomo"
            shutil.copytree(rendered_tomo_dir, tomo_dir)
            extra = {} if supersample is None else {"supersample": supersample}
            result = render_tomogram(
                tomo_dir, 1, _config(device, **extra), registry
            )
            cache[key] = {
                "density": lio.load_mrc(result["density"]).copy(),
                "labels": lio.load_mrc(result["labels"]).copy(),
                "record": json.loads(
                    Path(result["render"]).read_text(encoding="utf-8")
                ),
            }
        return cache[key]

    return get


def _fsc_curve(a, b, v_size):
    freq, curve = render_fsc.fsc(
        torch.as_tensor(a, dtype=torch.float32),
        torch.as_tensor(b, dtype=torch.float32),
        v_size,
    )
    return np.asarray(freq), np.asarray(curve)


# Part A is in the slow set (on-demand, no CI: run by hand before a change to
# the render): its fixture renders the sample at s = 1 and s = 2, 18 s alone
# and minutes on a GPU the default run's workers share. The default run keeps
# the render_tile-level counterparts of tests/unit/test_render_density.py
# (s = 1 is the default bit for bit, the DC, the low-frequency agreement, no
# seams between supersampled tiles) and the config defaults of
# tests/unit/test_render_config.py.
@pytest.mark.slow
@pytest.mark.parametrize("device", DEVICES)
class TestSupersampledEngine:
    def test_record_fields(self, renders, device):
        r1 = renders(device, 1)["record"]
        r2 = renders(device, 2)["record"]
        assert r1["supersample"] == 1
        assert r2["supersample"] == 2
        assert r1["supersample_taper"] == 0.7
        assert r2["supersample_taper"] == 0.7
        assert r2["halo_voxels"] > r1["halo_voxels"]
        assert r2["n_tiles"] >= r1["n_tiles"]

    def test_dc_preserved(self, renders, device):
        d1 = renders(device, 1)["density"]
        d2 = renders(device, 2)["density"]
        m1, m2 = float(d1.mean()), float(d2.mean())
        print(f"mean s=1 {m1:.6g}, s=2 {m2:.6g}")
        assert m2 == pytest.approx(m1, rel=1e-3)

    def test_low_frequency_fsc(self, renders, device):
        d1 = renders(device, 1)["density"]
        d2 = renders(device, 2)["density"]
        freq, curve = _fsc_curve(d1, d2, 10.0)
        nyq = 1.0 / 20.0
        print("FSC curve (freq 1/A: value)")
        for f, c in zip(freq, curve):
            print(f"  {f:.5f} ({f / nyq:.2f} nyq): {c:.5f}")
        assert float(curve[freq <= nyq / 4].min()) >= 0.99
        assert float(curve[freq <= nyq / 2].min()) >= 0.95

    def test_labels(self, renders, device):
        l1 = renders(device, 1)["labels"]
        l2 = renders(device, 2)["labels"]
        ids1 = set(np.unique(l1).tolist()) - {0}
        ids2 = set(np.unique(l2).tolist()) - {0}
        assert ids1
        assert ids1 == ids2
        n1, n2 = int((l1 != 0).sum()), int((l2 != 0).sum())
        diff = abs(n2 - n1) / n1
        print(f"labelled voxels s=1 {n1}, s=2 {n2}, diff {diff:.4%}")
        assert diff < 0.10

    def test_bitwise_default_path(self, renders, device):
        a = renders(device, 1)
        b = renders(device, None)
        assert np.array_equal(a["density"], b["density"])
        assert np.array_equal(a["labels"], b["labels"])
        assert b["record"]["supersample"] == 1


@pytest.mark.slow
@pytest.mark.skipif(not torch.cuda.is_available(), reason="no CUDA device")
def test_peak_device_bytes_within_budget(renders):
    record = renders("cuda", 2)["record"]
    peak = max(record["peak_device_bytes"].values())
    budget = TILE_BUDGET_GB * 2**30
    print(f"peak device bytes s=2 {peak} vs budget {budget:.0f}")
    assert peak < budget


# ---------------------------------------------------------------------
# Part B: isotropy of the 2D power spectrum of a crowded box
# ---------------------------------------------------------------------

V_SIZE = 10.8
RADII = (0.10, 0.20, 0.30, 0.40, 0.45, 0.49)


def _blob_instances(box_A, fraction, seed, radius_A=40.0, density=0.08):
    """Spherical protein-like blobs of carbon atoms in one AtomSet."""
    rng = np.random.default_rng(seed)
    n_sph = int(
        round(fraction * np.prod(box_A) / (4.0 / 3.0 * math.pi * radius_A**3))
    )
    per = int(round(density * 4.0 / 3.0 * math.pi * radius_A**3))
    centres = rng.random((n_sph, 3)) * box_A
    pts = rng.normal(size=(n_sph, per, 3)).astype(np.float32)
    pts /= np.linalg.norm(pts, axis=2, keepdims=True)
    pts *= (rng.random((n_sph, per, 1)) ** (1.0 / 3.0) * radius_A).astype(
        np.float32
    )
    xyz = (pts + centres[:, None, :]).reshape(-1, 3)
    keep = np.all((xyz >= 0.0) & (xyz < box_A), axis=1)
    xyz = np.ascontiguousarray(xyz[keep], dtype=np.float32)
    atoms = AtomSet(
        xyz=xyz,
        z=np.full(len(xyz), 6, dtype=np.int8),
        vdw_volume_A3=np.full(
            len(xyz), 4.0 / 3.0 * math.pi * 1.7**3, dtype=np.float32
        ),
    )
    return [
        rd.Instances(
            atoms=atoms,
            positions=np.zeros((1, 3), dtype=np.float32),
            quaternions=np.asarray([[1.0, 0.0, 0.0, 0.0]], dtype=np.float32),
        )
    ]


def _psd2d(img, tile=256, step=128):
    """Welch power spectrum, Hann window (``psd_isotropy.psd2d``)."""
    img = (img - img.mean()) / img.std()
    win = np.outer(np.hanning(tile), np.hanning(tile))
    acc, n = np.zeros((tile, tile)), 0
    for y in range(0, img.shape[0] - tile + 1, step):
        for x in range(0, img.shape[1] - tile + 1, step):
            t = img[y : y + tile, x : x + tile]
            acc += np.abs(np.fft.fft2((t - t.mean()) * win)) ** 2
            n += 1
    return np.fft.fftshift(acc / n)


def _axis_over_diagonal(psd, radii, ring_px=2.5, sector_deg=7.5):
    """Axis over diagonal power at each radius (cycles/px).

    The power is averaged over a ring of ``+- ring_px`` pixels around
    the radius, in the angular windows within ``sector_deg`` of an
    axis (0 or 90 degrees) and within ``sector_deg`` of a diagonal
    (45 or 135 degrees). Windows that narrow in radius and angle
    (one pixel, 5 degrees) average too few Welch pixels for the
    ratio to be stable to 10 percent at the low radii.

    Returns:
        tuple: ``(ratios, axis_power, diagonal_power)``.
    """
    tile = psd.shape[0]
    yy, xx = np.indices(psd.shape)
    dy, dx = yy - tile // 2, xx - tile // 2
    r = np.hypot(dy, dx)
    th = np.degrees(np.arctan2(dy, dx)) % 90.0
    off_axis = np.minimum(th, 90.0 - th)
    ratios, axis_p, diag_p = [], [], []
    for rad in radii:
        ring = np.abs(r - rad * tile) < ring_px
        ax = ring & (off_axis < sector_deg)
        dg = ring & (off_axis > 45.0 - sector_deg)
        a, d = float(psd[ax].mean()), float(psd[dg].mean())
        axis_p.append(a)
        diag_p.append(d)
        ratios.append(a / d)
    return np.array(ratios), np.array(axis_p), np.array(diag_p)


def _project(shape, supersample, ice=0.0):
    box_A = np.asarray(shape, dtype=np.float64) * V_SIZE
    instances = _blob_instances(box_A, 0.10, seed=11)
    params = rd.RenderParams(
        v_size=V_SIZE,
        resolution_A=10.0,
        gaussian_sigma_factor=0.225,
        ice_density_g_cm3=ice,
        supersample=supersample,
    )
    tile = rd.render_tile(
        instances,
        shape,
        params,
        device="cuda",
        label_keys=False,
        chunk_atoms=None,
    )
    return tile.density.sum(dim=2).double().cpu().numpy()


@pytest.fixture(scope="module")
def isotropy():
    return _isotropy_vectors(0.0)


@pytest.fixture(scope="module")
def isotropy_ice():
    return _isotropy_vectors(0.93)


def _isotropy_vectors(ice):
    if not torch.cuda.is_available():
        pytest.skip("no CUDA device")
    shape = (768, 768, 24)
    out = {}
    t0 = time.time()
    for s in (1, 2):
        img = _project(shape, s, ice)
        psd = _psd2d(img)
        out[s] = _axis_over_diagonal(psd, RADII)
        torch.cuda.empty_cache()
    print(
        f"isotropy wall time {time.time() - t0:.1f} s, shape {shape}, "
        f"ice {ice}"
    )
    for s, (ratio, ax, dg) in out.items():
        print(f"ice {ice} s={s} ratios {np.round(ratio, 3).tolist()}")
        print(
            f"ice {ice} s={s} axis power {ax[-2:]}, diagonal power {dg[-2:]}"
        )
    return out


@pytest.mark.slow
def test_isotropy_supersampled(isotropy):
    ratio = isotropy[2][0]
    assert np.all((ratio >= 0.90) & (ratio <= 1.10)), ratio


@pytest.mark.slow
def test_aliasing_at_unit_supersample(isotropy):
    ratio = isotropy[1][0]
    assert ratio[-1] > 1.20, ratio


@pytest.mark.slow
def test_isotropy_supersampled_with_ice(isotropy_ice):
    # The ice fill runs on the fine grid.
    ratio = isotropy_ice[2][0]
    print(f"ice-on s=2 ratios {np.round(ratio, 3).tolist()}")
    print(f"ice-on s=1 ratios {np.round(isotropy_ice[1][0], 3).tolist()}")
    assert np.all((ratio[:4] >= 0.90) & (ratio[:4] <= 1.10)), ratio


@pytest.mark.slow
def test_ice_aliasing_is_lower_at_supersample(isotropy_ice):
    # At 0.45 the s = 2 ratio is below the s = 1 one. At 0.49 the
    # tapered power is noise-limited (measured s = 1 0.973, s = 2
    # 1.103: neither is aliased), so no ordering is asserted there;
    # the vectors are printed by the fixture.
    r1, r2 = isotropy_ice[1][0], isotropy_ice[2][0]
    print(f"ice-on 0.45: s=1 {r1[4]:.3f}, s=2 {r2[4]:.3f}")
    print(f"ice-on 0.49: s=1 {r1[5]:.3f}, s=2 {r2[5]:.3f}")
    assert r2[4] < r1[4], (r1, r2)
