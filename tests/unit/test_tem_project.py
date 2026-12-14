"""Unit tests for ``polnet.tem.project``."""

import shutil
import subprocess

import numpy as np
import pytest
import torch

from polnet.tem import project as proj
from polnet.utils import lio


def test_zero_tilt_matches_sum_along_z():
    rng = np.random.default_rng(0)
    volume = rng.random((24, 16, 12)).astype(np.float32)
    v_size = 2.0

    stack = proj.project(volume, [0.0], v_size)

    expected = volume.sum(axis=2).T * v_size
    np.testing.assert_allclose(stack[0], expected, rtol=1e-4)


def test_gaussian_ball_rotation_invariant_at_45_degrees():
    n = 32
    center = (n - 1) / 2.0
    # volume is (nx, ny, nz); build it directly in that order.
    xg, yg, zg = np.meshgrid(
        np.arange(n), np.arange(n), np.arange(n), indexing="ij"
    )
    r2 = (xg - center) ** 2 + (yg - center) ** 2 + (zg - center) ** 2
    volume = np.exp(-r2 / (2 * (n / 8.0) ** 2)).astype(np.float32)

    stack = proj.project(volume, [0.0, 45.0], v_size=1.0)

    diff = np.abs(stack[1] - stack[0])
    assert diff.max() <= 2e-2 * stack[0].max()


def test_constant_slab_central_ray_at_30_degrees():
    nx, ny, nz = 40, 8, 24
    volume = np.ones((nx, ny, nz), dtype=np.float32)
    v_size = 1.5

    stack = proj.project(volume, [30.0], v_size)

    expected = nz * v_size / np.cos(np.deg2rad(30.0))
    center_col = nx // 2
    got = stack[0, :, center_col]
    np.testing.assert_allclose(got, expected, rtol=1e-2)


@pytest.mark.skipif(
    shutil.which("xyzproj") is None, reason="IMOD xyzproj not on PATH"
)
def test_matches_xyzproj(tmp_path):
    rng = np.random.default_rng(0)
    nx, ny, nz = 40, 24, 16
    raw = rng.random((nx, ny, nz)).astype(np.float32)
    # Smooth the volume so IMOD's interpolation and ours agree well;
    # sigma=3.0 keeps adjacent z-planes correlated enough that
    # xyzproj's zero-tilt convention of dropping the first and last
    # z-plane of its ray (an IMOD-only quirk, unrelated to this
    # project's physics) does not noticeably move the correlation.
    from scipy.ndimage import gaussian_filter

    volume = gaussian_filter(raw, sigma=3.0).astype(np.float32)
    v_size = 1.0

    in_path = tmp_path / "in.mrc"
    out_path = tmp_path / "out.mrc"
    lio.write_mrc(volume, in_path, v_size)

    angles = [0.0, 20.0, -35.0]
    subprocess.run(
        [
            "xyzproj",
            "-inp",
            str(in_path),
            "-o",
            str(out_path),
            "-ax",
            "Y",
            "-ta",
            "0,20,-35",
            "-m",
            "2",
            # project() zero-pads outside the box; the
            # default xyzproj fills empty ray positions with the
            # volume's own mean instead, so tilted-angle comparisons
            # decorrelate near the box edges unless fill is pinned
            # to zero here.
            "-fill",
            "0",
        ],
        check=True,
        capture_output=True,
        text=True,
        cwd=tmp_path,
    )

    imod_stack = lio.load_mrc(out_path, no_saxes=False)  # (3, ny, nx)
    ours = proj.project(volume, angles, v_size)  # (3, ny, nx)

    correlations = []
    for idx in range(len(angles)):
        a = imod_stack[idx].ravel().astype(np.float64)
        b = ours[idx].ravel().astype(np.float64)
        corr = np.corrcoef(a, b)[0, 1]
        correlations.append(corr)
        print(f"xyzproj angle {angles[idx]}: correlation {corr:.6f}")
        assert (
            corr > 0.99
        ), f"angle {angles[idx]}: correlation {corr} not above 0.99"


@pytest.mark.parametrize(
    "device",
    ["cpu"] + (["cuda:0"] if torch.cuda.is_available() else []),
)
def test_czt_matches_padded_fft(device):
    nx, nz, chunk, w_len = 97, 5, 2, 256
    m_out = w_len // 2 + 1
    rng = np.random.default_rng(5)
    rows = rng.random((chunk, nz, nx)).astype(np.float32)
    rows_t = torch.from_numpy(rows).to(device)
    pad = 64
    fine = np.fft.rfft(rows, n=pad * w_len, axis=-1)
    grid = np.arange(fine.shape[-1])
    for cos_t in (1.0, 0.8, 0.6):
        ratio = complex(np.exp(-2j * np.pi * cos_t / w_len))
        plan = proj._czt_plan(nx, m_out, ratio, device)
        czt = proj._czt_rows(rows_t, plan).cpu().numpy()
        pos = np.arange(m_out) * cos_t * pad
        reference = np.empty_like(czt)
        for idx in np.ndindex(chunk, nz):
            spec = fine[idx]
            reference[idx] = np.interp(pos, grid, spec.real) + 1j * np.interp(
                pos, grid, spec.imag
            )
        peak = np.abs(reference).max()
        np.testing.assert_allclose(czt, reference, rtol=0, atol=1e-4 * peak)
        if cos_t == 1.0:
            np.testing.assert_allclose(
                czt,
                np.fft.rfft(rows, n=w_len, axis=-1),
                rtol=1e-5,
                atol=1e-5 * peak,
            )


@pytest.mark.parametrize(
    "nx, m_out",
    [
        (1, 1),
        (1, 2),
        (2, 2),
        (3, 2),
        (3, 3),
        (4, 5),
        (5, 5),
        (16, 17),
        (17, 17),
        (32, 33),
        (30, 59),
        (100, 129),
        (100, 130),
    ],
)
def test_czt_plan_pads_to_the_next_power_of_two(nx, m_out):
    """``L`` is ``_next_pow2(nx + m_out - 1)``: the least power of two."""
    n = nx + m_out - 1
    plan = proj._czt_plan(nx, m_out, np.exp(-2j * np.pi * 0.7 / n), "cpu")
    padded = plan["L"]
    assert padded == proj._next_pow2(n)
    assert plan["fft_v"].shape == (padded,)
    assert padded & (padded - 1) == 0
    assert padded >= n
    assert n == 1 or padded // 2 < n


def test_point_source_lands_at_u():
    nx, ny, nz = 128, 4, 32
    x0, z0 = 20, -7
    volume = np.zeros((nx, ny, nz), dtype=np.float32)
    volume[x0 + nx // 2, :, z0 + nz // 2] = 1.0
    # nx, nz even: the voxel sits at centred (x0 + 0.5, z0 + 0.5).
    cx, cz = x0 + nx // 2 - (nx - 1) / 2, z0 + nz // 2 - (nz - 1) / 2
    v_size = 1.7
    cols = np.arange(nx) - (nx - 1) / 2.0
    for angle in (0.0, 30.0, -45.0, 60.0):
        t = np.deg2rad(angle)
        row = proj.project(volume, [angle], v_size)[0, 1]
        u = cx * np.cos(t) + cz * np.sin(t)
        # The band-limited point rings, so use the signed centroid.
        assert (row * cols).sum() / row.sum() == pytest.approx(u, abs=0.05)
        # The row integral is the voxel mass (path 1/cos t times
        # du = cos t); the 1/d sinc tails cut by the crop leave
        # 0.4 percent at -45 degrees.
        assert row.sum() == pytest.approx(v_size, rel=1e-2)


def _gaussian_ball(n, centre, sigma):
    xg, yg, zg = np.meshgrid(
        np.arange(n[0]), np.arange(n[1]), np.arange(n[2]), indexing="ij"
    )
    r2 = (xg - centre[0]) ** 2 + (yg - centre[1]) ** 2 + (zg - centre[2]) ** 2
    return np.exp(-r2 / (2 * sigma**2)).astype(np.float32)


def test_gaussian_ball_analytic():
    n = (96, 48, 64)
    sigma, v_size = 5.0, 1.3
    # Off-centre ball: also checks the detector position.
    # Centre on a voxel, so the zero-tilt peak is the ball's amplitude.
    centre = (n[0] // 2 + 9, n[1] // 2, n[2] // 2 - 4)
    volume = _gaussian_ball(n, centre, sigma)
    zero = proj.project(volume, [0.0], v_size)[0]
    # Discrete amplitude from the zero-tilt peak, A sigma sqrt(2 pi).
    amp = zero.max() / (v_size * sigma * np.sqrt(2 * np.pi))
    peak = zero.max()
    cx, cz = centre[0] - (n[0] - 1) / 2.0, centre[2] - (n[2] - 1) / 2.0
    yy, uu = np.meshgrid(
        np.arange(n[1]) - centre[1],
        np.arange(n[0]) - (n[0] - 1) / 2.0,
        indexing="ij",
    )
    for angle in (0.0, 30.0, 51.0):
        t = np.deg2rad(angle)
        u0 = cx * np.cos(t) + cz * np.sin(t)
        rho2 = (uu - u0) ** 2 + yy**2
        expected = (
            amp
            * sigma
            * np.sqrt(2 * np.pi)
            * np.exp(-rho2 / (2 * sigma**2))
            * v_size
        )
        got = proj.project(volume, [angle], v_size)[0]
        np.testing.assert_allclose(got, expected, rtol=0, atol=1e-3 * peak)


def _psd2d(img, tile=256, step=128):
    """Welch-averaged, Hann-windowed, centred 2D power spectrum."""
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
    """Ratio of axis to diagonal power on rings of given radii."""
    tile = psd.shape[0]
    yy, xx = np.indices(psd.shape)
    dy, dx = yy - tile // 2, xx - tile // 2
    r = np.hypot(dy, dx)
    th = np.degrees(np.arctan2(dy, dx)) % 90.0
    off_axis = np.minimum(th, 90.0 - th)
    out = []
    for rad in radii:
        ring = np.abs(r - rad * tile) < ring_px
        ax = ring & (off_axis < sector_deg)
        dg = ring & (off_axis > 45.0 - sector_deg)
        out.append(psd[ax].mean() / psd[dg].mean())
    return out


def _kx_over_ky(psd, radii, ring_px=2.5, sector_deg=7.5):
    """Ring power near the kx axis over that near the ky axis."""
    tile = psd.shape[0]
    yy, xx = np.indices(psd.shape)
    dy, dx = yy - tile // 2, xx - tile // 2
    r = np.hypot(dy, dx)
    th = np.degrees(np.arctan2(dy, dx)) % 180.0
    near_kx = np.minimum(th, 180.0 - th) < sector_deg
    near_ky = np.abs(th - 90.0) < sector_deg
    out = []
    for rad in radii:
        ring = np.abs(r - rad * tile) < ring_px
        out.append(psd[ring & near_kx].mean() / psd[ring & near_ky].mean())
    return out


@pytest.mark.parametrize("angle", [30.0, 51.0])
def test_tilted_views_are_isotropic(angle):
    cuda = torch.cuda.is_available()
    shape = (1024, 1024, 128) if cuda else (512, 512, 64)
    # The CPU size has 9 tiles instead of 49, hence wider bands
    # (seeds 0, 1: ring 0.89 to 1.07, kx over ky 0.97 to 1.03).
    band = (0.95, 1.05) if cuda else (0.85, 1.10)
    kx_band = (0.90, 1.10) if cuda else (0.94, 1.06)
    device = "cuda:0" if cuda else "cpu"
    rng = np.random.default_rng(0)
    noise = rng.standard_normal(shape).astype(np.float32)
    view = proj.project(noise, [angle], 1.0, device)[0]
    radii = (0.30, 0.40, 0.45, 0.49)
    psd = _psd2d(view)
    for ratio in _axis_over_diagonal(psd, radii):
        assert band[0] <= ratio <= band[1]
    assert kx_band[0] <= np.mean(_kx_over_ky(psd, radii)) <= kx_band[1]


@pytest.mark.skipif(not torch.cuda.is_available(), reason="needs CUDA")
def test_budget_bounds_peak_memory():
    volume = np.random.default_rng(2).random((1900, 64, 370))
    volume = volume.astype(np.float32)
    torch.cuda.empty_cache()
    torch.cuda.reset_peak_memory_stats()
    proj.project(volume, [51.0], 10.8, "cuda:0", budget_gb=2.0)
    assert torch.cuda.max_memory_allocated() / 2**30 < 2.5
