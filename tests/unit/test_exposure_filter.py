"""Unit tests for the exposure filter of the TEM stage."""

import numpy as np

from polnet.tem import physics
from polnet.tem.acquire import simulate
from polnet.tem.detector import build_tilt_scheme
from polnet.tem.tem_file import TEMFile, validate_tem_params
from polnet.utils import lio
from tests.conftest import REPO_ROOT

DEFAULT_TEM = REPO_ROOT / "data" / "in_tem" / "default.tem"
V_SIZE = 10.0
ICE_LEVEL = 0.3109
PHYSICAL = {"ice_level": ICE_LEVEL, "slab_thickness_A": 160.0}


def _params(**changes) -> dict:
    tem = validate_tem_params(TEMFile().load(DEFAULT_TEM))
    tem.update(changes)
    return tem


def _flat(n=128, nz=16) -> np.ndarray:
    return np.full((n, n, nz), ICE_LEVEL, dtype=np.float32)


def _run(tmp_path, name, params, n=32):
    result = simulate(
        _flat(n),
        V_SIZE,
        params,
        np.random.default_rng(0),
        tmp_path,
        tmp_path / f"mics_{name}.mrc",
        None,
        physical=PHYSICAL,
    )
    return result, lio.load_mrc(tmp_path / f"mics_{name}.mrc")


def test_none_is_bit_identical_to_the_absent_key(tmp_path):
    base = _params(TILT_ANGS_RG=[-6, 6], TILT_ANGS_STEP=3)
    assert base["EXPOSURE_FILTER"] == "none"
    absent = TEMFile().load(DEFAULT_TEM)
    absent.pop("EXPOSURE_FILTER", None)
    absent = validate_tem_params(absent)
    absent["TILT_ANGS_RG"] = [-6, 6]
    absent["TILT_ANGS_STEP"] = 3
    _, a = _run(tmp_path, "a", base)
    _, b = _run(tmp_path, "b", absent)
    assert np.array_equal(a, b)


def test_weight_is_one_at_zero_dose_and_matches_the_integral():
    k = np.array([0.0, 0.01, 0.05, 0.2, 0.5])
    assert np.allclose(physics.exposure_filter_weight(k, 0.0, 0.0), 1.0)
    assert np.allclose(physics.exposure_filter_weight(k, 0.0, 1e-12), 1.0)
    for kk in (0.02, 0.1, 0.4):
        d = np.linspace(20.0, 23.0, 200001)
        nc = physics.critical_exposure_e_a2(kk)
        f = np.exp(-d / (2.0 * nc))
        numeric = np.sum((f[1:] + f[:-1]) / 2 * np.diff(d)) / 3.0
        closed = physics.exposure_filter_weight(np.array([kk]), 20.0, 23.0)
        assert abs(closed[0] - numeric) < 1e-8
    assert physics.exposure_filter_weight(np.array([0.0]), 5.0, 8.0)[0] == 1.0


def _hf_power_over_mean(stack_view: np.ndarray) -> float:
    spec = np.abs(np.fft.fft2(stack_view - stack_view.mean())) ** 2
    spec /= stack_view.size
    ky = np.fft.fftfreq(stack_view.shape[0])[:, None]
    kx = np.fft.fftfreq(stack_view.shape[1])[None, :]
    k = np.sqrt(kx**2 + ky**2)
    band = (k >= 0.4) & (k <= 0.5)
    return float(spec[band].mean() / stack_view.mean())


def test_floor_falls_as_w_squared_at_first_and_last_view(tmp_path):
    kw = dict(
        TILT_ANGS_RG=[-60, 60],
        TILT_ANGS_STEP=2,
        TILT_SCHEME="dose_symmetric",
        MTF_SIGMA_PX=0.0,
        DOSE_E_PER_A2=120.0,
        MALIGN_MIN=0,
        MALIGN_MAX=0,
        MALIGN_SG=0,
    )
    off = _params(**kw)
    on = _params(EXPOSURE_FILTER="grant_grigorieff", **kw)
    res_off, s_off = _run(tmp_path, "off", off, n=256)
    res_on, s_on = _run(tmp_path, "on", on, n=256)
    n_tilts = len(res_on.tilt_angles)
    assert n_tilts == 61
    _, acq = build_tilt_scheme(-60, 60, 2, "dose_symmetric")
    dose_tilt = 120.0 / n_tilts
    ky = np.fft.fftfreq(256)[:, None]
    kx = np.fft.fftfreq(256)[None, :]
    band = (np.sqrt(kx**2 + ky**2) >= 0.4) & (np.sqrt(kx**2 + ky**2) <= 0.5)
    for order in (0, n_tilts - 1):
        idx = int(acq[order])
        k_ax = np.sqrt(kx**2 + ky**2) / V_SIZE
        w = physics.exposure_filter_weight(
            k_ax, order * dose_tilt, (order + 1) * dose_tilt
        )
        expected = float(np.mean(w[band] ** 2))
        ratio = _hf_power_over_mean(s_on[..., idx]) / (
            _hf_power_over_mean(s_off[..., idx])
        )
        assert abs(ratio / expected - 1.0) < 0.05


def test_record_lists_nyquist_weight_decreasing_with_acquisition(tmp_path):
    params = _params(
        EXPOSURE_FILTER="grant_grigorieff",
        TILT_ANGS_RG=[-60, 60],
        TILT_ANGS_STEP=6,
    )
    result, _ = _run(tmp_path, "r", params)
    rec = result.exposure_filter
    assert rec["key"] == "grant_grigorieff"
    _, acq = build_tilt_scheme(-60, 60, 6, "dose_symmetric")
    w = np.array(rec["weight_nyquist"])[acq]
    assert len(w) == 21
    assert np.all(np.diff(w) < 0)
    assert np.all(np.array(rec["weight_30A"])[acq] >= w)
