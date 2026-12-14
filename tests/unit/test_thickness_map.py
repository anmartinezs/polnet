"""Unit tests for the thickness map of the TEM stage."""

import numpy as np
import pytest

from polnet.tem import physics
from polnet.tem.acquire import simulate
from polnet.tem.project import project
from polnet.tem.tem_file import TEMFile, validate_tem_params
from polnet.utils import lio
from tests.conftest import REPO_ROOT

V_SIZE = 10.0
SLAB_A = 1600.0
MFP_NM = 470.0
NX = NY = 64


def _field(theta, tmap):
    """Clean-ice count field of one view over a thickness map."""
    return physics.intensity0(
        theta,
        1.0,
        V_SIZE,
        physics.resample_thickness(tmap, theta),
        MFP_NM,
        1.0,
    )


def _wedge_map(w, dir_deg=0.0, nx=NX, ny=NY, slab=SLAB_A):
    return physics.thickness_map(
        (nx, ny), V_SIZE, slab, w, dir_deg, 0.0, 300.0, None
    )


def _log_slopes(i0_field):
    """Image-frame slopes of ``ln I0``: (across the tilt axis, along it).

    ``np.polyfit`` over the central columns and rows, per pixel. This is
    the diagnostic of the paper's measurement script.
    """
    ny, nx = i0_field.shape
    ln = np.log(i0_field)
    cols = np.arange(nx // 4, 3 * nx // 4)
    rows = np.arange(ny // 4, 3 * ny // 4)
    across = np.polyfit(cols, ln[ny // 2, cols], 1)[0]
    along = np.polyfit(rows, ln[rows, nx // 2], 1)[0]
    return across / V_SIZE, along / V_SIZE


@pytest.mark.parametrize("theta", [0.0, 30.0, -51.0])
@pytest.mark.parametrize("x0", [20, -12])
@pytest.mark.parametrize("nx", [64, 65])
def test_projector_convention_matches_the_resampler(theta, x0, nx):
    """A point at mid-plane specimen x lands where the resampler says.

    Measured: column ``nx // 2 + x0 cos(theta)``, the same for either
    sign of the angle, so the ray at column u crosses the mid-plane at
    ``nx // 2 + (u - nx // 2) / cos(theta)``.
    """
    nz = nx // 2
    vol = np.zeros((nx, 8, nz), dtype=np.float32)
    vol[nx // 2 + x0, 4, nz // 2] = 1.0
    row = project(vol, [theta], 1.0)[0][4]
    k = int(row.argmax())
    a, b, c = row[k - 1], row[k], row[k + 1]
    peak = k + 0.5 * (a - c) / (a - 2.0 * b + c)
    predicted = nx // 2 + x0 * np.cos(np.deg2rad(theta))
    # an odd box lands half a pixel high in the projector at every angle
    tol = 0.7 if nx % 2 == 0 else 1.0
    assert peak == pytest.approx(predicted, abs=tol)

    # The resampler inverts it: a map with a single marker column at x
    # is seen at the predicted image column.
    marker = np.zeros((4, nx), dtype=np.float32)
    marker[:, nx // 2 + x0] = 1.0
    seen = physics.resample_thickness(marker, theta)[0]
    assert seen.argmax() == pytest.approx(predicted, abs=1.0)


@pytest.mark.parametrize("theta", [0.0, 51.0, -51.0])
def test_wedge_resampling_follows_the_closed_form_and_clamps(theta):
    """``L(u) = (T0 + s (u - c) / cos) / cos`` inside, edge value outside."""
    slope = 0.03
    tmap = _wedge_map(30.0)
    cos = np.cos(np.deg2rad(theta))
    u = (np.arange(NX) - NX // 2) * V_SIZE
    x = np.clip(u / cos, -(NX // 2) * V_SIZE, (NX - 1 - NX // 2) * V_SIZE)
    # the wedge is zero-mean over the box, and centred on column nx // 2
    x_mean = ((np.arange(NX) - NX // 2) * V_SIZE).mean()
    expected = (SLAB_A + slope * (x - x_mean)) / cos
    got = physics.resample_thickness(tmap, theta) / cos
    assert got.shape == (NY, NX)
    assert np.allclose(got, expected[np.newaxis, :], rtol=1e-5)
    if theta != 0.0:
        outside = np.abs(u / cos) > (NX // 2) * V_SIZE
        assert outside.any()
        assert np.allclose(got[:, 0] * cos, tmap[:, 0], rtol=1e-5)
        assert np.allclose(got[:, -1] * cos, tmap[:, -1], rtol=1e-5)


def test_field_mean_equals_the_scalar_count_within_jensen():
    """Zero-mean ripple of 20 nm moves the mean count by the Jensen term."""
    rng = np.random.default_rng(1)
    tmap = physics.thickness_map(
        (NX, NY), V_SIZE, SLAB_A, 0.0, 0.0, 20.0, 300.0, rng
    )
    assert tmap.mean() == pytest.approx(SLAB_A, rel=1e-5)
    assert tmap.std() == pytest.approx(200.0, rel=0.01)
    for theta in (0.0, 30.0, 51.0):
        scalar = physics.intensity0(theta, 1.0, V_SIZE, SLAB_A, MFP_NM, 1.0)
        mean = _field(theta, tmap).mean()
        cos = np.cos(np.deg2rad(theta))
        jensen = 20.0**2 / (2.0 * MFP_NM**2 * cos**2)
        assert mean / scalar == pytest.approx(1.0 + jensen, abs=3e-3)


@pytest.mark.parametrize("theta", [0.0, 30.0, 51.0])
def test_tilt_law_of_the_log_count_slope(theta):
    """Across the tilt axis ``1 / cos^2``, along it ``1 / cos``."""
    w = 30.0
    cos = np.cos(np.deg2rad(theta))
    across_map = _wedge_map(w, 0.0, nx=128, ny=128)
    along_map = _wedge_map(w, 90.0, nx=128, ny=128)
    # slope of -ln I0 = s / (mfp_nm * 10) per A of thickness
    base = w * 1.0e-3 / (MFP_NM * 10.0)
    across, _ = _log_slopes(_field(theta, across_map))
    _, along = _log_slopes(_field(theta, along_map))
    # I0 falls where the ice is thicker: slopes are negative
    assert across == pytest.approx(-base / cos**2, rel=0.02)
    assert along == pytest.approx(-base / cos, rel=0.02)
    # the cross terms vanish
    _, along_of_across = _log_slopes(_field(theta, across_map))
    across_of_along, _ = _log_slopes(_field(theta, along_map))
    assert abs(along_of_across) < 1e-9
    assert abs(across_of_along) < 1e-9


def test_count_is_finite_and_positive_at_the_largest_tilt():
    """The clamp keeps the count finite where the projector sees zeros."""
    tmap = _wedge_map(60.0)
    for theta in (-60.0, 60.0, 89.0):
        field = _field(theta, tmap)
        assert np.all(np.isfinite(field))
        assert np.all(field > 0.0)


# ---------------------------------------------------------------------
# Acquisition level
# ---------------------------------------------------------------------

DEFAULT_TEM = REPO_ROOT / "data" / "in_tem" / "default.tem"
ICE_LEVEL = 0.3109
PHYSICAL = {"ice_level": ICE_LEVEL, "slab_thickness_A": 160.0}
THICKNESS_KEYS = (
    "THICKNESS_WEDGE_NM_PER_UM",
    "THICKNESS_WEDGE_DIR_DEG",
    "THICKNESS_RIPPLE_SD_NM",
    "THICKNESS_RIPPLE_LENGTH_NM",
)


def _volume():
    return np.full((32, 32, 16), ICE_LEVEL, dtype=np.float32)


def _tem(**overrides):
    params = TEMFile().load(DEFAULT_TEM)
    for key in THICKNESS_KEYS:
        params.pop(key, None)
    params.update(overrides)
    params = validate_tem_params(params)
    params["TILT_ANGS_RG"] = [-6, 6]
    params["TILT_ANGS_STEP"] = 3
    return params


def _run(tmp_path, params, seed=0, name="a"):
    result = simulate(
        _volume(),
        V_SIZE,
        params,
        np.random.default_rng(seed),
        tmp_path,
        tmp_path / f"mics_{name}.mrc",
        None,
        physical=PHYSICAL,
    )
    return result, lio.load_mrc(tmp_path / f"mics_{name}.mrc")


def test_defaults_are_bit_identical_to_the_absent_keys(tmp_path):
    """Keys absent equal keys at their defaults, bit for bit."""
    absent = _tem()
    explicit = _tem(
        THICKNESS_WEDGE_NM_PER_UM=0,
        THICKNESS_WEDGE_DIR_DEG=0,
        THICKNESS_RIPPLE_SD_NM=0,
        THICKNESS_RIPPLE_LENGTH_NM=300,
    )
    assert absent["THICKNESS_RIPPLE_LENGTH_NM"] == 300
    (r_a, s_a), (r_b, s_b) = (
        _run(tmp_path, absent, name="a"),
        _run(tmp_path, explicit, name="b"),
    )
    assert np.array_equal(s_a, s_b)
    record = r_a.thickness_map
    assert record["min_A"] == record["max_A"] == record["mean_A"] == 160.0
    assert r_a.thickness_map == r_b.thickness_map


def test_a_wedge_drives_the_minimum_below_the_limit_and_is_refused(tmp_path):
    """The refusal names the minimum; a gentle wedge is accepted."""
    # box 320 A wide: 1000 nm/um is 320 A across, a minimum of 0
    params = _tem(THICKNESS_WEDGE_NM_PER_UM=1000)
    with pytest.raises(ValueError, match="minimum"):
        _run(tmp_path, params)
    _run(tmp_path, _tem(THICKNESS_WEDGE_NM_PER_UM=100))


def test_ramp_is_in_the_zero_tilt_view_and_the_counts_are_finite(tmp_path):
    """A wedge across x tilts the zero-tilt view's mean count."""
    params = _tem(THICKNESS_WEDGE_NM_PER_UM=200)
    params["TILT_ANGS_RG"] = [0, 0]
    result, stack = _run(tmp_path, params)
    assert np.all(np.isfinite(stack))
    columns = stack[:, :, 0].mean(axis=0)
    assert columns[:8].mean() > columns[-8:].mean()
    mean = result.thickness_map["view_mean_count"][0]
    assert stack[:, :, 0].mean() == pytest.approx(mean, rel=0.01)


def test_list_form_draws_within_range_and_is_stored(tmp_path):
    """Two seeds differ, one seed repeats; the record keeps the draws."""
    ranges = {
        "THICKNESS_WEDGE_NM_PER_UM": [10.0, 40.0],
        "THICKNESS_WEDGE_DIR_DEG": [0.0, 720.0],
        "THICKNESS_RIPPLE_SD_NM": [1.0, 3.0],
        "THICKNESS_RIPPLE_LENGTH_NM": [100.0, 200.0],
    }
    params = _tem(**ranges)
    first, stack_1 = _run(tmp_path, params, seed=1, name="a")
    again, stack_2 = _run(tmp_path, params, seed=1, name="b")
    other, _ = _run(tmp_path, params, seed=2, name="c")
    names = (
        "wedge_nm_per_um",
        "wedge_dir_deg",
        "ripple_sd_nm",
        "ripple_length_nm",
    )
    for name, (lo, hi) in zip(names, ranges.values()):
        value = first.thickness_map[name]
        if name == "wedge_dir_deg":
            assert 0.0 <= value < 360.0
        else:
            assert lo <= value <= hi
    assert first.thickness_map == again.thickness_map
    assert np.array_equal(stack_1, stack_2)
    assert first.thickness_map != other.thickness_map


@pytest.mark.parametrize(
    "key, value",
    [
        ("THICKNESS_WEDGE_NM_PER_UM", -1),
        ("THICKNESS_RIPPLE_SD_NM", [3, 1]),
        ("THICKNESS_RIPPLE_LENGTH_NM", 0),
        ("THICKNESS_RIPPLE_LENGTH_NM", [100, 200, 300]),
        ("THICKNESS_WEDGE_DIR_DEG", "x"),
    ],
)
def test_invalid_thickness_keys_are_rejected(key, value):
    with pytest.raises(ValueError, match=key):
        _tem(**{key: value})
