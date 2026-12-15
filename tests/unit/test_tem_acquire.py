"""Unit tests for the acquisition orchestrator's physics branch."""

import re
import shutil

import mrcfile
import numpy as np
import pytest

from polnet.tem import physics
from polnet.tem.acquire import _apply_dose_envelope, simulate
from polnet.tem.ctf import apply_ctf
from polnet.tem.detector import build_tilt_scheme
from polnet.tem.project import project
from polnet.tem.tem_file import TEMFile, validate_tem_params
from polnet.utils import lio
from tests.conftest import REPO_ROOT

DEFAULT_TEM = REPO_ROOT / "data" / "in_tem" / "default.tem"

V_SIZE = 10.0
ICE_LEVEL = 0.3109
PHYSICAL = {
    "ice_level": ICE_LEVEL,
    "slab_thickness_A": 160.0,
}


def _tem_params() -> dict:
    """Return the shipped ``default.tem``, validated."""
    return validate_tem_params(TEMFile().load(DEFAULT_TEM))


def _flat_volume() -> np.ndarray:
    """Return a ``(32, 32, 16)`` slab of pure ice, no excess density."""
    return np.full((32, 32, 16), ICE_LEVEL, dtype=np.float32)


def _blob_volume() -> np.ndarray:
    """Return the flat slab plus a centred Gaussian blob of amplitude 0.5."""
    x = np.arange(32) - 15.5
    y = np.arange(32) - 15.5
    z = np.arange(16) - 7.5
    xx, yy, zz = np.meshgrid(x, y, z, indexing="ij")
    blob = 0.5 * np.exp(-(xx**2 + yy**2 + zz**2) / (2.0 * 4.0**2))
    return (_flat_volume() + blob).astype(np.float32)


def test_physics_mode_blob_volume_gives_a_finite_nonnegative_stack(
    tmp_path,
):
    """41 finite, non-negative (counts) images; a positive measured SNR."""
    result = simulate(
        _blob_volume(),
        V_SIZE,
        _tem_params(),
        np.random.default_rng(0),
        tmp_path / "tem_work",
        tmp_path / "mics.mrc",
        None,
        physical=PHYSICAL,
    )

    mics = lio.load_mrc(tmp_path / "mics.mrc")
    assert mics.shape[-1] == 41
    assert np.all(np.isfinite(mics))
    assert np.all(mics >= 0.0)
    assert result.snr > 0.0
    assert result.noise_mode == "physics"


def _column_volume(half: int, amplitude: float) -> np.ndarray:
    """Return the flat slab plus a square column along z, ``2 * half`` voxels
    wide, of excess ``amplitude``: a strong phase object at low tilt."""
    volume = _flat_volume()
    volume[16 - half : 16 + half, 16 - half : 16 + half, :] += amplitude
    return volume


def _model_warnings(caplog) -> tuple[dict, list]:
    """Return the acquisition's warnings about the linear contrast model.

    Returns:
        ``{view: (clipped px, clamped px, minimum expected count)}`` of
        the per-view lines, and the summary lines as ``(views, tilts,
        clipped px, clamped px)`` tuples. Any other warning of the
        module fails the test.
    """
    view_re = re.compile(
        r"View (\d+) \(tilt [+-][0-9.]+ deg\): linear contrast below -1 "
        r"in (\d+) px, .*; (\d+) px with a negative expected count .* "
        r"\(minimum expected count (\S+) e/px\)"
    )
    summary_re = re.compile(
        r"Linear contrast model exceeded in (\d+) of (\d+) views: "
        r"(\d+) px clipped .*, (\d+) px clamped"
    )
    views = {}
    summaries = []
    for record in caplog.records:
        if (
            record.name != "polnet.tem.acquire"
            or record.levelname != "WARNING"
        ):
            continue
        message = record.getMessage()
        view = view_re.match(message)
        summary = summary_re.match(message)
        assert view or summary, message
        if view:
            assert int(view.group(1)) not in views
            views[int(view.group(1))] = (
                int(view.group(2)),
                int(view.group(3)),
                float(view.group(4)),
            )
        else:
            summaries.append(tuple(int(g) for g in summary.groups()))
    return views, summaries


def test_physics_mode_weak_object_logs_no_model_warning(tmp_path, caplog):
    """No pixel clipped or clamped: the acquisition warns about nothing."""
    with caplog.at_level("WARNING", logger="polnet.tem.acquire"):
        simulate(
            _blob_volume(),
            V_SIZE,
            _tem_params(),
            np.random.default_rng(0),
            tmp_path / "tem_work",
            tmp_path / "mics.mrc",
            None,
            physical=PHYSICAL,
        )

    signal = lio.load_mrc(tmp_path / "tem_work" / "signal_mics.mrc")
    assert signal.min() > -1.0
    assert _model_warnings(caplog) == ({}, [])


@pytest.mark.parametrize(
    "half, amplitude, clamps",
    [(2, 40.0, False), (5, 160.0, True)],
    ids=["clipped-only", "clipped-and-clamped"],
)
def test_physics_mode_strong_object_is_counted_and_reported(
    tmp_path, caplog, half, amplitude, clamps
):
    """Contrast below -1 is counted and reported.

    The wide column leaves negative MTF-blurred expected counts next to
    its clipped pixels, which ``Generator.poisson`` refuses; the narrow
    one is clipped only. Each affected view has one line whose clipped
    count is that of the saved signal (``c < -1``), and one summary line
    carries the totals.
    """
    tem = _tem_params()
    tem["MALIGN_MAX"] = 0  # the stack is then the counted views
    with caplog.at_level("WARNING", logger="polnet.tem.acquire"):
        simulate(
            _column_volume(half, amplitude),
            V_SIZE,
            tem,
            np.random.default_rng(0),
            tmp_path / "tem_work",
            tmp_path / "mics.mrc",
            None,
            physical=PHYSICAL,
        )

    mics = lio.load_mrc(tmp_path / "mics.mrc")
    assert np.all(np.isfinite(mics))
    assert np.all(mics >= 0.0)

    views, summaries = _model_warnings(caplog)
    signal = lio.load_mrc(tmp_path / "tem_work" / "signal_mics.mrc")
    n_tilts = signal.shape[-1]
    clipped = np.count_nonzero(signal < -1.0, axis=(0, 1))
    assert clipped.sum() > 0
    for idx in range(n_tilts):
        if idx in views:
            n_clipped, n_clamped, lowest = views[idx]
            assert n_clipped == clipped[idx]
            assert n_clipped > 0 or n_clamped > 0
            assert (n_clamped > 0) == (lowest < 0.0)
        else:
            assert clipped[idx] == 0
    total_clamped = sum(v[1] for v in views.values())
    assert (total_clamped > 0) == clamps
    assert summaries == [
        (len(views), n_tilts, int(clipped.sum()), total_clamped)
    ]


def test_physics_mode_single_view_has_one_image_and_full_dose(
    tmp_path, caplog
):
    """``TILT_ANGS_RG = [0, 0]``: one view carrying the whole dose."""
    tem = _tem_params()
    tem["TILT_ANGS_RG"] = [0, 0]
    with caplog.at_level("DEBUG", logger="polnet.tem.acquire"):
        result = simulate(
            _blob_volume(),
            V_SIZE,
            tem,
            np.random.default_rng(0),
            tmp_path,
            tmp_path / "mics.mrc",
            None,
            physical=PHYSICAL,
        )

    signal = lio.load_mrc(tmp_path / "signal_mics.mrc")
    assert signal.shape[-1] == 1
    # Misalignment must not turn the lone zero-tilt view into NaN.
    assert np.all(np.isfinite(lio.load_mrc(tmp_path / "mics.mrc")))
    assert result.tilt_angles == [0.0]
    # The dose is observable only through the debug log.
    match = re.search(r"dose_tilt=([0-9.eE+-]+) e/A\^2", caplog.text)
    assert match is not None
    assert float(match.group(1)) == pytest.approx(tem["DOSE_E_PER_A2"])


def test_physics_mode_flat_slab_matches_intensity0(tmp_path):
    """A flat slab's per-image mean tracks ``intensity0`` at every tilt."""
    tem_params = _tem_params()
    simulate(
        _flat_volume(),
        V_SIZE,
        tem_params,
        np.random.default_rng(0),
        tmp_path / "tem_work",
        tmp_path / "mics.mrc",
        None,
        physical=PHYSICAL,
    )

    sorted_angles, _ = build_tilt_scheme(
        tem_params["TILT_ANGS_RG"][0],
        tem_params["TILT_ANGS_RG"][1],
        tem_params["TILT_ANGS_STEP"],
        tem_params["TILT_SCHEME"],
    )
    dose_tilt = tem_params["DOSE_E_PER_A2"] / len(sorted_angles)

    mics = lio.load_mrc(tmp_path / "mics.mrc")
    for idx, angle in enumerate(sorted_angles):
        expected = physics.intensity0(
            float(angle),
            dose_tilt,
            V_SIZE,
            PHYSICAL["slab_thickness_A"],
            tem_params["MEAN_FREE_PATH_NM"],
            tem_params["DQE"],
        )
        assert mics[:, :, idx].mean() == pytest.approx(expected, rel=0.03)


@pytest.mark.parametrize("stage", [10.0, 40.0])
def test_tilt_offset_shifts_the_specimen_angle_only(tmp_path, stage):
    """The flat-slab counts follow ``stage - offset``; the record keeps
    the stage angle."""
    tem = _tem_params()
    tem["TILT_ANGS_RG"] = [stage, stage]
    tem["TILT_OFFSET_DEG"] = stage
    result = simulate(
        _flat_volume(),
        V_SIZE,
        tem,
        np.random.default_rng(0),
        tmp_path,
        tmp_path / "mics.mrc",
        None,
        physical=PHYSICAL,
    )

    def i0_at(angle):
        return physics.intensity0(
            angle,
            tem["DOSE_E_PER_A2"],
            V_SIZE,
            PHYSICAL["slab_thickness_A"],
            tem["MEAN_FREE_PATH_NM"],
            tem["DQE"],
        )

    mics = lio.load_mrc(tmp_path / "mics.mrc")
    assert mics[:, :, 0].mean() == pytest.approx(i0_at(0.0), rel=0.005)
    if stage > 20.0:
        assert abs(i0_at(stage) / i0_at(0.0) - 1.0) > 0.01
    assert result.tilt_angles == [stage]
    assert result.specimen_angles == [0.0]


def test_tilt_jitter_drives_the_thickness_term(tmp_path):
    """The counts follow the jittered specimen angle."""
    tem = _tem_params()
    tem["TILT_ANGS_RG"] = [40, 40]
    tem["TILT_ANGLE_JITTER_DEG"] = 0.5
    result = simulate(
        _flat_volume(),
        V_SIZE,
        tem,
        np.random.default_rng(0),
        tmp_path,
        tmp_path / "mics.mrc",
        None,
        physical=PHYSICAL,
    )
    true = result.true_specimen_angles[0]
    i0 = physics.intensity0(
        true,
        tem["DOSE_E_PER_A2"],
        V_SIZE,
        PHYSICAL["slab_thickness_A"],
        tem["MEAN_FREE_PATH_NM"],
        tem["DQE"],
    )
    mics = lio.load_mrc(tmp_path / "mics.mrc")
    assert mics[:, :, 0].mean() == pytest.approx(i0, rel=0.005)
    assert result.specimen_angles == [40.0]
    assert result.tilt_angles == [40.0]
    assert abs(true - 40.0) < 2.5
    assert true != 40.0


def test_tilt_jitter_zero_is_bit_identical_to_the_absent_key(tmp_path):
    """The jitter key at 0 leaves the generator untouched."""
    tem = _tem_params()
    tem["TILT_ANGS_RG"] = [-6, 6]
    tem["TILT_ANGS_STEP"] = 3
    assert tem["TILT_ANGLE_JITTER_DEG"] == 0
    absent = TEMFile().load(DEFAULT_TEM)
    del absent["TILT_ANGLE_JITTER_DEG"]
    absent = validate_tem_params(absent)
    absent["TILT_ANGS_RG"] = [-6, 6]
    absent["TILT_ANGS_STEP"] = 3
    stacks = []
    results = []
    for name, params in (("a", tem), ("b", absent)):
        results.append(
            simulate(
                _flat_volume(),
                V_SIZE,
                params,
                np.random.default_rng(0),
                tmp_path,
                tmp_path / f"mics_{name}.mrc",
                None,
                physical=PHYSICAL,
            )
        )
        stacks.append(lio.load_mrc(tmp_path / f"mics_{name}.mrc"))
    assert np.array_equal(stacks[0], stacks[1])
    for result in results:
        assert result.true_specimen_angles == result.specimen_angles


requires_imod = pytest.mark.skipif(
    shutil.which("tilt") is None, reason="requires IMOD's tilt"
)


def _rec_tem(offset: float) -> dict:
    """Return a fast gaussian-mode ``.tem`` for reconstruction tests."""
    tem = _tem_params()
    tem["TILT_ANGS_RG"] = [-60, 60]
    tem["TILT_ANGS_STEP"] = 3
    tem["TILT_SCHEME"] = "dose_symmetric"
    tem["NOISE_MODE"] = "gaussian"
    tem["DETECTOR_SNR"] = [1000.0, 1000.0]
    tem["RECON_CTF_FLIP"] = False
    tem["TILT_OFFSET_DEG"] = offset
    return tem


@requires_imod
@pytest.mark.parametrize("offset", [0.0, 5.0])
def test_tilt_file_holds_the_specimen_angles(tmp_path, offset):
    """``tangs.tlt`` holds the sorted stage angles minus the offset."""
    tem = _rec_tem(offset)
    result = simulate(
        _flat_volume(),
        V_SIZE,
        tem,
        np.random.default_rng(0),
        tmp_path,
        None,
        tmp_path / "rec.mrc",
        physical=PHYSICAL,
    )
    stage = np.sort(
        np.array(
            build_tilt_scheme(
                tem["TILT_ANGS_RG"][0],
                tem["TILT_ANGS_RG"][1],
                tem["TILT_ANGS_STEP"],
                tem["TILT_SCHEME"],
            )[0],
            dtype=float,
        )
    )
    in_file = np.loadtxt(tmp_path / "tangs.tlt")
    np.testing.assert_allclose(in_file, stage - offset, atol=1e-3)
    np.testing.assert_allclose(result.tilt_angles, stage)
    np.testing.assert_allclose(result.specimen_angles, in_file, atol=1e-3)
    if offset == 0.0:
        assert result.specimen_angles == result.tilt_angles


@requires_imod
def test_one_point_reconstruction_peaks_at_the_point(tmp_path):
    """With a 5 deg offset the maximum is on the point."""
    shape = (64, 64, 64)
    point = (40, 28, 54)
    volume = np.full(shape, ICE_LEVEL, dtype=np.float32)
    volume[point] += 20.0
    simulate(
        volume,
        V_SIZE,
        _rec_tem(5.0),
        np.random.default_rng(0),
        tmp_path,
        None,
        tmp_path / "rec.mrc",
        physical=PHYSICAL,
    )
    rec = lio.load_mrc(tmp_path / "rec.mrc")
    assert rec.shape == shape
    # The contrast reconstruction has the protein negative.
    found = np.unravel_index(np.argmin(rec), rec.shape)
    print("one-point offset:", np.array(found) - np.array(point))
    assert all(abs(f - p) <= 1 for f, p in zip(found, point))


def test_phase_contrast_scale_doubles_the_signal(tmp_path):
    """``signal_mics.mrc`` is linear in ``PHASE_CONTRAST_SCALE``."""
    tem = _tem_params()
    tem["TILT_ANGS_RG"] = [0, 0]
    signals = {}
    for scale in (1.0, 2.0):
        tem["PHASE_CONTRAST_SCALE"] = scale
        simulate(
            _blob_volume(),
            V_SIZE,
            tem,
            np.random.default_rng(0),
            tmp_path / str(scale),
            None,
            None,
            physical=PHYSICAL,
        )
        signals[scale] = lio.load_mrc(
            tmp_path / str(scale) / "signal_mics.mrc"
        )
    assert np.abs(signals[1.0]).max() > 0.0
    np.testing.assert_allclose(
        signals[2.0], 2.0 * signals[1.0], rtol=1e-5, atol=1e-9
    )


def _radial_mean(power, edges):
    """Mean of a 2D power map over rings of ``k`` (cycles/px)."""
    ky = np.fft.fftfreq(power.shape[0])[:, None]
    kx = np.fft.fftfreq(power.shape[1])[None, :]
    k = np.hypot(kx, ky)
    return np.array(
        [
            power[(k >= lo) & (k < hi)].mean()
            for lo, hi in zip(edges[:-1], edges[1:])
        ]
    )


def test_mtf_blurs_the_signal_and_leaves_the_noise_white(tmp_path):
    """MTF 0.9 px: flat counted-noise floor, Gaussian signal spectrum."""
    sigma = 0.9
    tem = _tem_params()
    tem["TILT_ANGS_RG"] = [0, 0]
    tem["MTF_SIGMA_PX"] = sigma
    tem["MALIGN_MAX"] = 0
    tem["DOSE_E_PER_A2"] = 2000

    # Flat slab: the counted image is pure Poisson noise.
    n = 512
    flat = np.full((n, n, 8), ICE_LEVEL, dtype=np.float32)
    simulate(
        flat,
        V_SIZE,
        tem,
        np.random.default_rng(0),
        tmp_path / "flat",
        tmp_path / "flat" / "mics.mrc",
        None,
        physical=PHYSICAL,
    )
    img = lio.load_mrc(tmp_path / "flat" / "mics.mrc")[:, :, 0]
    img = img.astype(np.float64)
    power = np.abs(np.fft.fft2(img - img.mean())) ** 2 / img.size
    edges = np.array([0.05, 0.15, 0.25, 0.35, 0.40, 0.45])
    floor = _radial_mean(power, edges) / img.mean()
    assert np.all(np.abs(floor / floor[0] - 1.0) < 0.05)

    # Textured volume: the signal falls as exp(-4 pi^2 sigma^2 k^2).
    simulate(
        _blob_volume(),
        V_SIZE,
        tem,
        np.random.default_rng(0),
        tmp_path / "blob",
        None,
        None,
        physical=PHYSICAL,
    )
    c = lio.load_mrc(tmp_path / "blob" / "signal_mics.mrc")[:, :, 0]
    c = c.astype(np.float64)
    i = physics.expected_intensity(100.0, c)
    p_raw = np.abs(np.fft.fft2(i - i.mean())) ** 2
    p_blur = np.abs(np.fft.fft2(physics.mtf_blur(i, sigma) - i.mean())) ** 2
    ky = np.fft.fftfreq(32)[:, None]
    kx = np.fft.fftfreq(32)[None, :]
    k2 = (kx**2 + ky**2) * np.ones_like(p_raw)
    # Where the structure is above the float32 rounding of the blur.
    sel = (k2 > 0) & (p_raw > 2e-3 * p_raw.max()) & (k2 < 0.03)
    slope = np.polyfit(k2[sel], np.log(p_blur[sel] / p_raw[sel]), 1)[0]
    assert slope == pytest.approx(-4.0 * np.pi**2 * sigma**2, rel=0.10)


def test_physics_mode_without_record_raises(tmp_path):
    """``physical=None`` in physics mode is refused."""
    with pytest.raises(ValueError, match="render record"):
        simulate(
            _flat_volume(),
            V_SIZE,
            _tem_params(),
            np.random.default_rng(0),
            tmp_path / "tem_work",
            tmp_path / "mics.mrc",
            None,
            physical=None,
        )


def test_physics_mode_writes_the_noise_free_signal_stack(tmp_path):
    """``signal_mics.mrc`` holds the pre-Poisson contrast per tilt."""
    tem = _tem_params()
    volume = _blob_volume()
    simulate(
        volume,
        V_SIZE,
        tem,
        np.random.default_rng(0),
        tmp_path,
        None,
        None,
        physical=PHYSICAL,
    )

    path = tmp_path / "signal_mics.mrc"
    assert path.exists()
    with mrcfile.open(path, permissive=True) as mrc:
        signal = np.array(mrc.data)
    sorted_angles, acq_order = build_tilt_scheme(
        tem["TILT_ANGS_RG"][0],
        tem["TILT_ANGS_RG"][1],
        tem["TILT_ANGS_STEP"],
        tem["TILT_SCHEME"],
    )
    n_tilts = len(sorted_angles)
    assert signal.shape == (n_tilts, 32, 32)
    assert signal.dtype == np.float32

    idx0 = int(np.argmin(np.abs(sorted_angles)))
    k = list(acq_order).index(idx0)
    dose_tilt = tem["DOSE_E_PER_A2"] / n_tilts
    proj0 = project(volume - ICE_LEVEL, [0.0], V_SIZE)[0]
    f = apply_ctf(
        physics.phase_object(proj0, tem["VOLTAGE_KV"]),
        tilt_angle_deg=0.0,
        v_size=V_SIZE,
        defocus_A=tem["DEFOCUS_A"],
        voltage_kv=tem["VOLTAGE_KV"],
        cs_mm=tem["CS_MM"],
        amplitude_contrast=tem["AMPLITUDE_CONTRAST"],
        phase_shift_deg=tem["PHASE_SHIFT_DEG"],
        overlap=tem["CTF_STRIP_OVERLAP"],
        strip_count=tem["CTF_STRIP_COUNT"],
        b_factor=tem["CTF_B_FACTOR_A2"],
    )
    f = _apply_dose_envelope(
        f, V_SIZE, (k + 1) * dose_tilt, tem["CONTRAST_DOSE_E_A2"]
    )
    np.testing.assert_allclose(
        signal[idx0], physics.contrast(f), rtol=1e-5, atol=1e-7
    )


def test_physics_mode_late_views_lose_high_frequencies(tmp_path):
    """Dose attenuates high frequencies of late views vs the first."""
    tem = _tem_params()
    tem["TILT_ANGS_RG"] = (0, 0)
    tem["TILT_ANGS_STEP"] = 3
    tem["DOSE_E_PER_A2"] = 120
    volume = _blob_volume()
    spectra = {}
    for label, dose in (("low", 1.0), ("high", 600.0)):
        tem["DOSE_E_PER_A2"] = dose
        simulate(
            volume,
            V_SIZE,
            tem,
            np.random.default_rng(0),
            tmp_path / label,
            None,
            None,
            physical=PHYSICAL,
        )
        with mrcfile.open(
            tmp_path / label / "signal_mics.mrc", permissive=True
        ) as mrc:
            img = np.array(mrc.data)[0]
        spec = np.abs(np.fft.fft2(img)) ** 2
        ky = np.fft.fftfreq(32)[:, None]
        kx = np.fft.fftfreq(32)[None, :]
        high = np.sqrt(kx**2 + ky**2) > 0.1
        spectra[label] = spec[high].sum() / spec.sum()
    assert spectra["high"] < spectra["low"]


def test_gaussian_mode_writes_no_signal_stack(tmp_path):
    """Gaussian mode leaves ``signal_mics.mrc`` out of the work dir."""
    tem = _tem_params()
    tem["NOISE_MODE"] = "gaussian"
    simulate(
        _blob_volume(),
        V_SIZE,
        tem,
        np.random.default_rng(0),
        tmp_path,
        None,
        None,
    )
    assert not (tmp_path / "signal_mics.mrc").exists()


def test_physics_mode_bidirectional_scheme_runs(tmp_path):
    """A bidirectional run writes ``n_tilts`` views, angles sorted."""
    tem = _tem_params()
    tem["TILT_SCHEME"] = "bidirectional"
    result = simulate(
        _blob_volume(),
        V_SIZE,
        tem,
        np.random.default_rng(0),
        tmp_path,
        None,
        None,
        physical=PHYSICAL,
    )

    sorted_angles, _ = build_tilt_scheme(
        tem["TILT_ANGS_RG"][0],
        tem["TILT_ANGS_RG"][1],
        tem["TILT_ANGS_STEP"],
        "bidirectional",
    )
    n_tilts = len(sorted_angles)
    with mrcfile.open(tmp_path / "signal_mics.mrc", permissive=True) as mrc:
        assert np.array(mrc.data).shape == (n_tilts, 32, 32)
    assert result.tilt_angles == sorted(result.tilt_angles)


@requires_imod
def test_tilt_file_keeps_nominal_angles_under_jitter(tmp_path):
    """``tangs.tlt`` holds the nominal specimen angles."""
    tem = _rec_tem(5.0)
    tem["TILT_ANGLE_JITTER_DEG"] = 1.0
    result = simulate(
        _flat_volume(),
        V_SIZE,
        tem,
        np.random.default_rng(0),
        tmp_path,
        None,
        tmp_path / "rec.mrc",
        physical=PHYSICAL,
    )
    stage = np.sort(
        np.array(
            build_tilt_scheme(
                tem["TILT_ANGS_RG"][0],
                tem["TILT_ANGS_RG"][1],
                tem["TILT_ANGS_STEP"],
                tem["TILT_SCHEME"],
            )[0],
            dtype=float,
        )
    )
    in_file = np.loadtxt(tmp_path / "tangs.tlt")
    np.testing.assert_allclose(in_file, stage - 5.0, atol=1e-3)
    assert not np.allclose(result.true_specimen_angles, in_file, atol=1e-3)
