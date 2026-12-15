"""Unit tests for the acquisition physics (``polnet.tem.physics``)."""

import math

import numpy as np
import pytest
from scipy.ndimage import gaussian_filter

from polnet.tem import physics
from polnet.tem.ctf import apply_ctf, wavelength_from_voltage


def test_sigma_e_pinned_value_and_voltage_trend():
    """``sigma_e(300)`` matches Kirkland 2010; lower voltage, larger sigma."""
    assert physics.sigma_e(300) == pytest.approx(6.526e-4, rel=1.0e-2)
    assert physics.sigma_e(200) > physics.sigma_e(300)


def test_flat_slab_intensity_and_poisson_statistics():
    """Zero contrast: counts scatter around ``intensity0`` like Poisson."""
    i0 = physics.intensity0(
        theta_deg=0.0,
        dose_tilt_e_per_A2=3.0,
        v_size=10.0,
        slab_thickness_A=2500.0,
        mean_free_path_nm=350.0,
        dqe=0.85,
    )
    assert i0 == pytest.approx(
        3.0 * 100.0 * math.exp(-250.0 / 350.0) * 0.85, abs=1.0e-9
    )

    c = np.zeros((128, 128), dtype=np.float32)
    i = physics.expected_intensity(i0, c)
    rng = np.random.default_rng(0)
    counts = physics.count_electrons(i, rng)

    assert counts.mean() == pytest.approx(i0, rel=0.02)
    assert counts.var() / counts.mean() == pytest.approx(1.0, rel=0.1)

    # At 60 degrees, cos(theta) = 0.5, so the attenuation exponent
    # becomes -250 / (350 * 0.5) instead of -250 / 350.
    i0_tilted = physics.intensity0(
        theta_deg=60.0,
        dose_tilt_e_per_A2=3.0,
        v_size=10.0,
        slab_thickness_A=2500.0,
        mean_free_path_nm=350.0,
        dqe=0.85,
    )
    expected_exponent = -250.0 / (350.0 * 0.5)
    assert math.log(i0_tilted / (3.0 * 100.0 * 0.85)) == pytest.approx(
        expected_exponent, rel=1.0e-9
    )


def test_count_electrons_clamps_a_negative_expectation():
    """Slightly negative expected counts are drawn as zero; ``NaN`` raises.

    The MTF-blurred expectation dips below zero next to pixels clipped
    at zero; ``Generator.poisson`` refuses such a rate.
    """
    lam = np.full((16, 16), 4.0, dtype=np.float32)
    lam[3, 4] = -1.0e-3
    lam[8, 8:12] = -0.5
    negative = lam < 0.0
    kept = lam.copy()
    with pytest.raises(ValueError):
        np.random.default_rng(0).poisson(lam)

    counts = physics.count_electrons(lam, np.random.default_rng(0))

    assert counts.dtype == np.float32
    assert np.all(counts >= 0.0)
    assert np.all(counts[negative] == 0.0)
    assert counts[~negative].mean() == pytest.approx(4.0, rel=0.2)
    # The expectation itself is left as it was.
    np.testing.assert_array_equal(lam, kept)

    with pytest.raises(ValueError):
        physics.count_electrons(
            np.array([1.0, np.nan]), np.random.default_rng(0)
        )


def test_count_electrons_nonnegative_expectation_is_the_plain_draw():
    """A non-negative expectation gives the unclamped draw, bit for bit.

    The rates cover both of numpy's Poisson samplers (below and above
    10) and exact zeros; the generator is left in the same state.
    """
    lam = np.random.default_rng(1).uniform(0.0, 40.0, (64, 64))
    lam = lam.astype(np.float32)
    lam[::7, ::5] = 0.0
    reference_rng = np.random.default_rng(7)
    reference = reference_rng.poisson(lam).astype(np.float32)

    rng = np.random.default_rng(7)
    counts = physics.count_electrons(lam, rng)

    np.testing.assert_array_equal(counts, reference)
    assert rng.bit_generator.state == reference_rng.bit_generator.state


def test_ctf_zeros_are_below_two_percent_of_the_phase_spectrum():
    """The CTF-filtered spectrum nearly vanishes at the CTF's own zeros.

    ``phi`` is a centred Gaussian blob on a (256, 256) grid at
    ``v_size = 2`` A, narrow enough (sigma = 3 pixels) that its
    spectrum ``|F[phi]|`` still clears the ``1e-3 * max`` mask past
    the second CTF zero at 20000 A underfocus (the mask holds out to
    pixel radius 50 of 128, well past the second zero at 36.3).

    The CTF zeros (``sin(chi - asin(A)) = 0``) are found by a fine
    linear scan of the test's own, independently written ``chi``
    expression, using the same ``fftfreq``-derived radial frequency
    grid as :mod:`polnet.tem.ctf` and its convention. Because the first
    zero sits only about ten pixels out (the CTF oscillates fast at
    this defocus and pixel size), a plain single-pixel radial
    average of the 256x256 spectrum straddles the zero rather than
    hitting it: the discrete Fourier transform under-samples the
    true, continuous CTF near the zero by construction. Zero-padding
    ``phi`` and the filtered image before the FFT does not change
    the physics; it only interpolates the sampled spectrum onto a
    finer frequency grid (padding factor 8), which is what lets the
    radial average land close enough to the analytic zero to test
    the below-2-percent bound.
    """
    n = 256
    v_size = 2.0
    voltage_kev = 300.0
    cs_mm = 2.7
    defocus_a = 20000.0
    amplitude_contrast = 0.07
    blob_sigma_px = 3.0
    pad_factor = 8
    window_px = 0.5

    cx = cy = n // 2
    yy, xx = np.indices((n, n))
    phi = np.exp(
        -(((xx - cx) ** 2 + (yy - cy) ** 2)) / (2.0 * blob_sigma_px**2)
    ).astype(np.float32)

    out = apply_ctf(
        phi,
        tilt_angle_deg=0.0,
        v_size=v_size,
        defocus_A=defocus_a,
        voltage_kv=voltage_kev,
        cs_mm=cs_mm,
        amplitude_contrast=amplitude_contrast,
        strip_count=1,
        b_factor=0.0,
    )

    # Independent re-derivation of chi and its zeros,
    # on the same fftfreq-derived radial frequency grid as apply_ctf.
    wavelength_a = wavelength_from_voltage(voltage_kev) * 1.0e10
    cs_a = cs_mm * 1.0e7
    asin_a = np.arcsin(amplitude_contrast)
    delta_k = 1.0 / (n * v_size)

    r_scan = np.arange(0.0, 45.0, 0.001)
    k_scan = r_scan * delta_k
    chi_scan = (
        0.5 * np.pi * cs_a * wavelength_a**3 * k_scan**4
        - np.pi * wavelength_a * defocus_a * k_scan**2
    )
    sign_changes = np.where(np.diff(np.sign(np.sin(chi_scan - asin_a))) != 0)[
        0
    ]
    crossing_radii = r_scan[sign_changes][:2]
    assert len(crossing_radii) == 2

    n_pad = n * pad_factor

    def pad_center(image):
        padded = np.zeros((n_pad, n_pad), dtype=image.dtype)
        offset = (n_pad - image.shape[0]) // 2
        padded[
            offset : offset + image.shape[0],
            offset : offset + image.shape[1],
        ] = image
        return padded

    f_phi = np.abs(np.fft.fftshift(np.fft.fft2(pad_center(phi))))
    f_out = np.abs(np.fft.fftshift(np.fft.fft2(pad_center(out))))

    c_pad = n_pad // 2
    iy, ix = np.indices((n_pad, n_pad))
    r_pad = np.sqrt((ix - c_pad) ** 2 + (iy - c_pad) ** 2)
    mask = f_phi > 1.0e-3 * f_phi.max()

    for radius in crossing_radii:
        target = radius * pad_factor
        selection = mask & (np.abs(r_pad - target) <= window_px)
        assert selection.sum() > 0
        ratio = np.mean(f_out[selection] / f_phi[selection])
        assert ratio < 0.02


def test_contrast_sign_pin_blob_darker_than_ice():
    """A positive-phase blob at underfocus is darker than ice, not brighter.

    The ``+2`` sign in :func:`polnet.tem.physics.contrast` is only
    correct if a protein blob's core comes out below ``I0``. If this
    assertion fails, do not flip the sign: it follows from the ``chi``
    convention of :mod:`polnet.tem.ctf` (see the docstring of
    :func:`polnet.tem.physics.contrast`).
    """
    n = 128
    v_size = 10.0
    sigma_px = 5.0
    cx = cy = n // 2
    yy, xx = np.indices((n, n))
    r2 = (xx - cx) ** 2 + (yy - cy) ** 2
    phi = (0.3 * np.exp(-r2 / (2.0 * sigma_px**2))).astype(np.float32)

    filtered = apply_ctf(
        phi,
        tilt_angle_deg=0.0,
        v_size=v_size,
        defocus_A=40000.0,
        voltage_kv=300.0,
        cs_mm=2.7,
        amplitude_contrast=0.07,
        strip_count=1,
        b_factor=0.0,
    )
    c = physics.contrast(filtered)
    i = physics.expected_intensity(100.0, c)

    core = r2 < sigma_px**2
    assert i[core].mean() < 100.0


def test_dose_scaling_doubles_the_measured_snr():
    """Doubling the dose doubles the measured variance-ratio SNR."""
    i0 = physics.intensity0(
        theta_deg=0.0,
        dose_tilt_e_per_A2=3.0,
        v_size=10.0,
        slab_thickness_A=2500.0,
        mean_free_path_nm=350.0,
        dqe=0.85,
    )
    n = 128
    cx = cy = n // 2
    yy, xx = np.indices((n, n))
    r2 = (xx - cx) ** 2 + (yy - cy) ** 2
    c = 0.3 * np.exp(-r2 / (2.0 * 15.0**2))
    i = physics.expected_intensity(i0, c)
    i_double = 2.0 * i

    ratios = []
    for seed in range(4):
        rng = np.random.default_rng(seed)
        i_blur = physics.mtf_blur(i, 0.6)
        image = physics.count_electrons(i_blur, rng)
        snr = physics.measured_snr(i_blur, image)

        rng_double = np.random.default_rng(seed)
        i_double_blur = physics.mtf_blur(i_double, 0.6)
        image_double = physics.count_electrons(i_double_blur, rng_double)
        snr_double = physics.measured_snr(i_double_blur, image_double)

        ratios.append(snr_double / snr)

    assert np.mean(ratios) == pytest.approx(2.0, rel=0.15)


def test_measured_snr_takes_the_blurred_signal():
    """``measured_snr(signal, image)`` is var(signal) / var(image - signal)."""
    rng = np.random.default_rng(0)
    signal = 50.0 + 20.0 * rng.random((64, 64))
    image = signal + rng.normal(0.0, 5.0, signal.shape)
    expected = np.var(signal) / np.var(image - signal)
    assert physics.measured_snr(signal, image) == pytest.approx(expected)


def test_critical_exposure_matches_grant_grigorieff():
    assert physics.critical_exposure_e_a2(0.0258) == pytest.approx(
        111.0, abs=2.0
    )
    assert physics.critical_exposure_e_a2(0.0071) == pytest.approx(
        936.0, abs=15.0
    )
    assert np.isinf(physics.critical_exposure_e_a2(0.0))


def test_dose_envelope_limits():
    k = np.array([0.0, 0.0071, 0.0258, 0.1])
    env0 = physics.dose_envelope(k, 0.0, 430.0)
    assert env0.dtype == np.float32
    assert env0.shape == k.shape
    np.testing.assert_array_equal(env0, 1.0)
    env = physics.dose_envelope(k, 150.0, 430.0)
    assert env[0] == pytest.approx(math.exp(-150.0 / 430.0), rel=1e-6)
    assert np.all(np.diff(env) < 0)
    expected = math.exp(-150.0 / (2 * 111.0)) * math.exp(-150.0 / 430.0)
    assert env[2] == pytest.approx(expected, rel=0.02)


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


def test_mtf_blur_is_isotropic():
    """The MTF blur has the same power on the axes and the diagonals."""
    rng = np.random.default_rng(0)
    noise = rng.poisson(50.0, size=(2048, 2048)).astype(np.float32)
    radii = (0.30, 0.40, 0.45, 0.49)
    for sigma in (0.45, 0.9):
        ratios = _axis_over_diagonal(
            _psd2d(physics.mtf_blur(noise, sigma)), radii
        )
        for ratio in ratios:
            assert 0.97 <= ratio <= 1.03
    # A sampled Gaussian kernel is anisotropic at this sigma.
    sampled = _axis_over_diagonal(_psd2d(gaussian_filter(noise, 0.45)), radii)
    assert sampled[-1] > 1.30


def test_mtf_blur_matches_continuous_gaussian():
    """A delta is blurred into the sampled continuous Gaussian."""
    delta = np.zeros((64, 64), dtype=np.float32)
    delta[32, 32] = 1.0
    sigma = 1.5
    yy, xx = np.indices(delta.shape)
    r2 = (yy - 32) ** 2 + (xx - 32) ** 2
    expected = np.exp(-r2 / (2.0 * sigma**2)) / (2.0 * np.pi * sigma**2)
    np.testing.assert_allclose(
        physics.mtf_blur(delta, sigma), expected, atol=1.0e-5
    )


def test_mtf_blur_preserves_mean():
    """The blur keeps the mean; sigma 0 returns an equal, new array."""
    rng = np.random.default_rng(1)
    x = rng.poisson(50.0, size=(128, 128)).astype(np.float32)
    assert physics.mtf_blur(x, 0.7).mean() == pytest.approx(
        x.mean(), rel=1.0e-6
    )
    same = physics.mtf_blur(x, 0.0)
    assert np.array_equal(same, x)
    assert same is not x
