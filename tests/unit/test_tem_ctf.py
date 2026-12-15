"""Unit tests for the strip CTF (``polnet.tem.ctf``)."""

import numpy as np
import pytest

from polnet.tem.ctf import apply_ctf, wavelength_from_voltage

# Shared CTF parameters for a typical 300 kV acquisition.
_PIXEL_SIZE_ANGSTROM = 1.5
_DEFOCUS_ANGSTROM = 20000.0
_VOLTAGE_KEV = 300.0
_CS_MM = 2.7
_AMPLITUDE_CONTRAST = 0.07
_PHASE_SHIFT_DEG = 0.0
_B_FACTOR = 40.0


def test_wavelength_from_voltage_300kv():
    """300 kV maps to the textbook relativistic wavelength of 0.01969 A."""
    wavelength_angstrom = wavelength_from_voltage(300) * 1.0e10

    assert wavelength_angstrom == pytest.approx(0.01969, rel=1.0e-3)


def test_apply_ctf_matches_direct_formula_single_strip():
    """With one strip, ``apply_ctf`` equals the direct Fourier formula.

    The reference is built independently in this test, with its own
    copy of the ``chi`` and ``sin(...)`` expressions of the convention
    block of :mod:`polnet.tem.ctf`, so that this test does not simply
    re-run the module under test.
    """
    rng = np.random.default_rng(0)
    image = rng.standard_normal((64, 96)).astype(np.float32)

    filtered = apply_ctf(
        image,
        tilt_angle_deg=0.0,
        v_size=_PIXEL_SIZE_ANGSTROM,
        defocus_A=_DEFOCUS_ANGSTROM,
        voltage_kv=_VOLTAGE_KEV,
        cs_mm=_CS_MM,
        amplitude_contrast=_AMPLITUDE_CONTRAST,
        phase_shift_deg=_PHASE_SHIFT_DEG,
        strip_count=1,
        b_factor=_B_FACTOR,
    )

    # Independent re-derivation of the CTF, in A units, matching
    # apply_ctf's own frequency-grid construction (fftfreq, fftshift'd
    # to a centred grid keyed on the pixel size in A).
    wavelength_angstrom = wavelength_from_voltage(_VOLTAGE_KEV) * 1.0e10
    cs_angstrom = _CS_MM * 1.0e7
    ny, nx = image.shape
    frequency_x = np.fft.fftshift(np.fft.fftfreq(nx, d=_PIXEL_SIZE_ANGSTROM))
    frequency_y = np.fft.fftshift(np.fft.fftfreq(ny, d=_PIXEL_SIZE_ANGSTROM))
    kx, ky = np.meshgrid(frequency_x, frequency_y, indexing="xy")
    k2 = kx**2 + ky**2

    envelope = np.exp(-0.25 * _B_FACTOR * k2)
    phase_shift_rad = np.deg2rad(_PHASE_SHIFT_DEG)
    amplitude_phase_rad = np.arcsin(_AMPLITUDE_CONTRAST)

    defocus_term = np.pi * wavelength_angstrom * _DEFOCUS_ANGSTROM * k2
    cs_term = 0.5 * np.pi * cs_angstrom * wavelength_angstrom**3 * k2**2
    chi = cs_term - defocus_term
    ctf = np.sin(chi - phase_shift_rad - amplitude_phase_rad) * envelope

    image_fft = np.fft.fftshift(np.fft.fft2(image))
    expected = np.fft.ifft2(np.fft.ifftshift(image_fft * ctf)).real

    np.testing.assert_allclose(filtered, expected, rtol=1.0e-5)


def test_apply_ctf_tilted_multi_strip_is_finite():
    """At 45 degrees with several strips, every column is covered."""
    rng = np.random.default_rng(0)
    image = rng.standard_normal((64, 96)).astype(np.float32)

    filtered = apply_ctf(
        image,
        tilt_angle_deg=45.0,
        v_size=_PIXEL_SIZE_ANGSTROM,
        defocus_A=_DEFOCUS_ANGSTROM,
        voltage_kv=_VOLTAGE_KEV,
        cs_mm=_CS_MM,
        strip_count=6,
    )

    assert filtered.shape == image.shape
    assert np.all(np.isfinite(filtered))


def test_apply_ctf_b_factor_damps_high_frequencies():
    """A larger B-factor removes more power beyond half Nyquist."""
    rng = np.random.default_rng(0)
    image = rng.standard_normal((64, 96)).astype(np.float32)

    def high_frequency_power(filtered, v_size):
        spectrum = np.fft.fft2(filtered)
        power = np.abs(spectrum) ** 2
        ny, nx = filtered.shape
        frequency_x = np.fft.fftfreq(nx, d=v_size)
        frequency_y = np.fft.fftfreq(ny, d=v_size)
        kx, ky = np.meshgrid(frequency_x, frequency_y, indexing="xy")
        k = np.sqrt(kx**2 + ky**2)
        nyquist = 0.5 / v_size
        return power[k > 0.5 * nyquist].sum()

    kwargs = dict(
        tilt_angle_deg=0.0,
        v_size=_PIXEL_SIZE_ANGSTROM,
        defocus_A=_DEFOCUS_ANGSTROM,
        voltage_kv=_VOLTAGE_KEV,
        cs_mm=_CS_MM,
        strip_count=1,
    )
    filtered_low_b = apply_ctf(image, b_factor=40.0, **kwargs)
    filtered_high_b = apply_ctf(image, b_factor=2000.0, **kwargs)

    power_low_b = high_frequency_power(filtered_low_b, _PIXEL_SIZE_ANGSTROM)
    power_high_b = high_frequency_power(filtered_high_b, _PIXEL_SIZE_ANGSTROM)

    assert power_high_b < power_low_b
