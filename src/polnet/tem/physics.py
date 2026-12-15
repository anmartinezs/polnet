"""Image-formation physics of the ``physics`` acquisition mode.

* Phase and contrast: :func:`sigma_e`, :func:`phase_object`
  (projected excess potential to phase object) and :func:`contrast`
  (CTF-filtered phase to weak-phase contrast).
* Dose: :func:`critical_exposure_e_a2`, :func:`dose_envelope`
  (accumulated-dose amplitude envelope) and the dose-averaged
  exposure filter of one view (:func:`exposure_filter_weight`,
  :func:`exposure_filter`, :func:`apply_exposure_filter`).
* Counting: :func:`intensity0` and :func:`expected_intensity`
  (Beer-Lambert, dose and DQE model), :func:`mtf_transfer` and
  :func:`mtf_blur` (Gaussian detector MTF), :func:`count_electrons`
  (Poisson) and :func:`measured_snr` (variance-ratio SNR).
* Thickness: :func:`thickness_map` (``T = T_slab + W + R``, a
  zero-mean wedge and ripple in the specimen frame) and
  :func:`resample_thickness` (the map in the image frame of one
  tilted view).
"""

from typing import TYPE_CHECKING

import numpy as np
from scipy.ndimage import gaussian_filter

from .ctf import (
    C_SPEED,
    ELEMENTARY_CHARGE,
    ME,
    PLANK,
    wavelength_from_voltage,
)

if TYPE_CHECKING:
    import numpy.typing as npt


def sigma_e(voltage_kv: float) -> float:
    """Interaction constant that turns a projected potential into a phase.

    ``sigma_e = 2 pi gamma m0 e lambda / h^2``, with
    ``gamma = 1 + e V / (m0 c^2)``, ``V = voltage_kv * 1e3`` volts and
    ``lambda`` the relativistic electron wavelength of
    :func:`polnet.tem.ctf.wavelength_from_voltage`. The formula is
    evaluated in SI units and the result, in ``rad / (V * m)``, is
    converted to ``rad / (V * A)`` by multiplying by ``1e-10``.

    Args:
        voltage_kv (float): Accelerating voltage in kV.

    Returns:
        float: The interaction constant in ``rad / (V * A)``. Pinned:
        ``sigma_e(300)`` is ``6.526e-4`` within one percent
        (Kirkland 2010).

    Raises:
        ValueError: If ``voltage_kv`` is not finite or not positive.
    """
    voltage_v = voltage_kv * 1.0e3
    wavelength_m = wavelength_from_voltage(voltage_kv)
    gamma = 1.0 + ELEMENTARY_CHARGE * voltage_v / (ME * C_SPEED**2)
    sigma_per_metre = (
        2.0 * np.pi * gamma * ME * ELEMENTARY_CHARGE * wavelength_m
    ) / PLANK**2
    return sigma_per_metre * 1.0e-10


def critical_exposure_e_a2(k_inv_a: np.ndarray) -> np.ndarray:
    """Critical exposure of Grant and Grigorieff (2015).

    ``Ne(k) = 0.245 k^-1.665 + 2.81`` electrons per square A, with ``k``
    in 1/A (Grant and Grigorieff 2015, eLife 4:e06980).

    Args:
        k_inv_a (np.ndarray): Spatial frequency in 1/A; a scalar is
            accepted too.

    Returns:
        np.ndarray: The critical exposure in e/A^2, float64, shaped as
        ``k_inv_a`` (0-d for a scalar). It is ``inf`` where ``k`` is not
        positive, which makes ``exp(-dose / (2 Ne))`` 1 at ``k = 0``.
    """
    k = np.asarray(k_inv_a, dtype=np.float64)
    safe = np.where(k > 0.0, k, 1.0)
    ne = 0.245 * safe**-1.665 + 2.81
    return np.where(k > 0.0, ne, np.inf)


def dose_envelope(
    k_inv_a: np.ndarray, dose_e_per_a2: float, contrast_dose_e_a2: float
) -> np.ndarray:
    """Amplitude envelope of the accumulated dose.

    ``E(k) = exp(-dose / (2 Ne(k))) * exp(-dose / D0)``, with ``Ne``
    the critical exposure of Grant and Grigorieff
    (:func:`critical_exposure_e_a2`) and ``D0``
    the amplitude e-folding dose of a frequency-independent contrast
    loss. At ``k = 0`` it is ``exp(-dose / D0)``.

    Args:
        k_inv_a (np.ndarray): Spatial frequency in 1/A.
        dose_e_per_a2 (float): Accumulated dose in e/A^2.
        contrast_dose_e_a2 (float): ``D0`` in e/A^2; it must be positive,
            which is not checked here.

    Returns:
        np.ndarray: The amplitude factor, float32, shaped as ``k_inv_a``.
    """
    ne = critical_exposure_e_a2(k_inv_a)
    env = np.exp(-dose_e_per_a2 / (2.0 * ne)) * np.exp(
        -dose_e_per_a2 / contrast_dose_e_a2
    )
    return np.asarray(env, dtype=np.float32)


def exposure_filter_weight(
    k_inv_a: np.ndarray, d_a: float, d_b: float
) -> np.ndarray:
    """Dose-averaged exposure filter of one view (Grant and Grigorieff).

    A frame recorded at accumulated dose ``D`` is weighted by
    ``exp(-D / (2 Nc(k)))`` (:func:`critical_exposure_e_a2`).
    Frame alignment sums the frames of a view, so the view carries
    the average of that weight over its dose interval::

        W(k) = 2 Nc / (d_b - d_a)
               * (exp(-d_a / (2 Nc)) - exp(-d_b / (2 Nc)))

    The voltage dependence of the original paper is ignored (300 kV).
    The limit ``d_b -> d_a`` is the weight ``exp(-d_a / (2 Nc))`` and
    ``W = 1`` at ``k = 0`` and at zero dose.

    Args:
        k_inv_a (np.ndarray): Spatial frequency in 1/A; a scalar is
            accepted too.
        d_a (float): Accumulated dose before the view, in e/A^2.
        d_b (float): Accumulated dose after the view, in e/A^2; it must
            be at least ``d_a``, which is not checked.

    Returns:
        np.ndarray: The weight, float64, shaped as ``k_inv_a`` (a NumPy
        float for a scalar).
    """
    two_nc = 2.0 * critical_exposure_e_a2(k_inv_a)
    with np.errstate(divide="ignore", invalid="ignore"):
        u = (d_b - d_a) / two_nc
        avg = np.where(u > 1e-9, -np.expm1(-u) / u, 1.0 - 0.5 * u)
        return np.exp(-d_a / two_nc) * avg


def exposure_filter(
    shape: tuple[int, int], v_size: float, d_a: float, d_b: float
) -> np.ndarray:
    """Exposure filter of one view on the ``rfft2`` grid.

    Args:
        shape (tuple[int, int]): Image shape ``(ny, nx)``.
        v_size (float): Pixel size in A.
        d_a (float): Accumulated dose before the view, in e/A^2.
        d_b (float): Accumulated dose after the view, in e/A^2.

    Returns:
        np.ndarray: ``W(k)`` (:func:`exposure_filter_weight`), float64,
        of shape ``(ny, nx // 2 + 1)``.
    """
    ky = np.fft.fftfreq(shape[0], d=v_size)[:, None]
    kx = np.fft.rfftfreq(shape[1], d=v_size)[None, :]
    return exposure_filter_weight(np.sqrt(kx**2 + ky**2), d_a, d_b)


def apply_exposure_filter(image: np.ndarray, w: np.ndarray) -> np.ndarray:
    """Multiply a recorded image by an exposure filter in Fourier space.

    Args:
        image (np.ndarray): ``(ny, nx)`` counted image.
        w (np.ndarray): The filter on the ``rfft2`` grid, of shape
            ``(ny, nx // 2 + 1)`` (:func:`exposure_filter`).

    Returns:
        np.ndarray: The filtered image, float32, shaped as ``image``.
    """
    spectrum = np.fft.rfft2(image.astype(np.float64)) * w
    return np.fft.irfft2(spectrum, s=image.shape).astype(np.float32)


def phase_object(p_excess_VA: np.ndarray, voltage_kv: float) -> np.ndarray:
    """Turn a projected excess potential into a phase object.

    Args:
        p_excess_VA (np.ndarray): Projected excess potential in V A (the
            render volume is in volts; the projector sums along the
            beam times the voxel size).
        voltage_kv (float): Accelerating voltage in kV.

    Returns:
        np.ndarray: The phase object ``sigma_e * p_excess_VA`` in
        radians (:func:`sigma_e`), float32, shaped as ``p_excess_VA``.

    Raises:
        ValueError: If ``voltage_kv`` is not finite or not positive.
    """
    phi = sigma_e(voltage_kv) * np.asarray(p_excess_VA)
    return phi.astype(np.float32)


def contrast(phi_filtered: np.ndarray) -> np.ndarray:
    """Weak-phase contrast from the CTF-filtered phase object.

    ``c = 2 * phi_filtered``. With the ``chi`` convention of
    :mod:`polnet.tem.ctf` (positive defocus is underfocus,
    ``chi = cs_term - defocus_term``), the positive sign is the one
    that makes a positive-phase protein blob come out darker than
    the surrounding ice at underfocus, at low frequency; ``-2``
    inverts that contrast.

    Args:
        phi_filtered (np.ndarray): CTF-filtered phase object in radians.

    Returns:
        np.ndarray: The weak-phase contrast, shaped as ``phi_filtered``.
    """
    return 2.0 * phi_filtered


def thickness_map(
    shape_xy: tuple[int, int],
    v_size: float,
    slab_A: float,
    wedge_nm_per_um: float,
    wedge_dir_deg: float,
    ripple_sd_nm: float,
    ripple_length_nm: float,
    rng: np.random.Generator,
) -> np.ndarray:
    """Thickness map of the specimen, ``T = T_slab + W + R``.

    ``W`` is a linear wedge of magnitude ``wedge_nm_per_um`` and
    direction ``wedge_dir_deg`` in the specimen ``xy`` plane (0 along
    ``+x``, the axis across the tilt axis; 90 along ``+y``, the tilt
    axis), measured from the box centre and made zero-mean over the
    box. ``R`` is white noise on the ``xy`` grid, blurred with a
    Gaussian of ``sigma = ripple_length_nm / (2 sqrt(2 ln 2))`` (a
    kernel of full width at half maximum ``ripple_length_nm``), made
    zero-mean and rescaled to standard deviation ``ripple_sd_nm``. Both
    terms are zero-mean, so the map averages to ``slab_A``. In
    :func:`polnet.tem.acquire.simulate` the map enters only the
    clean-ice count (:func:`intensity0`), not the contrast.

    Args:
        shape_xy (tuple[int, int]): ``(nx, ny)`` of the box, in voxels.
        v_size (float): Pixel size in A.
        slab_A (float): Slab thickness in A.
        wedge_nm_per_um (float): Wedge magnitude in nm per um; no wedge
            is added unless it is positive.
        wedge_dir_deg (float): Wedge direction in degrees.
        ripple_sd_nm (float): Standard deviation of the ripple in nm.
            Unless it is positive, no ripple is added and ``rng`` is
            not touched.
        ripple_length_nm (float): Full width at half maximum of the
            Gaussian kernel that blurs the ripple, in nm.
        rng (np.random.Generator): Seeded generator of the ripple's
            white noise.

    Returns:
        np.ndarray: The map in A, float32, of shape ``(ny, nx)``.
    """
    nx, ny = shape_xy
    field = np.full((ny, nx), float(slab_A), dtype=np.float64)
    if wedge_nm_per_um > 0:
        slope = wedge_nm_per_um * 1.0e-3
        phi = np.deg2rad(wedge_dir_deg)
        x = (np.arange(nx) - nx // 2) * v_size
        y = (np.arange(ny) - ny // 2) * v_size
        wedge = slope * (
            np.cos(phi) * x[np.newaxis, :] + np.sin(phi) * y[:, np.newaxis]
        )
        field += wedge - wedge.mean()
    if ripple_sd_nm > 0:
        sigma_px = (
            ripple_length_nm
            * 10.0
            / v_size
            / (2.0 * np.sqrt(2.0 * np.log(2.0)))
        )
        noise = gaussian_filter(rng.standard_normal((ny, nx)), sigma_px)
        noise -= noise.mean()
        std = noise.std()
        if std > 0:
            field += noise * (ripple_sd_nm * 10.0 / std)
    return field.astype(np.float32)


def resample_thickness(map_A: np.ndarray, theta_deg: float) -> np.ndarray:
    """Return the thickness ``T(u / cos theta, y)`` at each image column.

    The projector (:func:`polnet.tem.project.project`) rotates about
    ``y`` through the box centre, taken here as column ``nx // 2``: a
    point at the mid-plane at specimen ``x`` is taken to land on column
    ``nx // 2 + (x - nx // 2) cos theta``, for either sign of ``theta``,
    which is within about half a column of where the projector puts it
    (``tests/unit/test_thickness_map.py`` checks it to one column). The
    ray at column ``u`` therefore crosses the mid-plane at
    ``x = nx // 2 + (u - nx // 2) / cos theta``, with ``cos theta``
    floored at ``1e-6``. The map is interpolated linearly along ``x``;
    columns beyond the box take the edge value.

    Args:
        map_A (np.ndarray): ``(ny, nx)`` thickness map in A.
        theta_deg (float): Specimen angle of the view in degrees.

    Returns:
        np.ndarray: ``(ny, nx)`` float64 array in A, the thickness normal
        to the slab.
    """
    nx = map_A.shape[1]
    cos_theta = max(np.cos(np.deg2rad(theta_deg)), 1.0e-6)
    centre = nx // 2
    pos = centre + (np.arange(nx) - centre) / cos_theta
    pos = np.clip(pos, 0.0, nx - 1.0)
    lo = np.minimum(np.floor(pos).astype(int), max(nx - 2, 0))
    frac = pos - lo
    m = map_A.astype(np.float64)
    hi = np.minimum(lo + 1, nx - 1)
    return m[:, lo] * (1.0 - frac) + m[:, hi] * frac


def intensity0(
    theta_deg: float,
    dose_tilt_e_per_A2: float,
    v_size: float,
    slab_thickness_A: "npt.ArrayLike",
    mean_free_path_nm: float,
    dqe: float,
) -> float | np.ndarray:
    """Return the expected electron count per pixel on clean ice.

    ``I0 = dose_tilt * v_size^2 * exp(-T_nm / (mfp_nm * cos theta))
    * dqe``, with ``T_nm = slab_thickness_A / 10`` and ``cos theta``
    floored at ``1e-6`` so a 90-degree tilt does not divide by zero.

    Args:
        theta_deg (float): Tilt angle in degrees.
        dose_tilt_e_per_A2 (float): Dose delivered at this tilt, in e/A^2.
        v_size (float): Pixel size in A.
        slab_thickness_A (npt.ArrayLike): Slab thickness in A: a scalar,
            or an array such as the thickness already resampled to the
            view by :func:`resample_thickness`.
        mean_free_path_nm (float): Electron mean free path in nm.
        dqe (float): Detector quantum efficiency, in ``(0, 1]`` (not
            checked here).

    Returns:
        float | np.ndarray: The expected count in e/pixel: a float for a
        scalar thickness, an array of its shape for an array.
    """
    cos_theta = max(np.cos(np.deg2rad(theta_deg)), 1.0e-6)
    slab_thickness_nm = np.asarray(slab_thickness_A) / 10.0
    attenuation = np.exp(-slab_thickness_nm / (mean_free_path_nm * cos_theta))
    count = dose_tilt_e_per_A2 * v_size**2 * attenuation * dqe
    if np.ndim(count) == 0:
        return float(count)
    return count


def expected_intensity(i0: float | np.ndarray, c: np.ndarray) -> np.ndarray:
    """Return the expected electron count per pixel, clipped at zero.

    Args:
        i0 (float | np.ndarray): Expected count on clean ice in e/pixel:
            a float or an array that broadcasts against ``c``.
        c (np.ndarray): Weak-phase contrast, same shape as the image.

    Returns:
        np.ndarray: ``i0 * (1 + c)``, clipped at zero, float32.
    """
    intensity = i0 * (1.0 + np.asarray(c))
    return np.clip(intensity, 0.0, None).astype(np.float32)


def count_electrons(i: np.ndarray, rng: np.random.Generator) -> np.ndarray:
    """Draw a Poisson electron count for every pixel.

    A negative expected count is clamped to zero before the draw:
    :func:`mtf_blur` rings around the pixels that
    :func:`expected_intensity` clipped at zero, so the blurred
    expectation can dip slightly below zero next to them. A
    non-negative expectation is drawn as it is.

    Args:
        i (np.ndarray): Expected electron count per pixel, in e/pixel;
            not modified.
        rng (np.random.Generator): Seeded random number generator.

    Returns:
        np.ndarray: The counted image in electrons per pixel, float32.

    Raises:
        ValueError: If an expected count is ``NaN``.
    """
    return rng.poisson(np.maximum(i, 0.0)).astype(np.float32)


def mtf_transfer(shape: tuple[int, int], sigma_px: float) -> np.ndarray:
    """Gaussian MTF multiplier on the ``rfft2`` grid.

    The multiplier is ``exp(-2 pi^2 sigma_px^2 (kx^2 + ky^2))`` with
    ``k`` in cycles per pixel.

    Args:
        shape (tuple[int, int]): Image shape ``(ny, nx)``.
        sigma_px (float): Gaussian MTF sigma in pixels.

    Returns:
        np.ndarray: The multiplier, float64, of shape
        ``(ny, nx // 2 + 1)``.
    """
    ky = np.fft.fftfreq(shape[0])[:, None]
    kx = np.fft.rfftfreq(shape[1])[None, :]
    return np.exp(-2.0 * np.pi**2 * sigma_px**2 * (kx**2 + ky**2))


def mtf_blur(counts: np.ndarray, sigma_px: float) -> np.ndarray:
    """Blur an image with the detector's MTF.

    The image is multiplied in Fourier space by
    ``exp(-2 pi^2 sigma_px^2 (kx^2 + ky^2))``
    (:func:`mtf_transfer`), the transform of a continuous Gaussian of
    standard deviation ``sigma_px``. The operator is isotropic by
    construction: it depends on ``kx^2 + ky^2`` only. A sampled
    sub-pixel Gaussian kernel (``scipy.ndimage.gaussian_filter``) is
    separable and aliased instead: at sigma 0.45 px it gives an
    axis-over-diagonal power ratio of 1.17 at 0.40 and 1.42 at 0.49
    cycles/px. The transform is periodic and the image is not padded;
    the multiplier stops at Nyquist, so a non-negative image with sharp
    features can come out with negative values. The acquisition applies
    the blur to the expected intensity, before Poisson counting, so the
    counted noise stays white.

    Args:
        counts (np.ndarray): ``(ny, nx)`` image in electrons per pixel
            (the acquisition passes the expected intensity).
        sigma_px (float): Gaussian MTF sigma in pixels.

    Returns:
        np.ndarray: The blurred image, float32, shaped as ``counts``; for
        ``sigma_px == 0.0`` a float32 copy of the input.
    """
    if sigma_px == 0.0:
        return np.array(counts, dtype=np.float32)
    spectrum = np.fft.rfft2(counts.astype(np.float64))
    spectrum *= mtf_transfer(counts.shape, sigma_px)
    return np.fft.irfft2(spectrum, s=counts.shape).astype(np.float32)


def measured_snr(signal: np.ndarray, image: np.ndarray) -> float:
    """Variance-ratio SNR of one acquired tilt.

    ``noise = image - signal``,
    ``snr = var(signal) / var(noise)``.

    Args:
        signal (np.ndarray): The noise-free image; the acquisition passes
            the MTF-blurred expected electron count per pixel, the
            Poisson mean of the counted view.
        image (np.ndarray): The recorded image; the acquisition passes
            the counted view, after the exposure filter when it is on.

    Returns:
        float: The measured variance-ratio SNR.
    """
    noise = image - signal
    return float(np.var(signal) / np.var(noise))
