"""Strip-based contrast transfer function (CTF) of a tilted view.

:class:`StripCTF` filters a 2-D image with an isotropic CTF
(spherical aberration, amplitude contrast, optional phase shift,
B-factor envelope) whose defocus follows the tilt: the image is cut
into vertical strips, each filtered at its mean local defocus and
blended with its neighbours. :func:`apply_ctf` is the entry point
and returns the filtered image; :func:`wavelength_from_voltage`
gives the relativistic electron wavelength. Astigmatism, anisotropic
magnification, beam tilt, higher-order aberrations and separate
temporal/spatial coherence envelopes are not modelled.

Convention (defocus, ``chi`` and the CTF are defined together; a
single sign cannot be changed alone)::

    positive defocus = underfocus
    chi          = cs_term - defocus_term
    cs_term      = (pi / 2) * Cs * lambda**3 * k**4
    defocus_term = pi * lambda * df * k**2
    CTF(k, df)   = sin(chi(k, df) - phase_shift - asin(A)) * E(k)
    E(k)         = exp(-B * k**2 / 4)

Ported from tem-tomo (``src/tem_tomo/modelling/optics/ctf.py``, tag
v1.0.0), by Charline Rougier (Thermo Fisher Scientific) and Antonio
Martinez-Sanchez.
"""

from __future__ import annotations

import logging
import math

import numpy as np

# One millimetre is 10^7 A.
_ANGSTROM_PER_MM = 1.0e7
# Exact SI constants.
PLANK = 6.62607015e-34  # J s
ME = 9.1093837015e-31  # kg
ELEMENTARY_CHARGE = 1.602176634e-19  # C
C_SPEED = 2.99792458e8  # m s^-1

logger = logging.getLogger(__name__)  # verbose output goes through logging


def wavelength_from_voltage(voltage_kv: float) -> float:
    """Relativistic electron wavelength in metres.

    ``lambda = h c / sqrt(E^2 + 2 E m0 c^2)``, with ``E = e V``.

    Args:
        voltage_kv (float): Accelerating voltage in kV (the beam energy
            in keV).

    Returns:
        float: The relativistic electron wavelength in metres.

    Raises:
        ValueError: If ``voltage_kv`` is not finite or not positive.
    """
    if not np.isfinite(voltage_kv) or voltage_kv <= 0:
        raise ValueError("voltage_kv must be a finite positive value")

    E = ELEMENTARY_CHARGE * voltage_kv * 1.0e3  # Beam energy in J
    lamb = (PLANK * C_SPEED) / math.sqrt((E**2 + 2 * E * ME * C_SPEED**2))
    return lamb


class StripCTF:
    """Strip-based contrast transfer function (CTF) of a tilted view.

    A tilted specimen does not have one defocus value across the complete
    projection. The image is therefore divided into vertical strips. Each
    strip is filtered with the CTF evaluated at its mean local defocus,
    and neighbouring strips are blended through overlapping tapered regions.

    Args:
        v_size (float): Pixel size in A.
        defocus_A (float): Defocus in A, positive for underfocus.
        voltage_kv (float): Accelerating voltage in kV.
        cs_mm (float): Spherical aberration in mm.
        amplitude_contrast (float): Amplitude contrast fraction in
            ``[0, 1)``.
        phase_shift_deg (float): Phase shift in degrees.
        overlap (int): Number of columns a strip is extended by on each
            side to blend with its neighbours, capped at half the width
            of the narrowest strip.
        strip_count (int): Number of strips to divide the image into,
            capped at its number of columns. With 1 the whole image is
            filtered at ``defocus_A`` and the tilt is not used.
        b_factor (float): B-factor of the envelope ``exp(-B k^2 / 4)``,
            in A^2.
        verbose (bool): Logs, at debug level, a summary of the parameters
            and the per-strip defocus values.

    Raises:
        ValueError: If ``v_size``, ``defocus_A``, ``voltage_kv``,
            ``cs_mm``, ``amplitude_contrast``, ``phase_shift_deg`` or
            ``b_factor`` is not finite; if ``v_size`` or ``voltage_kv``
            is not positive; if ``defocus_A``, ``cs_mm``, ``overlap`` or
            ``b_factor`` is negative; if ``amplitude_contrast`` is
            outside ``[0, 1)``; or if ``strip_count`` is below 1.
    """

    def __init__(
        self,
        v_size: float,
        defocus_A: float,
        voltage_kv: float,
        cs_mm: float,
        amplitude_contrast: float = 0.07,
        phase_shift_deg: float = 0.0,
        overlap: int = 3,
        strip_count: int = 6,
        b_factor: float = 40.0,
        verbose: bool = False,
    ) -> None:
        self.v_size = float(v_size)
        self.defocus_A = float(defocus_A)
        self.voltage_kv = float(voltage_kv)
        self.cs_mm = float(cs_mm)
        self.amplitude_contrast = float(amplitude_contrast)
        self.phase_shift_deg = float(phase_shift_deg)
        self.overlap = int(overlap)
        # The defaults (strip_count=6, b_factor=40.0) are the same as
        # apply_ctf's, so the class and the entry point agree.
        self.strip_count = int(strip_count)
        self.b_factor = float(b_factor)
        self.verbose = bool(verbose)

        # Input checks.
        self._validate_parameters()

    def _validate_parameters(self) -> None:
        """Reject invalid values before any Fourier-space calculation."""
        finite_parameters = {
            "v_size": self.v_size,
            "defocus_A": self.defocus_A,
            "voltage_kv": self.voltage_kv,
            "cs_mm": self.cs_mm,
            "amplitude_contrast": self.amplitude_contrast,
            "phase_shift_deg": self.phase_shift_deg,
            "b_factor": self.b_factor,
        }
        for name, value in finite_parameters.items():
            if not np.isfinite(value):
                raise ValueError(f"{name} must be finite")

        if self.v_size <= 0:
            raise ValueError("v_size must be positive")
        if self.defocus_A < 0:
            raise ValueError(
                "defocus_A must be non-negative under the convention "
                "used in this file"
            )
        if self.voltage_kv <= 0:
            raise ValueError("voltage_kv must be positive")
        if self.cs_mm < 0:
            raise ValueError("cs_mm must be non-negative")
        if not 0.0 <= self.amplitude_contrast < 1.0:
            raise ValueError("amplitude_contrast must be in [0, 1)")
        if self.overlap < 0:
            raise ValueError("overlap must be non-negative")
        if self.strip_count < 1:
            raise ValueError("strip_count must be at least 1")
        if self.b_factor < 0:
            raise ValueError("b_factor must be non-negative")

    @staticmethod
    def _ctf_at_defocus(
        *,
        defocus_A: float,
        wavelength_A: float,
        cs_A: float,
        k2: np.ndarray,
        phase_shift_rad: float,
        amplitude_phase_rad: float,
        envelope: np.ndarray,
    ) -> np.ndarray:
        """Evaluate the CTF at one defocus value.

        Args:
            defocus_A (float): Defocus in A.
            wavelength_A (float): Electron wavelength in A.
            cs_A (float): Spherical aberration in A.
            k2 (np.ndarray): Squared spatial frequency on the grid, in
                1/A^2.
            phase_shift_rad (float): Phase shift in radians.
            amplitude_phase_rad (float): Amplitude contrast phase in
                radians.
            envelope (np.ndarray): Envelope ``E(k)`` on the grid of
                ``k2``.

        Returns:
            np.ndarray: The CTF at that defocus, with the shape of
            ``k2``.
        """
        # Positive defocus => underfocus.
        defocus_term = np.pi * wavelength_A * defocus_A * k2
        cs_term = 0.5 * np.pi * cs_A * wavelength_A**3 * k2**2

        aberration_phase = cs_term - defocus_term
        ctf = np.sin(aberration_phase - phase_shift_rad - amplitude_phase_rad)

        return ctf * envelope

    def apply(
        self,
        mic: np.ndarray,
        *,
        tilt_angle_deg: float,
    ) -> tuple[np.ndarray, np.ndarray]:
        """Apply the CTF to one 2-D micrograph.

        With more than one strip, the local defocus is
        ``defocus + x * tan(tilt)``, with ``x`` the column offset from the
        image centre in A, so a positive angle puts more underfocus at
        larger ``x``; a strip takes the mean over its own columns.

        Args:
            mic (np.ndarray): 2-D micrograph to be filtered (not modified).
            tilt_angle_deg (float): Tilt angle in degrees. The tilt axis
                is the image's vertical (y) axis.

        Returns:
            tuple[np.ndarray, np.ndarray]: ``filtered``, the filtered
            micrograph, and ``diagnostic_ctf_map``, both float32 and
            shaped as ``mic``. The map is a diagnostic output only, not
            used by the pipeline: the CTFs of the strips on the centred
            frequency grid, each cut to its strip's columns and averaged
            with the blending weights where strips overlap (the single
            CTF when ``strip_count`` is 1).

        Raises:
            ValueError: If ``mic`` is not 2-D, is empty or contains a
                ``NaN`` or an infinite value, or if ``tilt_angle_deg`` is
                not finite.
            RuntimeError: If an image column is covered by no strip (an
                internal check of the strip layout).
        """
        mic = np.asarray(mic, dtype=np.float32)

        # Input checks.
        if mic.ndim != 2:
            raise ValueError("StripCTF expects a 2-D image")
        if mic.size == 0:
            raise ValueError("StripCTF cannot process an empty image")
        if not np.all(np.isfinite(mic)):
            raise ValueError("Input image contains NaN or infinite values")
        if not np.isfinite(tilt_angle_deg):
            raise ValueError("tilt_angle_deg must be finite")

        if self.verbose:
            self._print_parameters(mic.shape, float(tilt_angle_deg))

        # Convert the parameters to A to avoid powers of ten in the
        # phase equation.
        wavelength_A = wavelength_from_voltage(self.voltage_kv) * 1.0e10
        cs_A = self.cs_mm * _ANGSTROM_PER_MM

        # Construct a centred spatial-frequency grid.
        #
        # np.fft.fftfreq returns the frequencies in the native FFT ordering,
        # where zero frequency is at array index 0. Applying fftshift moves
        # zero frequency to the geometric centre of the array. The CTF and the
        # image Fourier transform are both kept in this centred ordering.
        ny, nx = mic.shape
        frequency_x = np.fft.fftshift(np.fft.fftfreq(nx, d=self.v_size))
        frequency_y = np.fft.fftshift(np.fft.fftfreq(ny, d=self.v_size))
        kx, ky = np.meshgrid(frequency_x, frequency_y, indexing="xy")
        k2 = kx**2 + ky**2  # Squared centred spatial-frequency magnitude.

        # Build the envelope and phase offsets
        envelope = np.exp(-0.25 * self.b_factor * k2)
        phase_shift_rad = np.deg2rad(self.phase_shift_deg)
        amplitude_phase_rad = np.arcsin(self.amplitude_contrast)

        # Centre the image Fourier transform so that it has exactly the same
        # frequency ordering as the centred CTF grid above.
        mic_fft = np.fft.fftshift(np.fft.fft2(mic))

        # constant defocus case: no need to split into strips
        if self.strip_count < 2:
            ctf = self._ctf_at_defocus(
                defocus_A=self.defocus_A,
                wavelength_A=wavelength_A,
                cs_A=cs_A,
                k2=k2,
                phase_shift_rad=phase_shift_rad,
                amplitude_phase_rad=amplitude_phase_rad,
                envelope=envelope,
            )
            # The product is currently in centred Fourier ordering. Move it
            # back to native FFT ordering before applying the inverse FFT.
            filtered = np.fft.ifft2(np.fft.ifftshift(mic_fft * ctf)).real
            return filtered.astype(np.float32), ctf.astype(np.float32)

        # Taking into account the tilt: defocus ramp case
        # The tilt axis is y, so x is the direction perpendicular to the
        # tilt axis. x=0 is placed at the geometric image centre.
        # Using tan(theta) as the mic is the projection not the specimen
        tilt_angle_rad = np.deg2rad(tilt_angle_deg)
        x_coordinates_A = (
            np.arange(nx, dtype=np.float64) - (nx - 1) / 2.0
        ) * self.v_size
        defocus_profile_A = self.defocus_A + x_coordinates_A * np.tan(
            tilt_angle_rad
        )

        # Define strip cores and their overlap
        # The number of strips cannot exceed the number of image columns. Each
        # core belongs to exactly one strip; overlap is added only for
        # blending.
        number_of_strips = min(self.strip_count, nx)
        strip_edges = np.linspace(0, nx, number_of_strips + 1, dtype=int)

        minimum_core_width = int(np.min(np.diff(strip_edges)))
        overlap_pixels = min(self.overlap, minimum_core_width // 2)

        # Accumulators
        output_sum = np.zeros_like(mic, dtype=np.float64)
        output_weights = np.zeros_like(mic, dtype=np.float64)
        diagnostic_ctf_sum = np.zeros_like(mic, dtype=np.float64)
        diagnostic_ctf_weights = np.zeros_like(mic, dtype=np.float64)

        for strip_index in range(number_of_strips):
            # core regions determine the position and defocus of each strip.
            core_start = int(strip_edges[strip_index])
            core_stop = int(strip_edges[strip_index + 1])

            # Extend the core by the overlap
            start = max(0, core_start - overlap_pixels)
            stop = min(nx, core_stop + overlap_pixels)

            # The defocus is computed from the strip core, not
            # from the strip + overlap
            strip_defocus_A = float(
                np.mean(defocus_profile_A[core_start:core_stop])
            )

            if self.verbose:
                logger.debug(
                    "[StripCTF] strip %d/%d: core=%d:%d, region=%d:%d, "
                    "defocus=%.2f A, overlap=%d px",
                    strip_index + 1,
                    number_of_strips,
                    core_start,
                    core_stop,
                    start,
                    stop,
                    strip_defocus_A,
                    overlap_pixels,
                )

            # Evaluate the CTF at this strip's mean defocus
            strip_ctf = self._ctf_at_defocus(
                defocus_A=strip_defocus_A,
                wavelength_A=wavelength_A,
                cs_A=cs_A,
                k2=k2,
                phase_shift_rad=phase_shift_rad,
                amplitude_phase_rad=amplitude_phase_rad,
                envelope=envelope,
            )
            # mic_fft and strip_ctf are both centred. The inverse transform
            # expects native FFT ordering, so undo the centring first.
            strip_filtered_image = np.fft.ifft2(
                np.fft.ifftshift(mic_fft * strip_ctf)
            ).real
            filtered_region = strip_filtered_image[:, start:stop]

            region_width = stop - start
            strip_weight_1d = np.ones(region_width, dtype=np.float64)
            left_halo_width = core_start - start
            right_halo_width = stop - core_stop

            if left_halo_width > 0:
                strip_weight_1d[:left_halo_width] = np.linspace(
                    0.0,
                    1.0,
                    left_halo_width + 1,
                    dtype=np.float64,
                )[:-1]

            if right_halo_width > 0:
                strip_weight_1d[-right_halo_width:] = np.linspace(
                    1.0,
                    0.0,
                    right_halo_width + 1,
                    dtype=np.float64,
                )[1:]

            strip_weight = strip_weight_1d[None, :]

            output_sum[:, start:stop] += filtered_region * strip_weight
            output_weights[:, start:stop] += strip_weight

            # The diagnostic CTF map is not used by the pipeline. Because the
            # CTF is computed on a centred frequency grid, no additional
            # fftshift is required before saving this diagnostic output.
            diagnostic_ctf_sum[:, start:stop] += (
                strip_ctf[:, start:stop] * strip_weight
            )
            diagnostic_ctf_weights[:, start:stop] += strip_weight

        # Every column must be covered by a strip.
        if not np.all(output_weights > 0.0):
            raise RuntimeError(
                "Some image columns were not covered by a CTF strip"
            )

        filtered = output_sum / output_weights

        # Debug map. Its Fourier origin is already at the array centre because
        # every strip CTF was evaluated using the centred frequency grid.
        diagnostic_ctf_map = np.zeros_like(diagnostic_ctf_sum)
        valid_ctf_weights = diagnostic_ctf_weights > 0.0
        diagnostic_ctf_map[valid_ctf_weights] = (
            diagnostic_ctf_sum[valid_ctf_weights]
            / diagnostic_ctf_weights[valid_ctf_weights]
        )

        return filtered.astype(np.float32), diagnostic_ctf_map.astype(
            np.float32
        )

    def _print_parameters(
        self,
        image_shape: tuple[int, int],
        tilt_angle_deg: float,
    ) -> None:
        """Log the parameters, the tilt angle and the image shape.

        Logged at debug level whatever ``verbose`` is: the caller tests it.

        Args:
            image_shape (tuple[int, int]): Shape of the input image.
            tilt_angle_deg (float): Tilt angle in degrees.
        """
        # Logged, not printed, so verbose output respects the caller's
        # logging configuration.
        logger.debug(
            "[StripCTF] Parameters:\n"
            "  v_size              : %s A\n"
            "  defocus_A           : %s A\n"
            "  voltage_kv          : %s kV\n"
            "  cs_mm               : %s mm\n"
            "  amplitude_contrast  : %s\n"
            "  phase_shift_deg     : %s deg\n"
            "  b_factor            : %s A^2\n"
            "  strip_count         : %s\n"
            "  overlap             : %s px\n"
            "  tilt_angle_deg      : %s deg\n"
            "  image_shape         : %s",
            self.v_size,
            self.defocus_A,
            self.voltage_kv,
            self.cs_mm,
            self.amplitude_contrast,
            self.phase_shift_deg,
            self.b_factor,
            self.strip_count,
            self.overlap,
            tilt_angle_deg,
            image_shape,
        )


def apply_ctf(
    image: np.ndarray,
    *,
    tilt_angle_deg: float,
    v_size: float,
    defocus_A: float,
    voltage_kv: float,
    cs_mm: float,
    amplitude_contrast: float = 0.07,
    phase_shift_deg: float = 0.0,
    overlap: int = 3,
    strip_count: int = 6,
    b_factor: float = 40.0,
    verbose: bool = False,
) -> np.ndarray:
    """Filter one image with the strip CTF and return only the image.

    Builds a :class:`StripCTF` and applies it; the diagnostic CTF map of
    :meth:`StripCTF.apply` is dropped.

    Args:
        image (np.ndarray): 2-D micrograph to be filtered.
        tilt_angle_deg (float): Tilt angle in degrees. The tilt axis is
            the image's vertical (y) axis. The local defocus is
            ``defocus + x * tan(tilt)``, with ``x`` the column offset
            from the image centre, so a positive angle puts more
            underfocus at larger ``x``.
        v_size (float): Pixel size in A.
        defocus_A (float): Defocus in A, positive for underfocus.
        voltage_kv (float): Accelerating voltage in kV.
        cs_mm (float): Spherical aberration in mm.
        amplitude_contrast (float): Amplitude contrast fraction in
            ``[0, 1)``.
        phase_shift_deg (float): Phase shift in degrees.
        overlap (int): Number of columns a strip is extended by on each
            side to blend with its neighbours.
        strip_count (int): Number of strips to divide the image into;
            with 1 the tilt is not used.
        b_factor (float): B-factor of the envelope, in A^2.
        verbose (bool): Logs, at debug level, a summary of the parameters
            and the per-strip defocus values.

    Returns:
        np.ndarray: The filtered micrograph, float32, shaped as ``image``.

    Raises:
        ValueError: If a parameter is one :class:`StripCTF` rejects (see
            its ``Raises``), if ``image`` is not 2-D, is empty or
            contains a ``NaN`` or an infinite value, or if
            ``tilt_angle_deg`` is not finite.
        RuntimeError: If an image column is covered by no strip (an
            internal check of the strip layout).
    """
    model = StripCTF(
        v_size=v_size,
        defocus_A=defocus_A,
        voltage_kv=voltage_kv,
        cs_mm=cs_mm,
        amplitude_contrast=amplitude_contrast,
        phase_shift_deg=phase_shift_deg,
        overlap=overlap,
        strip_count=strip_count,
        b_factor=b_factor,
        verbose=verbose,
    )
    # Only the filtered image is returned: the diagnostic CTF map of
    # StripCTF.apply is discarded and nothing is written to disk.
    filtered, _diagnostic_ctf_map = model.apply(
        image, tilt_angle_deg=tilt_angle_deg
    )

    return filtered
