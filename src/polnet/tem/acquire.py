"""Acquisition orchestrator: volume -> tilt series (-> reconstruction).

:func:`simulate` builds the tilt scheme, forward-projects the volume
(:func:`polnet.tem.project.project`), turns every view into a noisy
micrograph in acquisition order, misaligns the stack, writes the
tilt series and, when asked, reconstructs it with
:func:`polnet.tem.recon.reconstruct`. :class:`TemResult` is the run
summary it returns. The ``.tem`` key ``NOISE_MODE`` selects the view model:

* ``"physics"``: the volume is the electrostatic potential in volts.
  The projected excess potential becomes a phase object, is
  CTF-filtered, multiplied by the accumulated-dose envelope, turned
  into weak-phase contrast, combined with the Beer-Lambert dose
  model into an expected electron count, blurred by the detector MTF
  and Poisson-counted (:mod:`polnet.tem.physics`).
* ``"gaussian"``: the mean-subtracted projection is CTF-filtered and
  zero-mean Gaussian noise is added at a variance-ratio SNR.
"""

import dataclasses
import logging
from pathlib import Path
from typing import TYPE_CHECKING

import mrcfile
import numpy as np

from ..utils import lio
from . import physics as tem_physics
from . import recon
from .ctf import apply_ctf
from .detector import build_tilt_scheme, gaussian_noise, misalign, resolve_snr
from .project import project

if TYPE_CHECKING:  # annotations only
    import os

logger = logging.getLogger(__name__)


def _apply_dose_envelope(
    image: np.ndarray,
    v_size: float,
    dose_e_per_a2: float,
    contrast_dose_e_a2: float,
) -> np.ndarray:
    """Multiply an image by the isotropic dose envelope in Fourier space.

    Args:
        image (np.ndarray): ``(ny, nx)`` CTF-filtered image.
        v_size (float): Pixel size in A.
        dose_e_per_a2 (float): Accumulated dose at the end of the view,
            in e/A^2.
        contrast_dose_e_a2 (float): Amplitude e-folding dose ``D0``, in
            e/A^2.

    Returns:
        np.ndarray: The filtered image, float32, same shape as ``image``.
    """
    ky = np.fft.fftfreq(image.shape[0], d=v_size)[:, None]
    kx = np.fft.rfftfreq(image.shape[1], d=v_size)[None, :]
    env = tem_physics.dose_envelope(
        np.sqrt(kx**2 + ky**2), dose_e_per_a2, contrast_dose_e_a2
    )
    spectrum = np.fft.rfft2(image.astype(np.float64)) * env
    return np.fft.irfft2(spectrum, s=image.shape).astype(np.float32)


def _label(path: "str | os.PathLike", label: str) -> None:
    """Add an MRC label to an already-written file.

    The label is added with ``mrcfile``'s ``add_label``, as
    :func:`polnet.render.writer.finalize` does.

    Args:
        path (str | os.PathLike): Path of a file already written by
            :func:`polnet.utils.lio.write_mrc`.
        label (str): Free-text label appended to the MRC header (e.g.
            ``"polnet tem: mode=physics unit=counts"``).
    """
    with mrcfile.mmap(str(path), mode="r+") as mrc:
        mrc.add_label(label)


@dataclasses.dataclass
class TemResult:
    """Summary of one acquisition run.

    Attributes:
        snr (float): The record's ``snr``. In ``gaussian`` mode, the
            variance-ratio target (``DETECTOR_SNR``, drawn when it is a
            range). In ``physics`` mode, the mean over the views of the
            measured variance ratio
            (:func:`polnet.tem.physics.measured_snr` of the MTF-blurred
            expected count and the recorded view).
        noise_mode (str): ``"physics"`` or ``"gaussian"``.
        tilt_angles (list[float]): The sorted tilt angles in degrees (the
            stage angles).
        specimen_angles (list[float]): The sorted specimen angles in
            degrees: the stage angles minus ``TILT_OFFSET_DEG``. They are
            the angles of the reconstruction, written to ``tangs.tlt``
            with two decimals.
        true_specimen_angles (list[float]): The sorted specimen angles
            the projection, the CTF tilt and the thickness term used, in
            degrees: ``specimen_angles`` plus the
            ``TILT_ANGLE_JITTER_DEG`` normal error, and equal to
            ``specimen_angles`` when the key is 0.
        tem_params (dict): The validated ``.tem`` parameter dict, the
            object that was passed in.
        commands (list[list[str]]): Every IMOD command line the stage
            ran, as argv lists in run order (``ctfphaseflip`` then
            ``tilt`` when flipping, else just ``tilt``); empty when
            ``rec`` was not requested.
        thickness_map (dict | None): In ``physics`` mode, the record's
            ``thickness_map`` entry: the resolved ``wedge_nm_per_um``,
            ``wedge_dir_deg``, ``ripple_sd_nm`` and ``ripple_length_nm``,
            the field's ``min_A``, ``max_A`` and ``mean_A``, and
            ``view_mean_count``, the mean clean-ice count of each view in
            sorted tilt order. ``None`` in ``gaussian`` mode.
        exposure_filter (dict | None): In ``physics`` mode, the
            ``EXPOSURE_FILTER`` value (``key``) and the filter weight of
            each view at Nyquist (``weight_nyquist``) and at 1/30 A
            (``weight_30A``), in sorted tilt order (1 when the key is
            ``"none"``). ``None`` in ``gaussian`` mode, which
            ignores the key.
    """

    snr: float
    noise_mode: str
    tilt_angles: list[float]
    specimen_angles: list[float]
    true_specimen_angles: list[float]
    tem_params: dict
    commands: list[list[str]] = dataclasses.field(default_factory=list)
    thickness_map: dict | None = None
    exposure_filter: dict | None = None


def _resolve_thickness_map(
    shape_xy: tuple[int, int],
    v_size: float,
    slab_A: float,
    tem_params: dict,
    rng: np.random.Generator,
) -> tuple[dict, np.ndarray | None]:
    """Resolve the four ``THICKNESS_*`` keys and build the map.

    A list key is drawn with :func:`resolve_snr`'s convention, in the
    order wedge, direction, ripple sd, ripple length; a scalar key
    does not touch ``rng``. The direction is reduced modulo 360.

    Args:
        shape_xy (tuple[int, int]): ``(nx, ny)`` of the box in voxels.
        v_size (float): Pixel size in A.
        slab_A (float): The render record's slab thickness in A.
        tem_params (dict): Validated ``.tem`` parameter dict.
        rng (np.random.Generator): Seeded generator.

    Returns:
        tuple[dict, np.ndarray | None]: The record entry (without
        ``view_mean_count``) and the map, which is ``None`` when the
        wedge and the ripple are both 0 (the scalar slab is then used as
        is).

    Raises:
        ValueError: If the map's minimum is below 0.2 of ``slab_A``.
    """
    wedge = resolve_snr(tem_params["THICKNESS_WEDGE_NM_PER_UM"], rng)
    direction = resolve_snr(tem_params["THICKNESS_WEDGE_DIR_DEG"], rng) % 360
    sd = resolve_snr(tem_params["THICKNESS_RIPPLE_SD_NM"], rng)
    length = resolve_snr(tem_params["THICKNESS_RIPPLE_LENGTH_NM"], rng)
    tmap = None
    if wedge > 0 or sd > 0:
        tmap = tem_physics.thickness_map(
            shape_xy, v_size, slab_A, wedge, direction, sd, length, rng
        )
        lowest = float(tmap.min())
        if lowest < 0.2 * slab_A:
            raise ValueError(
                f"thickness map minimum {lowest:.1f} A is below 0.2 of "
                f"the slab ({slab_A:.1f} A); wedge {wedge} nm/um, "
                f"ripple sd {sd} nm"
            )
    field = np.full(1, slab_A, dtype=np.float32) if tmap is None else tmap
    record = {
        "wedge_nm_per_um": wedge,
        "wedge_dir_deg": direction,
        "ripple_sd_nm": sd,
        "ripple_length_nm": length,
        "min_A": float(field.min()),
        "max_A": float(field.max()),
        "mean_A": float(field.mean(dtype=np.float64)),
    }
    return record, tmap


def simulate(
    volume: np.ndarray,
    v_size: float,
    tem_params: dict,
    rng: np.random.Generator,
    work_dir: "str | os.PathLike",
    mics_path: "str | os.PathLike | None",
    rec_path: "str | os.PathLike | None",
    device: str = "cpu",
    budget_gb: float = 4.0,
    physical: dict | None = None,
) -> TemResult:
    """Simulate a tilt series and, optionally, reconstruct it.

    The volume is projected at every angle of the tilt scheme
    (:func:`polnet.tem.detector.build_tilt_scheme`); each view is
    CTF-filtered and made noisy, in acquisition order, by the
    ``NOISE_MODE`` model of the module docstring, and the sorted stack
    is misaligned once (:func:`polnet.tem.detector.misalign`) and
    written to ``mics_path`` when given. When ``rec_path`` is given, its
    contrast stack is reconstructed (:func:`polnet.tem.recon.reconstruct`,
    which leaves its files in ``work_dir``): ``(counts - I0) / I0`` in
    ``physics`` mode, ``I0`` being the view's mean clean-ice count, and
    the view minus its own mean in ``gaussian`` mode.

    The projection, the CTF tilt and the thickness term use the result's
    ``true_specimen_angles``, whose ``TILT_ANGLE_JITTER_DEG`` error is
    drawn from ``rng`` before anything else when the key is positive.
    The reconstruction uses ``specimen_angles``; the scheme, the
    acquisition order, the dose and the misalignment keep the stage
    angles (:class:`TemResult`).

    In ``physics`` mode ``work_dir / "signal_mics.mrc"`` is written too,
    whatever ``mics_path`` and ``rec_path`` are: the noise-free contrast
    after the CTF and the dose envelope, before the detector MTF and the
    Poisson counting, in sorted tilt order and not misaligned.

    The ``physics`` model is linear in the phase, so a strong phase
    object can drive the contrast of a pixel below -1. Its expected
    count is then clipped at zero
    (:func:`polnet.tem.physics.expected_intensity`), and the ringing of
    the detector MTF around such pixels can leave slightly negative
    expected counts, which are clamped to zero before the counting
    (:func:`polnet.tem.physics.count_electrons`). Every view with a
    clipped or a clamped pixel is reported with a warning that gives
    its index in the sorted stack, its stage angle, both pixel counts
    and its minimum expected count before the clamp; one summary
    warning with the totals follows the last view. Nothing is logged
    when no pixel is affected.

    Args:
        volume (np.ndarray): ``(nx, ny, nz)`` density volume, xyz
            convention, as returned by
            :func:`polnet.utils.lio.load_mrc`. In ``physics`` mode it is
            the potential in volts, projected minus the render record's
            ice level.
        v_size (float): Isotropic voxel size in A.
        tem_params (dict): Validated ``.tem`` parameter
            dict (:func:`polnet.tem.tem_file.validate_tem_params`).
        rng (np.random.Generator): Seeded generator driving every random
            draw of this stage; the projector and the CTF draw nothing.
        work_dir (str | os.PathLike): TEM working directory; created if
            missing.
        mics_path (str | os.PathLike | None): Destination for the
            tilt-series MRC; skipped when ``None``.
        rec_path (str | os.PathLike | None): Destination for the 3-D
            reconstruction MRC; skipped when ``None``.
        device (str): Torch device for the projector.
        budget_gb (float): Memory budget of the projector, in GiB.
        physical (dict | None): The render record's ``ice_level`` and
            ``slab_thickness_A``, as
            :func:`polnet.render.tem_stage.read_physical_scalars` returns
            them. Required in ``physics`` mode; ``gaussian`` mode ignores
            the argument.

    Returns:
        TemResult: The acquisition summary, including the IMOD
        command lines of the reconstruction.

    Raises:
        ValueError: If ``NOISE_MODE`` is ``"physics"`` and ``physical``
            is ``None``; in ``physics`` mode, if a wedge or a ripple is
            asked for and the minimum of the thickness map is below 0.2
            of the slab thickness; if ``DEFOCUS_A`` or
            ``CTF_B_FACTOR_A2`` is negative (the validator checks
            neither); or if a projected view holds a ``NaN`` or an
            infinite value.
        FileNotFoundError: If ``rec_path`` is given and IMOD's ``tilt``
            is not on ``PATH``, or ``ctfphaseflip`` is not while
            ``RECON_CTF_FLIP`` is set.
        RuntimeError: If ``rec_path`` is given and one of those programs
            exits with a non-zero status.
    """
    work_dir = Path(work_dir)
    work_dir.mkdir(parents=True, exist_ok=True)

    mode = tem_params["NOISE_MODE"]
    if mode == "physics" and physical is None:
        raise ValueError("physics mode needs the render record")

    sorted_angles, acq_order = build_tilt_scheme(
        tem_params["TILT_ANGS_RG"][0],
        tem_params["TILT_ANGS_RG"][1],
        tem_params["TILT_ANGS_STEP"],
        tem_params["TILT_SCHEME"],
    )
    n_tilts = len(sorted_angles)
    specimen_angles = sorted_angles - tem_params["TILT_OFFSET_DEG"]
    jitter = tem_params["TILT_ANGLE_JITTER_DEG"]
    if jitter > 0:
        true_specimen_angles = specimen_angles + rng.normal(0, jitter, n_tilts)
    else:
        true_specimen_angles = specimen_angles

    thickness_record = None
    exposure_record = None
    if mode == "physics":
        slab_thickness_A = physical["slab_thickness_A"]
        thickness_record, tmap = _resolve_thickness_map(
            volume.shape[:2], v_size, slab_thickness_A, tem_params, rng
        )
        proj = project(
            volume - physical["ice_level"],
            true_specimen_angles,
            v_size,
            device,
            budget_gb,
        )
        stack = np.empty_like(proj)
        signal = np.empty_like(proj)
        dose_tilt = tem_params["DOSE_E_PER_A2"] / n_tilts
        logger.debug(
            "Acquiring in 'physics' mode with dose_tilt=%s e/A^2.",
            dose_tilt,
        )

        use_filter = tem_params["EXPOSURE_FILTER"] == "grant_grigorieff"
        k_nyq = 0.5 / v_size
        w_nyq = np.ones(n_tilts)
        w_30 = np.ones(n_tilts)
        i0_by_idx = np.empty(n_tilts, dtype=np.float32)
        snr_by_idx = np.empty(n_tilts)
        n_views_exceeded = 0
        total_clipped = 0
        total_clamped = 0
        # Acquisition order, not the sorted one: the accumulated dose
        # and the consumption of rng follow it. Each view is stored
        # back at its sorted index.
        for k, idx in enumerate(acq_order):
            angle = float(true_specimen_angles[idx])
            phi = tem_physics.phase_object(
                tem_params["PHASE_CONTRAST_SCALE"] * proj[idx],
                tem_params["VOLTAGE_KV"],
            )
            f = apply_ctf(
                phi,
                tilt_angle_deg=angle,
                v_size=v_size,
                defocus_A=tem_params["DEFOCUS_A"],
                voltage_kv=tem_params["VOLTAGE_KV"],
                cs_mm=tem_params["CS_MM"],
                amplitude_contrast=tem_params["AMPLITUDE_CONTRAST"],
                phase_shift_deg=tem_params["PHASE_SHIFT_DEG"],
                overlap=tem_params["CTF_STRIP_OVERLAP"],
                strip_count=tem_params["CTF_STRIP_COUNT"],
                b_factor=tem_params["CTF_B_FACTOR_A2"],
            )
            f = _apply_dose_envelope(
                f,
                v_size,
                (k + 1) * dose_tilt,
                tem_params["CONTRAST_DOSE_E_A2"],
            )
            c = tem_physics.contrast(f)
            signal[idx] = c
            thickness = (
                slab_thickness_A
                if tmap is None
                else tem_physics.resample_thickness(tmap, angle)
            )
            i0 = tem_physics.intensity0(
                angle,
                dose_tilt,
                v_size,
                thickness,
                tem_params["MEAN_FREE_PATH_NM"],
                tem_params["DQE"],
            )
            i = tem_physics.expected_intensity(i0, c)
            i_blur = tem_physics.mtf_blur(i, tem_params["MTF_SIGMA_PX"])
            image = tem_physics.count_electrons(i_blur, rng)
            # Where the linear model is exceeded: pixels clipped by
            # expected_intensity and pixels clamped by count_electrons
            # (MTF ringing around the clipped ones). Counted on
            # temporaries; no array used below is modified.
            n_clipped = int(np.count_nonzero(i0 * (1.0 + c) < 0.0))
            n_clamped = int(np.count_nonzero(i_blur < 0.0))
            if n_clipped or n_clamped:
                n_views_exceeded += 1
                total_clipped += n_clipped
                total_clamped += n_clamped
                logger.warning(
                    "View %d (tilt %+.1f deg): linear contrast below -1 "
                    "in %d px, expected count clipped at 0; %d px with a "
                    "negative expected count after the detector MTF, "
                    "clamped to 0 before counting (minimum expected "
                    "count %.3g e/px).",
                    idx,
                    sorted_angles[idx],
                    n_clipped,
                    n_clamped,
                    float(i_blur.min()),
                )
            if use_filter:
                d_a, d_b = k * dose_tilt, (k + 1) * dose_tilt
                image = tem_physics.apply_exposure_filter(
                    image,
                    tem_physics.exposure_filter(image.shape, v_size, d_a, d_b),
                )
                w_nyq[idx], w_30[idx] = tem_physics.exposure_filter_weight(
                    np.array([k_nyq, 1.0 / 30.0]), d_a, d_b
                )

            stack[idx] = image
            i0_by_idx[idx] = np.mean(i0)
            snr_by_idx[idx] = tem_physics.measured_snr(i_blur, image)
        if n_views_exceeded:
            logger.warning(
                "Linear contrast model exceeded in %d of %d views: %d px "
                "clipped at a zero expected count, %d px clamped to zero "
                "after the detector MTF. The weak-phase approximation "
                "does not hold in those pixels.",
                n_views_exceeded,
                n_tilts,
                total_clipped,
                total_clamped,
            )
        snr = float(np.mean(snr_by_idx))
        thickness_record["view_mean_count"] = [float(v) for v in i0_by_idx]
        exposure_record = {
            "key": tem_params["EXPOSURE_FILTER"],
            "weight_nyquist": [float(v) for v in w_nyq],
            "weight_30A": [float(v) for v in w_30],
        }
        signal_path = work_dir / "signal_mics.mrc"
        lio.write_mrc(signal, signal_path, v_size, no_saxes=False)
        _label(signal_path, "polnet tem: mode=physics unit=contrast signal")
    else:
        proj = project(volume, true_specimen_angles, v_size, device, budget_gb)
        stack = np.empty_like(proj)
        snr = resolve_snr(tem_params["DETECTOR_SNR"], rng)
        logger.debug("Acquiring in 'gaussian' mode with snr=%s.", snr)

        # Acquisition order, so that rng is consumed as the views
        # are acquired; each view is stored at its sorted index.
        for idx in acq_order:
            p = proj[idx] - proj[idx].mean()
            f = apply_ctf(
                p,
                tilt_angle_deg=float(true_specimen_angles[idx]),
                v_size=v_size,
                defocus_A=tem_params["DEFOCUS_A"],
                voltage_kv=tem_params["VOLTAGE_KV"],
                cs_mm=tem_params["CS_MM"],
                amplitude_contrast=tem_params["AMPLITUDE_CONTRAST"],
                phase_shift_deg=tem_params["PHASE_SHIFT_DEG"],
                overlap=tem_params["CTF_STRIP_OVERLAP"],
                strip_count=tem_params["CTF_STRIP_COUNT"],
                b_factor=tem_params["CTF_B_FACTOR_A2"],
            )
            stack[idx] = gaussian_noise(f, snr, rng)

    stack = misalign(
        stack,
        sorted_angles,
        tem_params["MALIGN_MIN"],
        tem_params["MALIGN_MAX"],
        tem_params["MALIGN_SG"],
        rng,
    )

    if mics_path is not None:
        lio.write_mrc(stack, mics_path, v_size, no_saxes=False)
        mics_unit = "counts" if mode == "physics" else "arb"
        _label(mics_path, f"polnet tem: mode={mode} unit={mics_unit}")

    commands: list[list[str]] = []
    if rec_path is not None:
        if mode == "physics":
            i0_by_idx = i0_by_idx[:, np.newaxis, np.newaxis]
            contrast_stack = (stack - i0_by_idx) / i0_by_idx
        else:
            contrast_stack = stack - stack.mean(axis=(1, 2), keepdims=True)
        options = recon.ReconOptions(
            radial=tuple(float(x) for x in tem_params["RECON_RADIAL"]),
            sirt_iters=tem_params["RECON_SIRT_ITERS"],
            ctf_flip=tem_params["RECON_CTF_FLIP"],
            ctf_flip_defocus_tol_nm=tem_params["CTF_FLIP_DEFOCUS_TOL_NM"],
            ctf_flip_interp_width_px=tem_params["CTF_FLIP_INTERP_WIDTH_PX"],
            post_filter=tem_params["RECON_POST_FILTER"],
        )
        microscope = recon.Microscope(
            defocus_A=tem_params["DEFOCUS_A"],
            voltage_kV=tem_params["VOLTAGE_KV"],
            cs_mm=tem_params["CS_MM"],
            amplitude_contrast=tem_params["AMPLITUDE_CONTRAST"],
            phase_shift_deg=tem_params["PHASE_SHIFT_DEG"],
        )
        commands = recon.reconstruct(
            contrast_stack,
            specimen_angles,
            v_size,
            volume.shape[2],
            work_dir,
            rec_path,
            options=options,
            microscope=microscope,
        )
        _label(
            rec_path,
            f"polnet tem: mode={mode} unit=contrast {options.summary()}",
        )

    return TemResult(
        snr=snr,
        noise_mode=mode,
        tilt_angles=sorted_angles.tolist(),
        specimen_angles=specimen_angles.tolist(),
        true_specimen_angles=true_specimen_angles.tolist(),
        tem_params=tem_params,
        commands=commands,
        thickness_map=thickness_record,
        exposure_filter=exposure_record,
    )
