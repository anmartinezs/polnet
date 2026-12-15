"""IMOD reconstruction of a contrast tilt series.

:func:`reconstruct` writes the stack and its ``.tlt`` file, runs
IMOD's ``tilt`` (weighted back-projection, optionally with fake-SIRT
iterations) and writes the reconstruction in PolNet's axis order;
with ``ReconOptions.ctf_flip`` it first runs IMOD's ``ctfphaseflip``
(:func:`phase_flip`). :class:`ReconOptions` and :class:`Microscope`
carry the options and the microscope values;
:func:`write_tilt_file` and :func:`write_defocus_file` write the
IMOD input files. ``IMOD_CMD_TILT`` and ``IMOD_CMD_CTFPHASEFLIP``
are the executable names, looked up on ``PATH``; they are needed
only for the ``rec`` output.
"""

import dataclasses
from collections.abc import Iterable
import shutil
import subprocess
from pathlib import Path
from typing import TYPE_CHECKING

import numpy as np

from ..utils import lio

if TYPE_CHECKING:  # annotations only
    import os

IMOD_CMD_TILT = "tilt"
IMOD_CMD_CTFPHASEFLIP = "ctfphaseflip"


@dataclasses.dataclass(frozen=True)
class ReconOptions:
    """Reconstruction options for :func:`reconstruct`.

    Attributes:
        radial (tuple[float, float]): ``tilt -RADIAL`` cutoff and
            falloff, cycles/pixel (the unit ``tilt`` assumes when
            ``cutoff <= 1``). The default is that of IMOD's shipped
            ``com/tilt.com`` (``RADIAL .35 .035``).
            ``-FalloffIsTrueSigma`` is not passed, so ``tilt`` takes the
            Gaussian sigma as ``0.707 * falloff``.
        sirt_iters (int): ``tilt -FakeSIRTiterations``; 0 means plain WBP.
        ctf_flip (bool): Runs ``ctfphaseflip`` on the stack before ``tilt``.
        ctf_flip_defocus_tol_nm (int): ``ctfphaseflip -DefocusTol`` in nm.
        ctf_flip_interp_width_px (int): ``ctfphaseflip``'s
            ``-InterpolationWidth`` in pixels. Its default and that of
            ``ctf_flip_defocus_tol_nm`` come from IMOD's shipped
            ``com/ctfcorrection.com`` template.
        post_filter (object): Post-filter of the reconstruction. Not
            implemented: :func:`reconstruct` takes ``None`` only.
    """

    radial: tuple[float, float] = (0.35, 0.035)
    sirt_iters: int = 0
    ctf_flip: bool = False
    ctf_flip_defocus_tol_nm: int = 50
    ctf_flip_interp_width_px: int = 15
    post_filter: object = None

    def summary(self) -> str:
        """Return the ``rec`` MRC-label fragment describing the options.

        Returns:
            str: E.g. ``recon=wbp radial=0.35,0.035 ctfflip=0`` or
            ``recon=sirt30 radial=0.35,0.035 ctfflip=1``.
        """
        recon = f"sirt{self.sirt_iters}" if self.sirt_iters > 0 else "wbp"
        cutoff, falloff = self.radial
        return (
            f"recon={recon} radial={cutoff:g},{falloff:g} "
            f"ctfflip={int(self.ctf_flip)}"
        )


@dataclasses.dataclass(frozen=True)
class Microscope:
    """Microscope values needed by the ``ctfphaseflip`` pass.

    Attributes:
        defocus_A (float): Series defocus in A, positive for underfocus.
        voltage_kV (float): Accelerating voltage in kV.
        cs_mm (float): Spherical aberration in mm.
        amplitude_contrast (float): Amplitude contrast fraction.
        phase_shift_deg (float): Phase shift in degrees.
    """

    defocus_A: float
    voltage_kV: float
    cs_mm: float
    amplitude_contrast: float
    phase_shift_deg: float = 0.0


#: What each IMOD program is needed for, as the message of a missing
#: one says it
_IMOD_NEEDED_BY = {
    IMOD_CMD_TILT: "it is required only for the 'rec' output",
    IMOD_CMD_CTFPHASEFLIP: "it is required by the 'RECON_CTF_FLIP' option",
}


def _require_program(name: str) -> None:
    """Raise ``FileNotFoundError`` if ``name`` is not on ``PATH``."""
    if shutil.which(name) is None:
        raise FileNotFoundError(
            f"IMOD '{name}' not on PATH; {_IMOD_NEEDED_BY[name]}"
        )


def require_imod(ctf_flip: bool) -> None:
    """Check that the IMOD programs of a reconstruction are on ``PATH``.

    The single lookup behind :func:`reconstruct` and the check the render
    makes before it writes any output.

    Args:
        ctf_flip (bool): Whether ``ctfphaseflip`` is needed as well
            (:attr:`ReconOptions.ctf_flip`, the ``RECON_CTF_FLIP`` key).

    Raises:
        FileNotFoundError: If ``tilt`` is not on ``PATH``, or if
            ``ctf_flip`` is set and ``ctfphaseflip`` is not.
    """
    _require_program(IMOD_CMD_TILT)
    if ctf_flip:
        _require_program(IMOD_CMD_CTFPHASEFLIP)


def write_tilt_file(
    angles_deg: Iterable[float], path: "str | os.PathLike"
) -> None:
    """Write a ``.tlt`` file, one angle per line, sorted ascending.

    Args:
        angles_deg (Iterable[float]): Tilt angles in degrees, in any
            order; they are written with two decimals.
        path (str | os.PathLike): Output path.
    """
    angles = sorted(float(a) for a in angles_deg)
    with open(path, "w", encoding="utf-8") as fh:
        for angle in angles:
            fh.write(f"{angle:.2f}\n")


def write_defocus_file(
    angles_deg: Iterable[float], defocus_A: float, path: "str | os.PathLike"
) -> None:
    """Write a one-row IMOD defocus file applying to every view.

    A row of an IMOD defocus file is
    ``start_view end_view start_angle end_angle defocus_nm``, with
    views numbered from 1 and the defocus in nanometres, underfocus
    positive. The row written is
    ``1 n_tilts angle_min angle_max defocus_nm`` with
    ``defocus_nm = defocus_A / 10``; ``defocus_A`` is positive for
    underfocus too (the convention of :mod:`polnet.tem.ctf`), so the
    sign is kept.

    Args:
        angles_deg (Iterable[float]): Tilt angles in degrees; at least
            one is needed.
        defocus_A (float): Defocus in A, positive for underfocus.
        path (str | os.PathLike): Output path.

    Raises:
        ValueError: If ``angles_deg`` is empty; no file is written then.
    """
    angles = sorted(float(a) for a in angles_deg)
    if not angles:
        raise ValueError(
            "angles_deg is empty: a defocus file needs at least one "
            "tilt angle"
        )
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(
            f"1 {len(angles)} {angles[0]:.2f} {angles[-1]:.2f} "
            f"{float(defocus_A) / 10.0:.2f}\n"
        )


def _run_logged(
    cmd: list[str], log_path: "str | os.PathLike", name: str
) -> None:
    """Run ``cmd`` logging to ``log_path``; raise on a non-zero exit."""
    with open(log_path, "w", encoding="utf-8") as log:
        result = subprocess.run(
            cmd, stdout=log, stderr=subprocess.STDOUT, check=False
        )
    if result.returncode != 0:
        with open(log_path, "r", encoding="utf-8") as log:
            tail = "".join(log.readlines()[-20:])
        raise RuntimeError(
            f"IMOD '{name}' failed with exit code {result.returncode}; "
            f"log tail:\n{tail}"
        )


def phase_flip(
    stack_path: "str | os.PathLike",
    angles_path: "str | os.PathLike",
    angles_deg: Iterable[float],
    v_size: float,
    options: ReconOptions,
    microscope: Microscope,
    work_dir: "str | os.PathLike",
) -> tuple[Path, list[str]]:
    """Run IMOD ``ctfphaseflip`` on a tilt series.

    Writes ``work_dir / "series.defocus"``, runs ``ctfphaseflip``
    into ``work_dir / "flipped_mics.mrc"`` logging to
    ``work_dir / "ctfphaseflip.log"``.

    Args:
        stack_path (str | os.PathLike): Input stack MRC.
        angles_path (str | os.PathLike): ``.tlt`` file of the stack.
        angles_deg (Iterable[float]): Tilt angles in degrees (for the
            defocus file).
        v_size (float): Pixel size in A.
        options (ReconOptions): Supplies the ``-DefocusTol`` and the
            ``-InterpolationWidth`` values.
        microscope (Microscope): Defocus, voltage (passed rounded to an
            integer kV), Cs, amplitude contrast and phase shift.
        work_dir (str | os.PathLike): Working directory (must exist).

    Returns:
        tuple[Path, list[str]]: The flipped stack path and the argv that
        was run.

    Raises:
        FileNotFoundError: If ``ctfphaseflip`` is not on ``PATH`` (it is
            needed by the ``RECON_CTF_FLIP`` option), or if ``work_dir``
            does not exist.
        ValueError: If ``angles_deg`` is empty
            (:func:`write_defocus_file`).
        RuntimeError: If ``ctfphaseflip`` exits with a non-zero
            status; the message includes the tail of its log.
    """
    _require_program(IMOD_CMD_CTFPHASEFLIP)
    work_dir = Path(work_dir)
    defocus_path = work_dir / "series.defocus"
    flipped_path = work_dir / "flipped_mics.mrc"
    log_path = work_dir / "ctfphaseflip.log"

    write_defocus_file(angles_deg, microscope.defocus_A, defocus_path)
    # ctfphaseflip has no default for -DefocusTol (nm, int) and
    # -InterpolationWidth (px, int) and exits when either is
    # missing, so both are always passed. -PixelSize is passed in
    # nanometres, -Voltage as an integer in kV,
    # -SphericalAberration in mm, -AmplitudeContrast as a fraction
    # and -PhaseShiftInDegrees in degrees. The program's strips
    # are at least 128 px wide.
    cmd = [
        IMOD_CMD_CTFPHASEFLIP,
        "-InputStack",
        str(stack_path),
        "-OutputFileName",
        str(flipped_path),
        "-AngleFile",
        str(angles_path),
        "-DefocusFile",
        str(defocus_path),
        "-PixelSize",
        str(v_size / 10.0),
        "-Voltage",
        str(int(round(microscope.voltage_kV))),
        "-SphericalAberration",
        str(microscope.cs_mm),
        "-AmplitudeContrast",
        str(microscope.amplitude_contrast),
        "-PhaseShiftInDegrees",
        str(microscope.phase_shift_deg),
        "-DefocusTol",
        str(options.ctf_flip_defocus_tol_nm),
        "-InterpolationWidth",
        str(options.ctf_flip_interp_width_px),
    ]
    _run_logged(cmd, log_path, IMOD_CMD_CTFPHASEFLIP)
    return flipped_path, cmd


def reconstruct(
    stack: np.ndarray,
    angles_deg: np.ndarray,
    v_size: float,
    thickness: int,
    work_dir: "str | os.PathLike",
    rec_path: "str | os.PathLike",
    options: ReconOptions | None = None,
    microscope: Microscope | None = None,
) -> list[list[str]]:
    """Reconstruct a contrast tilt series with IMOD ``tilt``.

    Writes ``contrast_mics.mrc`` (the stack) and ``tangs.tlt`` in
    ``work_dir``. When ``options.ctf_flip`` is set, :func:`phase_flip`
    adds ``series.defocus``, ``flipped_mics.mrc`` and
    ``ctfphaseflip.log`` there and ``tilt`` takes the flipped stack.
    ``tilt`` logs to ``tilt.log``; its output, ``rec_imod.mrc``, is
    loaded, turned back from IMOD's axis convention, written to
    ``rec_path`` and removed. The other files stay in ``work_dir``.

    Args:
        stack (np.ndarray): ``(n_tilts, ny, nx)`` contrast stack, written
            in the order given.
        angles_deg (np.ndarray): Tilt angle of each image in degrees.
            ``tangs.tlt`` lists them sorted ascending, with two decimals,
            whatever their order here: pass the views of ``stack`` in
            ascending tilt order.
        v_size (float): Isotropic voxel size in A.
        thickness (int): Reconstruction thickness along ``z`` in voxels
            (``nz`` of the source volume); passed to ``tilt``
            as ``-THICKNESS``.
        work_dir (str | os.PathLike): Working directory; created if
            missing.
        rec_path (str | os.PathLike): Output path for the
            reconstruction.
        options (ReconOptions | None): Reconstruction options; ``None``
            means ``ReconOptions()``.
        microscope (Microscope | None): Microscope values; required when
            ``options.ctf_flip`` is set.

    Returns:
        list[list[str]]: The argv lists that were run, in run order:
        ``[tilt]``, or ``[ctfphaseflip, tilt]`` when the flip is on.

    Raises:
        NotImplementedError: If ``options.post_filter`` is not ``None``
            (the reconstruction has no post-filter).
        ValueError: If ``options.ctf_flip`` is set without ``microscope``.
        FileNotFoundError: If IMOD's ``tilt`` is not on ``PATH``, or if
            ``options.ctf_flip`` is set and ``ctfphaseflip`` is not
            (:func:`require_imod`); no file is written then.
        RuntimeError: If ``tilt`` or ``ctfphaseflip`` exits with a
            non-zero status; the message includes the log tail.
    """
    if options is None:
        options = ReconOptions()
    if options.post_filter is not None:
        raise NotImplementedError(
            "post_filter is not supported: the reconstruction has no "
            "post-filter; leave it as None"
        )
    if options.ctf_flip and microscope is None:
        raise ValueError("ctf_flip requires the microscope values")
    require_imod(options.ctf_flip)

    work_dir = Path(work_dir)
    work_dir.mkdir(parents=True, exist_ok=True)

    mics_path = work_dir / "contrast_mics.mrc"
    tangs_path = work_dir / "tangs.tlt"
    rec_imod_path = work_dir / "rec_imod.mrc"
    log_path = work_dir / "tilt.log"

    lio.write_mrc(stack, mics_path, v_size, no_saxes=False)
    write_tilt_file(angles_deg, tangs_path)

    commands: list[list[str]] = []
    tilt_input = mics_path
    if options.ctf_flip:
        tilt_input, flip_cmd = phase_flip(
            mics_path,
            tangs_path,
            angles_deg,
            v_size,
            options,
            microscope,
            work_dir,
        )
        commands.append(flip_cmd)

    # -RADIAL is passed as one comma-separated argv item
    # (cutoff,falloff): two separate items make tilt fail with
    # "2 values expected but only 1 values found".
    # -FakeSIRTiterations is passed only when sirt_iters > 0.
    tilt_cmd = [
        IMOD_CMD_TILT,
        "-input",
        str(tilt_input),
        "-output",
        str(rec_imod_path),
        "-TILTFILE",
        str(tangs_path),
        "-THICKNESS",
        str(thickness),
        "-RADIAL",
        f"{options.radial[0]:g},{options.radial[1]:g}",
    ]
    if options.sirt_iters > 0:
        tilt_cmd += ["-FakeSIRTiterations", str(options.sirt_iters)]
    _run_logged(tilt_cmd, log_path, IMOD_CMD_TILT)
    commands.append(tilt_cmd)

    rec = lio.load_mrc(rec_imod_path)
    # Undo IMOD's axis convention: swap axes 1 and 2, flip axis 2.
    rec = np.swapaxes(rec, 1, 2)
    rec = np.flip(rec, axis=2)
    lio.write_mrc(rec, rec_path, v_size)

    rec_imod_path.unlink()
    return commands
