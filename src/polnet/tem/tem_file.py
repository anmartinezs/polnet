"""``.tem`` configuration file loader and validator.

:class:`TEMFile` parses a ``.tem`` key-value file into a dict, and
:func:`validate_tem_params` checks that dict against the schema and
returns a copy with the optional defaults filled in. The schema is
the module's tables: ``REQUIRED_ALWAYS``, ``REQUIRED_PHYSICS`` and
``REQUIRED_GAUSSIAN`` (the keys each ``NOISE_MODE`` needs),
``OPTIONAL_DEFAULTS`` (the optional keys, their defaults and what
each one does), ``TILT_SCHEMES`` and ``EXPOSURE_FILTERS`` (accepted values).
"""

import ast
from pathlib import Path

#: Values of ``EXPOSURE_FILTER``.
EXPOSURE_FILTERS = ("none", "grant_grigorieff")

#: Keys required regardless of ``NOISE_MODE``.
REQUIRED_ALWAYS = (
    "TILT_ANGS_RG",
    "TILT_ANGS_STEP",
    "NOISE_MODE",
    "VOLTAGE_KV",
    "CS_MM",
    "DEFOCUS_A",
    "AMPLITUDE_CONTRAST",
    "MALIGN_MIN",
    "MALIGN_MAX",
    "MALIGN_SG",
)

#: Keys required only when ``NOISE_MODE == "physics"``.
REQUIRED_PHYSICS = (
    "DOSE_E_PER_A2",
    "MEAN_FREE_PATH_NM",
    "DQE",
    "MTF_SIGMA_PX",
    "CONTRAST_DOSE_E_A2",
    "CTF_B_FACTOR_A2",
)

#: Keys required only when ``NOISE_MODE == "gaussian"``.
REQUIRED_GAUSSIAN = (
    "DETECTOR_SNR",
    "CTF_B_FACTOR_A2",
)

#: Accepted ``TILT_SCHEME`` values, after lower-casing and hyphen
#: normalisation.
TILT_SCHEMES = ("dose_symmetric", "unidirectional", "bidirectional")

#: Optional keys and the default value used when a ``.tem`` file
#: omits them.
OPTIONAL_DEFAULTS = {
    "TILT_SCHEME": "dose_symmetric",
    "PHASE_SHIFT_DEG": 0,
    # Physics mode: positive factor that multiplies the projected
    # excess potential.
    "PHASE_CONTRAST_SCALE": 1.0,
    # Specimen angle = stage angle - this offset, degrees (absolute
    # value below 90). The projection, the CTF tilt, the thickness
    # term and the reconstruction's tilt file use the specimen angle;
    # the scheme, the dose and the misalignment use the stage angle.
    "TILT_OFFSET_DEG": 0,
    # Standard deviation of a per-view normal error of the specimen
    # angle, degrees (at least 0, below 10). The projection, the CTF
    # tilt and the thickness term use the jittered angle; the
    # reconstruction uses the nominal specimen angle.
    "TILT_ANGLE_JITTER_DEG": 0,
    # Physics mode: "grant_grigorieff" applies to each counted view
    # the dose-averaged exposure filter of frame alignment, over the
    # view's dose interval in acquisition order (signal and noise are
    # filtered alike); "none" applies no filter. Gaussian mode
    # ignores the key.
    "EXPOSURE_FILTER": "none",
    # Thickness map of the clean-ice count, physics mode: wedge
    # (at least 0), wedge direction (any number, reduced modulo 360),
    # ripple sd (at least 0) and ripple length (above 0). Each is a
    # scalar or a [lo, hi] list drawn uniformly once per tomogram, as
    # DETECTOR_SNR is. With the defaults the scalar slab thickness is
    # used as is. Gaussian mode ignores the keys.
    "THICKNESS_WEDGE_NM_PER_UM": 0,
    "THICKNESS_WEDGE_DIR_DEG": 0,
    "THICKNESS_RIPPLE_SD_NM": 0,
    "THICKNESS_RIPPLE_LENGTH_NM": 300,
    "CTF_STRIP_COUNT": 6,
    "CTF_STRIP_OVERLAP": 3,
    # tilt -RADIAL cutoff falloff, cycles per pixel (IMOD tilt.com).
    "RECON_RADIAL": (0.35, 0.035),
    # tilt -FakeSIRTiterations N, only when N > 0.
    "RECON_SIRT_ITERS": 0,
    # Run ctfphaseflip on the contrast stack before tilt.
    "RECON_CTF_FLIP": False,
    # ctfphaseflip has no built-in defaults; these two are the values
    # of IMOD's shipped com/ctfcorrection.com template.
    "CTF_FLIP_DEFOCUS_TOL_NM": 50,
    "CTF_FLIP_INTERP_WIDTH_PX": 15,
    # RECON_POST_FILTER must be None (post-filters are not
    # implemented). BIN_FACTOR must be an int >= 1; it is validated
    # and no other module reads it.
    "RECON_POST_FILTER": None,
    "BIN_FACTOR": 1,
}


class TEMFile:
    """Parser for ``.tem`` TEM simulation configuration files.

    Starts empty. :meth:`load` reads the key-value pairs of a text file
    and keeps them in the object, so a second :meth:`load` adds its keys
    to those already read and overrides the ones they share.
    """

    def __init__(self) -> None:
        self.__params: dict = {}

    def load(self, in_file: Path) -> dict:
        """Load TEM simulation parameters from a ``.tem`` file.

        A line is ``KEY = value``, split at its first ``=``. Blank lines,
        lines that start with ``#`` and lines without ``=`` are skipped,
        and whatever follows a ``#`` is dropped, inside a quoted string
        too. A value is read with ``ast.literal_eval`` and kept as the
        stripped text when that fails (an unquoted word, an empty value).

        Args:
            in_file (Path): Path to the ``.tem`` configuration file.

        Returns:
            dict: Shallow copy of the parameters this object has parsed
            so far.

        Raises:
            ValueError: If ``in_file`` does not have a ``.tem`` extension.
            FileNotFoundError: If ``in_file`` does not exist.
        """
        if not in_file.suffix == ".tem":
            raise ValueError("Input file must have a .tem extension.")
        if not in_file.exists():
            raise FileNotFoundError(f"TEM file {in_file} does not exist.")
        with open(in_file, "r", encoding="utf-8") as f:
            for line in f:
                line = line.strip()
                if not line or line.startswith("#"):
                    continue
                if "#" in line:
                    line = line.split("#")[0].strip()
                if "=" in line:
                    key, value = [part.strip() for part in line.split("=", 1)]
                    try:
                        self.__params[key] = ast.literal_eval(value)
                    except (ValueError, SyntaxError):
                        self.__params[key] = value
        return self.__params.copy()


def validate_tem_params(params: dict) -> dict:
    """Validate a parsed ``.tem`` parameter dict against the schema.

    The keys of ``REQUIRED_ALWAYS`` and of the mode selected by
    ``NOISE_MODE`` (``REQUIRED_PHYSICS`` or ``REQUIRED_GAUSSIAN``; the
    physics set when the mode is missing or invalid) must be present,
    and no key outside the schema. The keys of the other mode may be
    present and are then checked too, so a ``.tem`` file may carry both
    sets. A key that is present must be:

    * above 0: ``TILT_ANGS_STEP``, ``VOLTAGE_KV``, ``CS_MM``,
      ``DOSE_E_PER_A2``, ``MEAN_FREE_PATH_NM``, ``DQE`` (also at most 1),
      ``MTF_SIGMA_PX``, ``CONTRAST_DOSE_E_A2``, ``PHASE_CONTRAST_SCALE``;
    * at least 1: ``CTF_STRIP_COUNT``; at least 0: ``CTF_STRIP_OVERLAP``,
      ``MALIGN_MIN`` and ``MALIGN_MAX``, the latter also not below
      ``MALIGN_MIN`` unless it is 0 (misalignment off);
    * ``AMPLITUDE_CONTRAST`` in ``[0, 1)``, ``TILT_OFFSET_DEG`` below 90
      in absolute value, ``TILT_ANGLE_JITTER_DEG`` in ``[0, 10)``;
    * ``TILT_ANGS_RG`` ordered, equal bounds meaning a single view;
      ``TILT_SCHEME`` one of ``TILT_SCHEMES`` once lower-cased and with
      ``-`` read as ``_``; ``EXPOSURE_FILTER`` one of the
      ``EXPOSURE_FILTERS`` values;
    * the ``THICKNESS_*`` keys: a number or a two-element ``[lo, hi]``
      with ``lo <= hi``, wedge and ripple sd at least 0, ripple length
      above 0, the direction any number;
    * ``RECON_RADIAL`` a pair of numbers with ``0 < cutoff <= 0.5`` and
      ``falloff >= 0``; ``RECON_SIRT_ITERS`` an int ``>= 0``;
      ``RECON_CTF_FLIP`` a bool; ``CTF_FLIP_DEFOCUS_TOL_NM`` and
      ``CTF_FLIP_INTERP_WIDTH_PX`` ints ``> 0``; ``RECON_POST_FILTER``
      ``None`` (post-filters are not implemented); ``BIN_FACTOR`` an int
      ``>= 1``.

    ``DEFOCUS_A``, ``CTF_B_FACTOR_A2``, ``DETECTOR_SNR``,
    ``PHASE_SHIFT_DEG`` and ``MALIGN_SG`` are not checked.

    Args:
        params (dict): Parameter dict as returned by
            :meth:`TEMFile.load`; it is not mutated.

    Returns:
        dict: A new dict with ``NOISE_MODE`` lower-cased, ``TILT_SCHEME``
        normalised and every missing optional key set to its
        ``OPTIONAL_DEFAULTS`` value.

    Raises:
        KeyError: If a required key is missing. The message names every
            missing key.
        ValueError: If the unsupported ``DAMAGE_CTE_A2`` key is present
            (checked first; the dose-envelope key is
            ``CONTRAST_DOSE_E_A2``), if ``NOISE_MODE``, lower-cased, is
            not ``"physics"`` or ``"gaussian"``, if a key outside the
            schema is present (the message names it), if
            ``RECON_POST_FILTER`` is not ``None`` (the reconstruction has
            no post-filter), or if a value fails one of the checks above.
        TypeError: If a value that is compared without a type test does
            not support the comparison, such as a string in
            ``VOLTAGE_KV`` or a scalar in ``TILT_ANGS_RG``.
    """
    missing = [key for key in REQUIRED_ALWAYS if key not in params]

    raw_mode = params.get("NOISE_MODE")
    mode = raw_mode.lower() if isinstance(raw_mode, str) else raw_mode
    # NOISE_MODE decides which extra keys are required, but it may
    # itself be missing or malformed; fall back to the physics key
    # set so the KeyError below still names every missing key in one
    # pass.
    mode_for_missing = mode if mode in ("physics", "gaussian") else "physics"
    required_mode = (
        REQUIRED_PHYSICS
        if mode_for_missing == "physics"
        else REQUIRED_GAUSSIAN
    )
    missing += [key for key in required_mode if key not in params]

    if "DAMAGE_CTE_A2" in params:
        raise ValueError(
            "DAMAGE_CTE_A2 is not a .tem key; the dose envelope is "
            "set by CONTRAST_DOSE_E_A2"
        )

    if missing:
        raise KeyError("Missing required .tem key(s): " + ", ".join(missing))

    if mode not in ("physics", "gaussian"):
        raise ValueError(
            "NOISE_MODE must be 'physics' or 'gaussian', got " f"{raw_mode!r}"
        )

    known_keys = (
        set(REQUIRED_ALWAYS)
        | set(REQUIRED_PHYSICS)
        | set(REQUIRED_GAUSSIAN)
        | set(OPTIONAL_DEFAULTS)
    )
    unknown = sorted(set(params) - known_keys)
    if unknown:
        raise ValueError("Unknown .tem key(s): " + ", ".join(unknown))

    for key in (
        "TILT_ANGS_STEP",
        "VOLTAGE_KV",
        "CS_MM",
        "DOSE_E_PER_A2",
        "MEAN_FREE_PATH_NM",
        "DQE",
        "MTF_SIGMA_PX",
        "CONTRAST_DOSE_E_A2",
    ):
        value = params.get(key)
        if value is not None and value <= 0:
            raise ValueError(f"{key} must be positive, got {value!r}")

    scale = params.get("PHASE_CONTRAST_SCALE")
    if scale is not None and scale <= 0:
        raise ValueError(
            f"PHASE_CONTRAST_SCALE must be positive, got {scale!r}"
        )

    offset = params.get("TILT_OFFSET_DEG")
    if offset is not None and abs(offset) >= 90:
        raise ValueError(
            f"TILT_OFFSET_DEG must be below 90 in absolute value, got "
            f"{offset!r}"
        )

    jitter = params.get("TILT_ANGLE_JITTER_DEG")
    if jitter is not None and not 0 <= jitter < 10:
        raise ValueError(
            f"TILT_ANGLE_JITTER_DEG must be at least 0 and below 10, got "
            f"{jitter!r}"
        )

    exposure = params.get("EXPOSURE_FILTER")
    if exposure is not None and exposure not in EXPOSURE_FILTERS:
        raise ValueError(
            f"EXPOSURE_FILTER must be one of {EXPOSURE_FILTERS}, got "
            f"{exposure!r}"
        )

    _validate_thickness_keys(params)

    dqe = params.get("DQE")
    if dqe is not None and dqe > 1:
        raise ValueError(f"DQE must be at most 1, got {dqe!r}")

    amplitude_contrast = params.get("AMPLITUDE_CONTRAST")
    if amplitude_contrast is not None and not 0 <= amplitude_contrast < 1:
        raise ValueError(
            "AMPLITUDE_CONTRAST must be in [0, 1), got "
            f"{amplitude_contrast!r}"
        )

    strip_count = params.get("CTF_STRIP_COUNT")
    if strip_count is not None and strip_count < 1:
        raise ValueError(
            f"CTF_STRIP_COUNT must be at least 1, got {strip_count!r}"
        )

    strip_overlap = params.get("CTF_STRIP_OVERLAP")
    if strip_overlap is not None and strip_overlap < 0:
        raise ValueError(
            f"CTF_STRIP_OVERLAP must be at least 0, got " f"{strip_overlap!r}"
        )

    malign_min = params.get("MALIGN_MIN")
    malign_max = params.get("MALIGN_MAX")
    if malign_min is not None and malign_min < 0:
        raise ValueError(f"MALIGN_MIN must be at least 0, got {malign_min!r}")
    if malign_max is not None and malign_max < 0:
        raise ValueError(f"MALIGN_MAX must be at least 0, got {malign_max!r}")
    # MALIGN_MAX = 0 disables misalignment and MALIGN_MIN is then
    # ignored, so the relation is checked only when it is enabled.
    if (
        malign_min is not None
        and malign_max is not None
        and malign_max != 0
        and malign_max < malign_min
    ):
        raise ValueError(
            "MALIGN_MAX must be at least MALIGN_MIN, got "
            f"MALIGN_MIN={malign_min!r}, MALIGN_MAX={malign_max!r}"
        )

    tilt_range = params.get("TILT_ANGS_RG")
    if tilt_range is not None and tilt_range[0] > tilt_range[1]:
        raise ValueError(
            "TILT_ANGS_RG must have its lower bound not above its upper "
            "bound (equal bounds mean a single view), got "
            f"{tilt_range!r}"
        )

    scheme = params.get("TILT_SCHEME")
    if scheme is not None:
        scheme = str(scheme).lower().replace("-", "_")
        if scheme not in TILT_SCHEMES:
            raise ValueError(
                "TILT_SCHEME must be one of 'dose_symmetric', "
                f"'unidirectional' or 'bidirectional', got "
                f"{params['TILT_SCHEME']!r}"
            )

    _validate_recon_keys(params)

    result = dict(params)
    result["NOISE_MODE"] = mode
    for key, default in OPTIONAL_DEFAULTS.items():
        result.setdefault(key, default)
    if scheme is not None:
        result["TILT_SCHEME"] = scheme
    return result


def _is_int(value: object) -> bool:
    """Whether ``value`` is an int that is not a bool."""
    return isinstance(value, int) and not isinstance(value, bool)


#: Thickness-map keys, each with its check ``(is_valid, requirement)``.
_THICKNESS_RULES = {
    "THICKNESS_WEDGE_NM_PER_UM": (lambda v: v >= 0, "at least 0"),
    "THICKNESS_WEDGE_DIR_DEG": (lambda v: True, "a number"),
    "THICKNESS_RIPPLE_SD_NM": (lambda v: v >= 0, "at least 0"),
    "THICKNESS_RIPPLE_LENGTH_NM": (lambda v: v > 0, "above 0"),
}


def _validate_thickness_keys(params: dict) -> None:
    """Check the optional thickness-map keys that are present.

    Each key is a number or a two-element ``[lo, hi]`` list with
    ``lo <= hi``; every value must satisfy the key's range.

    Args:
        params (dict): Parameter dict being validated.

    Raises:
        ValueError: If a thickness key fails its check.
    """
    for key, (is_valid, requirement) in _THICKNESS_RULES.items():
        if key not in params:
            continue
        value = params[key]
        if isinstance(value, (list, tuple)):
            values = list(value)
            if len(values) != 2:
                raise ValueError(
                    f"{key} must be a number or a [lo, hi] pair, got "
                    f"{value!r}"
                )
        else:
            values = [value]
        if not all(
            isinstance(v, (int, float)) and not isinstance(v, bool)
            for v in values
        ):
            raise ValueError(
                f"{key} must be a number or a [lo, hi] pair of numbers, "
                f"got {value!r}"
            )
        if len(values) == 2 and values[0] > values[1]:
            raise ValueError(f"{key} must have lo not above hi, got {value!r}")
        if not all(is_valid(v) for v in values):
            raise ValueError(f"{key} must be {requirement}, got {value!r}")


def _validate_recon_keys(params: dict) -> None:
    """Range-check the optional reconstruction keys that are present.

    Args:
        params (dict): Parameter dict being validated.

    Raises:
        ValueError: If a reconstruction key fails its check.
    """
    if "RECON_RADIAL" in params:
        radial = params["RECON_RADIAL"]
        if (
            not isinstance(radial, (tuple, list))
            or len(radial) != 2
            or not all(
                isinstance(v, (int, float)) and not isinstance(v, bool)
                for v in radial
            )
        ):
            raise ValueError(
                "RECON_RADIAL must be a (cutoff, falloff) pair of "
                f"numbers, got {radial!r}"
            )
        cutoff, falloff = radial
        if not 0 < cutoff <= 0.5:
            raise ValueError(
                f"RECON_RADIAL cutoff must be in (0, 0.5], got {cutoff!r}"
            )
        if falloff < 0:
            raise ValueError(
                f"RECON_RADIAL falloff must be at least 0, got {falloff!r}"
            )

    if "RECON_SIRT_ITERS" in params:
        iters = params["RECON_SIRT_ITERS"]
        if not _is_int(iters) or iters < 0:
            raise ValueError(
                "RECON_SIRT_ITERS must be an int at least 0, got " f"{iters!r}"
            )

    if "RECON_CTF_FLIP" in params:
        flip = params["RECON_CTF_FLIP"]
        if not isinstance(flip, bool):
            raise ValueError(f"RECON_CTF_FLIP must be a bool, got {flip!r}")

    for key in ("CTF_FLIP_DEFOCUS_TOL_NM", "CTF_FLIP_INTERP_WIDTH_PX"):
        if key in params:
            value = params[key]
            if not _is_int(value) or value <= 0:
                raise ValueError(
                    f"{key} must be a positive int, got {value!r}"
                )

    if params.get("RECON_POST_FILTER") is not None:
        raise ValueError(
            "RECON_POST_FILTER is not supported: the reconstruction has "
            "no post-filter; it must be None, got "
            f"{params['RECON_POST_FILTER']!r}"
        )

    if "BIN_FACTOR" in params:
        binf = params["BIN_FACTOR"]
        if not _is_int(binf) or binf < 1:
            raise ValueError(
                f"BIN_FACTOR must be an int at least 1, got {binf!r}"
            )
