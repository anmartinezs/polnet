"""Known keys of the configuration files, and the warning for unknown ones.

The loaders of the model files (``.pns``, ``.pms``, ``.mbs``, ``.flms``)
keep every ``key = value`` line, and the stages read the keys they know
with a default for the optional ones. A misspelled optional key is
therefore not an error: the default is used and nothing says so. The
same holds for the ``folders``, ``global`` and ``sample`` sections of
the YAML file.

This module holds the table of the keys each file takes and the two
functions that report the others, :func:`warn_unknown_model_keys` and
:func:`warn_unknown_yaml_keys`. They log one warning per file or
section and never raise: a configuration that runs keeps running. They
are called where the pipeline consumes a file
(:meth:`polnet.tomogram.SynthTomo.generate_sample` for the model files,
:mod:`polnet.cli` for the YAML file), not by the loaders, which stay
plain parsers. The model files are loaded again for every tomogram;
:func:`polnet.pipeline.gen_tomos` shares one set of reported
``(file, key)`` pairs among the tomograms of a run, so a key is
reported once per run.

Not reported, because something else already answers for them:

* the ``render`` section, whose unknown keys
  :class:`~polnet.render.RenderConfig` refuses, and the ``.tem`` file,
  whose unknown keys :func:`polnet.tem.tem_file.validate_tem_params`
  refuses;
* a top-level ``tem`` section, which :func:`polnet.pipeline.gen_tomos`
  refuses, and the ``metadata`` section, which is free;
* the keys of the 1.x schema that a factory refuses by name
  (``MMER_SVOL``, ``MMER_CENTER``, ``MB_DEN_CF_RG``, ``MB_LAYER_S_RG``
  and the actin and microtubule lists) and ``MB_Z_HEIGHT``, which is
  logged as ignored;
* an ``MB_LIPID_PACKING_*``, ``MB_LIPID_TILE*`` or ``MB_LIPID_TILING``
  key, which the lipid packing and the placement by blocks check
  themselves.

Two keys of an ``.mbs`` file are in the table and still change nothing
in a run: ``MB_OCC_RG`` and ``MB_OVER_TOL`` belong to the occupancy
loop of the generators, and the pipeline draws one membrane from each
file without it. :func:`warn_keys_without_effect` says so when a file
sets one of them to a value other than its default.

A required key that a file lacks is an error, raised where the stage
reads it; :func:`missing_key_names_file` puts the name of the file in
it.

A key added to a stage must be added to the table here;
``tests/unit/test_config_keys.py`` compares the table with the keys the
source reads.
"""

import contextlib
import dataclasses
import difflib
from collections.abc import Iterator
from pathlib import Path

from .logging_conf import _LOGGER as logger
from .render import RenderConfig
from .sample.filaments.actin.factory import _ACTIN_LEGACY_KEYS
from .sample.filaments.mt.factory import _MT_LEGACY_KEYS
from .sample.membranes.lipids import LIPID_SPHERE_TYPE
from .sample.membranes.mb_factory import _MB_LEGACY_KEYS
from .sample.membranes.packing import MBS_KEY, MBS_PARAM_KEYS
from .sample.membranes.tiled import MBS_TILING_KEYS

#: Top-level keys of the YAML file. ``tem`` is listed because
#: :func:`polnet.pipeline.gen_tomos` refuses it with its own message.
YAML_TOP_KEYS = frozenset(
    {"metadata", "folders", "global", "sample", "render", "tem"}
)

#: Keys of the YAML sections this module checks.
YAML_SECTION_KEYS = {
    "folders": frozenset({"root", "input", "output"}),
    "global": frozenset({"ntomos", "seed"}),
    "sample": frozenset(
        {
            "voi_shape",
            "voi_offset",
            "v_size",
            "membranes",
            "filaments",
            "pns",
            "pms",
        }
    ),
}

#: Keys of a ``.pns`` file.
PNS_KEYS = frozenset(
    {
        "MMER_ID",
        "MMER_ISO",
        "PMER_L",
        "PMER_L_MAX",
        "PMER_OCC",
        "PMER_OVER_TOL",
    }
)

#: Keys of a ``.pms`` file: those of a ``.pns`` and the membrane ones.
PMS_KEYS = PNS_KEYS | {
    "PMER_REVERSE_NORMALS",
    "PMER_SIDE",
    "PMER_DEPTH_A",
    "PMER_REMOVE_LIPIDS",
    "PMER_CLASH_A",
}

#: Keys of an ``.mbs`` file whatever its ``MB_TYPE``.
MBS_COMMON_KEYS = (
    frozenset(
        {
            "MB_TYPE",
            "MB_THICK_RG",
            "MB_OCC_RG",
            "MB_OVER_TOL",
            "MB_LIPID_CODE",
            "MB_LIPID_SPECIES",
            "MB_LIPID_N_CONFORMERS",
            "MB_LIPID_ENSEMBLE",
            "MB_LIPID_OFFSET_A",
            "MB_LIPID_DEPTH_A",
            "MB_LIPID_AREA_A2",
            "MB_LIPID_MESH_EDGE_A",
            "MB_LIPID_MESH_BOUND_A",
            "MB_LIPID_FIELD_BACKEND",
            MBS_KEY,
        }
    )
    | frozenset(MBS_PARAM_KEYS)
    | frozenset(MBS_TILING_KEYS)
)

#: Keys of an ``.mbs`` file that only one ``MB_TYPE`` reads.
MBS_TYPE_KEYS = {
    "sphere": frozenset(
        {"MB_MIN_RAD", "MB_MAX_RAD", "MB_CENTER_A", "MB_RADIUS_A"}
    ),
    "ellipsoid": frozenset(
        {
            "MB_MAX_ECC",
            "MB_MIN_AXIS",
            "MB_MAX_AXIS",
            "MB_CENTER_A",
            "MB_AXES_A",
            "MB_ROT_Q",
        }
    ),
    "toroid": frozenset(
        {
            "MB_MIN_RAD",
            "MB_MAX_RAD",
            "MB_CENTER_A",
            "MB_RADII_A",
            "MB_ROT_Q",
        }
    ),
    "curvatubes": frozenset(
        {
            "CT_PARAMETERIZATION",
            "CT_KAPPA_B",
            "CT_KAPPA_G",
            "CT_H0",
            "CT_A20",
            "CT_A11",
            "CT_A02",
            "CT_B10",
            "CT_B01",
            "CT_C",
            "CT_M0",
            "CT_EPS",
            "CT_DELTA_X",
            "CT_XI",
            "CT_FLOW_TYPE",
            "CT_MODE",
            "CT_OPTIM_METHOD",
            "CT_MAXEVAL",
            "CT_LR",
            "CT_SIGMA_BLUR",
            "CT_BETAS",
            "CT_EPS_ADAM",
            "CT_WEIGHT_DECAY",
            "CT_AMSGRAD",
            "CT_BFGS_MAX_ITER",
            "CT_HISTORY_SIZE",
            "CT_LINE_SEARCH_FN",
            "CT_DISPLAY_IT_NB",
            "CT_FILL_CURVE_NB",
            "CT_INFORM_EVERY",
            "CT_INIT_PROP",
            "CT_UPSCALE",
        }
    ),
}

#: Keys of an ``.mbs`` file that are read and change nothing in a run,
#: with their defaults: only the occupancy loop of a membrane generator
#: uses them, and the pipeline draws one membrane from each file.
MBS_KEYS_WITHOUT_EFFECT = {"MB_OCC_RG": (0.001, 0.003), "MB_OVER_TOL": 0.0}

#: Keys of a ``.flms`` file whatever its ``FLMS_TYPE``.
FLMS_COMMON_KEYS = frozenset({"FLMS_TYPE", "HX_PMER_OCC"})

#: Keys of a ``.flms`` file that only one ``FLMS_TYPE`` reads.
FLMS_TYPE_KEYS = {
    "actin": frozenset(
        {
            "HX_MIN_NMMER",
            "HX_MZ_LEN",
            "HX_MIN_P_LEN",
            "HX_P_LEN_SCALE",
            "HX_MAX_TRIES",
            "A_BPROP",
            "A_MAX_P_BRANCH",
            "ACT_MONOMER_CODE",
            "ACT_MMER_ISO",
            "ACT_SURF_DEC",
            "ACT_ARP_CODE",
            "ACT_ARP_MMER_ISO",
            "ACT_ARP_SURF_DEC",
            "ACT_ARP_TILT_STD_DEG",
            "ACT_PATHS_FILE",
            "ACT_TWIST_DEG",
            "ACT_OVER_TOL_INTER",
            "ACT_OVER_TOL_VOI",
        }
    ),
    "mt": frozenset(
        {
            "MT_DIMER_CODE",
            "MT_MMER_ISO",
            "MT_SURF_DEC",
            "MT_N_PF",
            "MT_N_DIMERS",
            "MT_MON_LEN",
            "MT_MON_WIDTH",
            "MT_CURL_PROB",
            "MT_CURL_FRACTION",
            "MT_CURL_KAPPA",
            "MT_CURL_RAMP_FRAC",
            "MT_BEND_PROB",
            "MT_BEND_KAPPA",
            "MT_BEND_ONSET_FRAC",
            "MT_BEND_RAMP_FRAC",
            "MT_JITTER_TRANS",
            "MT_JITTER_ROT",
            "MT_END_SPREAD",
            "MT_HOLE_RATE",
            "MT_HOLE_SIZE",
            "MT_OVER_TOL",
            "MT_MAX_TRIES",
            "MT_DECORATIONS",
            "MT_LUMEN",
        }
    ),
}

# Keys that are not read but have their own error or warning: they are
# not reported a second time here.
_PNS_OWN_MESSAGE = frozenset({"MMER_SVOL"})
_PMS_OWN_MESSAGE = frozenset({"MMER_SVOL", "MMER_CENTER", "MB_Z_HEIGHT"})
_FLMS_OWN_MESSAGE = {
    "actin": frozenset(_ACTIN_LEGACY_KEYS),
    "mt": frozenset(_MT_LEGACY_KEYS),
}


def _by_type(table: dict, type_name: object) -> frozenset:
    """Return the keys of one type, or of every type when it is unknown.

    A file whose type is missing or not a known name stops the run on
    the type itself; until then no key of any type is called unknown.
    """
    if isinstance(type_name, str) and type_name in table:
        return table[type_name]
    return frozenset().union(*table.values())


def known_model_keys(suffix: str, params: dict) -> tuple[frozenset, frozenset]:
    """Return the keys a model file may hold.

    Args:
        suffix (str): The file extension: ``.pns``, ``.pms``, ``.mbs`` or
            ``.flms``.
        params (dict): The keys and values of the file; ``MB_TYPE`` and
            ``FLMS_TYPE`` select the keys of the type (``lipid_sphere``
            counts as ``sphere``).

    Returns:
        tuple[frozenset, frozenset]: The keys a stage reads, and the keys
        that are not read but have their own error or warning.

    Raises:
        ValueError: If ``suffix`` is not one of the four extensions.
    """
    if suffix == ".pns":
        return PNS_KEYS, _PNS_OWN_MESSAGE
    if suffix == ".pms":
        return PMS_KEYS, _PMS_OWN_MESSAGE
    if suffix == ".mbs":
        mb_type = params.get("MB_TYPE")
        if mb_type == LIPID_SPHERE_TYPE:
            mb_type = "sphere"
        return (
            MBS_COMMON_KEYS | _by_type(MBS_TYPE_KEYS, mb_type),
            frozenset(_MB_LEGACY_KEYS),
        )
    if suffix == ".flms":
        flms_type = params.get("FLMS_TYPE")
        return (
            FLMS_COMMON_KEYS | _by_type(FLMS_TYPE_KEYS, flms_type),
            _by_type(_FLMS_OWN_MESSAGE, flms_type),
        )
    raise ValueError(f"not a model file extension: {suffix!r}")


def _checked_elsewhere(suffix: str, key: object) -> bool:
    """Return whether another check answers for an unknown ``.mbs`` key.

    The lipid packing refuses an unknown ``MB_LIPID_PACKING_*`` key and
    the placement by blocks an unknown ``MB_LIPID_TILE*`` or
    ``MB_LIPID_TILING`` key, each with the list of the known ones.
    """
    return (
        suffix == ".mbs"
        and isinstance(key, str)
        and (
            key.startswith(MBS_KEY + "_")
            or key.startswith("MB_LIPID_TILE")
            or key == "MB_LIPID_TILING"
        )
    )


def _with_hints(unknown: list, known: frozenset, elsewhere: dict) -> str:
    """Format unknown keys, each with the known key it may stand for.

    Args:
        unknown (list): The unknown keys.
        known (frozenset): The keys the file or section takes; the
            closest one, when it is close, is offered as the spelling.
        elsewhere (dict): Where else a key is valid, as
            :func:`_keys_found_elsewhere` gives it; used for a key with
            no close spelling.

    Returns:
        str: The keys separated by commas, e.g.
        ``sed (did you mean seed?), ntomos (a key of 'global')``.
    """
    parts = []
    for key in unknown:
        text = str(key)
        close = difflib.get_close_matches(text, sorted(known), n=1, cutoff=0.8)
        if close:
            text += f" (did you mean {close[0]}?)"
        elif key in elsewhere:
            text += f" (a key of {elsewhere[key]})"
        parts.append(text)
    return ", ".join(parts)


def _keys_found_elsewhere(table: dict, own: object, label: str) -> dict:
    """Map each key of the other entries of ``table`` to their names.

    Args:
        table (dict): Key sets by name: the YAML sections, or the
            types of an ``.mbs`` or ``.flms`` file.
        own (object): The name of the entry being checked, left out.
        label (str): Text put before the names, e.g. ``"MB_TYPE = "``.

    Returns:
        dict: For each key, the phrase that says where it is valid,
        e.g. ``"'sample' and 'render'"`` or ``"MB_TYPE = sphere"``.
    """
    names: dict = {}
    for name, keys in table.items():
        if name != own:
            for key in keys:
                names.setdefault(key, []).append(name)
    if label:
        return {k: label + " or ".join(v) for k, v in names.items()}
    return {k: " and ".join(f"'{n}'" for n in v) for k, v in names.items()}


def warn_unknown_model_keys(
    path: Path, params: dict, reported: set | None = None
) -> list[str]:
    """Warn about the keys of a model file that no stage reads.

    Args:
        path (Path): The ``.pns``, ``.pms``, ``.mbs`` or ``.flms`` file
            the keys were loaded from; its extension selects the table
            and the path is named in the warning.
        params (dict): The keys and values of the file.
        reported (set | None): The ``(str(path), key)`` pairs already
            reported, to which the pairs reported by this call are
            added: a key found there is not logged again. A run that
            loads a file once per tomogram passes the same set every
            time and so reports each key once. ``None`` reports every
            unknown key.

    Returns:
        list[str]: The unknown keys, sorted, also those reported
        earlier; empty when there are none. A file with another
        extension gives an empty list as well. Nothing is logged when
        there is no unknown key that is not in ``reported``.
    """
    suffix = Path(path).suffix
    try:
        known, own_message = known_model_keys(suffix, params)
    except ValueError:
        return []
    unknown = sorted(
        (
            key
            for key in params
            if key not in known
            and key not in own_message
            and not _checked_elsewhere(suffix, key)
        ),
        key=str,
    )
    new = unknown
    if reported is not None:
        new = [key for key in unknown if (str(path), key) not in reported]
        reported.update((str(path), key) for key in new)
    if new:
        elsewhere = {}
        if suffix == ".mbs":
            elsewhere = _keys_found_elsewhere(
                MBS_TYPE_KEYS, params.get("MB_TYPE"), "MB_TYPE = "
            )
        elif suffix == ".flms":
            elsewhere = _keys_found_elsewhere(
                FLMS_TYPE_KEYS, params.get("FLMS_TYPE"), "FLMS_TYPE = "
            )
        logger.warning(
            "%s: unknown key(s) ignored: %s. Check the spelling.",
            path,
            _with_hints(new, known, elsewhere),
        )
    return unknown


@contextlib.contextmanager
def missing_key_names_file(path: Path, params: dict) -> Iterator[None]:
    """Name the file in the error of a required key it does not hold.

    The stages index the required keys of a model file
    (``params["MMER_ISO"]``), so a file without one stops the run with
    a ``KeyError`` whose text is the bare key. Around the call that
    consumes the file, this context replaces that error by one that
    says which file lacks which key. Every other error passes as it is,
    also a ``KeyError`` about something else (a template code that is
    not registered).

    Args:
        path (Path): The ``.pns``, ``.pms``, ``.mbs`` or ``.flms`` file
            the keys were loaded from.
        params (dict): The keys and values of the file.

    Yields:
        None: Control, for the block that consumes ``params``.

    Raises:
        KeyError: With the text ``<path>: required key <KEY> is
            missing.`` when the block raises a ``KeyError`` whose
            argument is a key of this kind of file that ``params`` does
            not hold; the original error is its cause.
    """
    try:
        yield
    except KeyError as exc:
        key = exc.args[0] if len(exc.args) == 1 else None
        try:
            known, _ = known_model_keys(Path(path).suffix, params)
        except ValueError:
            known = frozenset()
        if isinstance(key, str) and key in known and key not in params:
            raise KeyError(f"{path}: required key {key} is missing.") from exc
        raise


def _is_default(value: object, default: object) -> bool:
    """Return whether a value of a file equals the default of its key.

    Numbers are compared as floats, so ``0`` equals ``0.0`` and a list
    equals the tuple of the same numbers. A value that is not a number,
    or not a sequence of them where the default is one, is not the
    default.
    """
    try:
        if isinstance(default, tuple):
            return tuple(float(item) for item in value) == default
        return float(value) == default
    except (TypeError, ValueError):
        return False


def warn_keys_without_effect(
    path: Path, params: dict, reported: set | None = None
) -> list[str]:
    """Warn about the keys of an ``.mbs`` file that change nothing in a run.

    ``MB_OCC_RG`` and ``MB_OVER_TOL`` are read into the membrane
    generator and used only by its occupancy loop, which the pipeline
    does not run: it draws one membrane from each ``.mbs`` file. A file
    that leaves them out, or sets them to their defaults as the shipped
    files do, gives no warning; one that sets another value is told
    that the value is not used.

    Args:
        path (Path): The ``.mbs`` file the keys were loaded from, named
            in the warning. A file with another extension is left alone.
        params (dict): The keys and values of the file.
        reported (set | None): The ``(str(path), key)`` pairs already
            reported, as in :func:`warn_unknown_model_keys`.

    Returns:
        list[str]: The keys set to a value other than their default, in
        the order of :data:`MBS_KEYS_WITHOUT_EFFECT`, also those
        reported earlier; empty when there are none. Nothing is logged
        when none of them is new to ``reported``.
    """
    if Path(path).suffix != ".mbs":
        return []
    changed = [
        key
        for key, default in MBS_KEYS_WITHOUT_EFFECT.items()
        if key in params and not _is_default(params[key], default)
    ]
    new = changed
    if reported is not None:
        new = [key for key in changed if (str(path), key) not in reported]
        reported.update((str(path), key) for key in new)
    if new:
        several = len(new) > 1
        logger.warning(
            "%s: %s no effect in a run: polnet draws one membrane from "
            "each .mbs file and does not use %s.",
            path,
            " and ".join(f"{key} = {params[key]}" for key in new)
            + (" have" if several else " has"),
            "these keys" if several else "this key",
        )
    return changed


def warn_unknown_yaml_keys(path: Path, config: dict) -> list[str]:
    """Warn about the keys of the YAML file that no stage reads.

    The top level and the ``folders``, ``global`` and ``sample``
    sections are checked, in every command: one warning for the top
    level and one per section. A section that is absent or is not a
    mapping is skipped.

    Args:
        path (Path): The YAML configuration file, named in the warning.
        config (dict): Its parsed contents.

    Returns:
        list[str]: The unknown keys as ``section.key`` (a top-level key
        as it is), in the order they are reported; empty when there are
        none, and then nothing is logged.
    """
    sections = dict(YAML_SECTION_KEYS)
    sections["render"] = frozenset(
        field.name for field in dataclasses.fields(RenderConfig)
    )
    reported = []

    unknown = sorted((k for k in config if k not in YAML_TOP_KEYS), key=str)
    if unknown:
        elsewhere = _keys_found_elsewhere(sections, None, "")
        logger.warning(
            "%s: unknown top-level key(s) ignored: %s. Check the spelling; "
            "the sections are folders, global, sample, render and metadata.",
            path,
            _with_hints(unknown, YAML_TOP_KEYS - {"tem"}, elsewhere),
        )
        reported += [str(key) for key in unknown]

    for section, known in YAML_SECTION_KEYS.items():
        found = config.get(section)
        if not isinstance(found, dict):
            continue
        unknown = sorted((k for k in found if k not in known), key=str)
        if not unknown:
            continue
        elsewhere = _keys_found_elsewhere(sections, section, "")
        logger.warning(
            "%s: unknown key(s) ignored in the '%s' section: %s. "
            "Check the spelling.",
            path,
            section,
            _with_hints(unknown, known, elsewhere),
        )
        reported += [f"{section}.{key}" for key in unknown]
    return reported
