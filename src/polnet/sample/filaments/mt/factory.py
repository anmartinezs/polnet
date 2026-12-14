"""Microtubule (MT) ``.flms`` builder.

Parses the ``.flms`` keys of ``FLMS_TYPE = mt``. Contains
:func:`create_mt`, which loads the shared tubulin dimer footprint named by
``MT_DIMER_CODE`` from the template registry, assembles the per-MT
:class:`MTSamplingSpec` consumed by :class:`NetMT` and parses the optional
``MT_DECORATIONS`` species list (:class:`DecorationSpec`) and the optional
``MT_LUMEN`` dict (:class:`LumenSpec`) together with their footprints. It
also has :func:`reject_legacy_mt_schema`, which refuses keys of the 1.x MT
schema.
"""

from typing import TYPE_CHECKING

from .decorations import DecorationSpec, LumenSpec
from .dimer import MTDimer
from .network import NetMT
from .sampling import (
    MTSamplingSpec,
    _as_float_range,
    _as_int_range,
)
from ..flms_gen import FlmsParamGen
from ..footprint_unit import FootprintUnit
from ..unit_spec import UnitSpec
from ...polymers import OverlapTolerance

if TYPE_CHECKING:  # annotations only
    from ....templates import Registry

_MT_LEGACY_KEYS = (
    "MT_RAD",
    "MT_NUNITS",
    "MT_ST_HAND",
    "MT_DIMER_MRC",
    "MT_PDB_TO_LOCAL",
    "HX_DEN_CF_RG",
    "MT_START",
    "MT_ST_PITCH",
)


def reject_legacy_mt_schema(params: dict) -> None:
    """Raise ``ValueError`` if keys of the 1.x MT schema are present.

    The refused keys and the keys that replace them are:

    * ``MT_NUNITS``: the number of protofilaments is ``MT_N_PF``.
    * ``MT_RAD``: the radius follows from ``MT_MON_WIDTH`` and
      ``MT_N_PF``.
    * ``MT_ST_HAND``: the supertwist handedness is derived from
      ``MT_N_PF`` (see :func:`start_for` and :func:`supertwist_for`).
    * ``MT_DIMER_MRC``: the dimer density comes from the template
      registry, selected by ``MT_DIMER_CODE``.
    * ``MT_PDB_TO_LOCAL``: an orientation fix belongs in the ``local_frame``
      of the registry. The renderer reads only that frame, so a rotation
      in the ``.flms`` file would misplace every pose without an error.
    * ``HX_DEN_CF_RG``: the sample stage builds no density volume, so the
      density correction factor has no consumer.
    * ``MT_START``: the start number is derived from ``MT_N_PF`` (3 up to
      and including 15 protofilaments, 4 above; see :func:`start_for`).
    * ``MT_ST_PITCH``: the supertwist pitch is derived from ``MT_N_PF``,
      ``MT_MON_LEN`` and ``MT_MON_WIDTH`` by the lattice-closure rule (see
      :func:`supertwist_for`).

    Args:
        params (dict): Parsed ``.flms`` configuration.

    Raises:
        ValueError: If ``params`` holds any of the keys above; the message
            lists them.
    """
    found = [k for k in _MT_LEGACY_KEYS if k in params]
    if found:
        raise ValueError(
            f"Keys of the 1.x MT schema in the .flms config: {found}. "
            "MT_NUNITS: the number of protofilaments is MT_N_PF. "
            "MT_RAD: the radius follows from MT_MON_WIDTH and "
            "MT_N_PF. MT_ST_HAND: the supertwist handedness is "
            "derived from MT_N_PF. MT_DIMER_MRC: the "
            "dimer density comes from the template registry, selected "
            "by MT_DIMER_CODE. MT_PDB_TO_LOCAL: an orientation fix "
            "belongs in the local_frame of the template registry. "
            "HX_DEN_CF_RG: the sample stage builds no density volume, "
            "so the key has no consumer. MT_START: the start number "
            "is derived from MT_N_PF (3 up to and including 15 "
            "protofilaments, 4 above). MT_ST_PITCH: the supertwist "
            "pitch is derived from MT_N_PF, MT_MON_LEN and "
            "MT_MON_WIDTH by the lattice-closure rule. Write the file "
            "with the keys MT_DIMER_CODE, MT_MMER_ISO, MT_N_PF, "
            "MT_MON_LEN, MT_MON_WIDTH, MT_N_DIMERS, ..."
        )


def load_dimer(params: dict, v_size: float, registry: "Registry") -> MTDimer:
    """Load the shared tubulin dimer footprint named by ``MT_DIMER_CODE``.

    Args:
        params (dict): Parsed ``.flms`` configuration; reads
            ``MT_DIMER_CODE``, ``MT_MMER_ISO`` and, if present,
            ``MT_SURF_DEC`` (default 0.9).
        v_size (float): Voxel size in A.
        registry (polnet.templates.Registry): Loaded template registry,
            where ``MT_DIMER_CODE`` is looked up.

    Returns:
        MTDimer: The reference dimer that the lattice is built from.

    Raises:
        KeyError: If ``MT_DIMER_CODE`` or ``MT_MMER_ISO`` is missing from
            ``params``.
    """
    from ....templates import cache as template_cache

    code = params["MT_DIMER_CODE"]
    footprint = template_cache.footprint(registry, code, v_size)
    return MTDimer(
        tomo=footprint,
        v_size=v_size,
        mmer_iso=params["MT_MMER_ISO"],
        surf_dec=params.get("MT_SURF_DEC", 0.9),
    )


def _mt_end_spread(params: dict) -> tuple[int, int]:
    """Parse ``MT_END_SPREAD`` (default ``(0, 4)``), with ``lo >= 0``."""
    rng = _as_int_range(params.get("MT_END_SPREAD", (0, 4)), "MT_END_SPREAD")
    if rng[0] < 0:
        raise ValueError("MT_END_SPREAD range must satisfy 0 <= lo <= hi.")
    return rng


def _mt_hole_rate(params: dict) -> float:
    """Parse ``MT_HOLE_RATE`` (default 1.0 per micron), at least 0."""
    rate = float(params.get("MT_HOLE_RATE", 1.0))
    if rate < 0.0:
        raise ValueError("MT_HOLE_RATE must be >= 0.")
    return rate


def _mt_hole_size(params: dict) -> tuple[tuple[int, int], tuple[int, int]]:
    """Parse ``MT_HOLE_SIZE`` (default ``((1, 2), (1, 3))``).

    The value is a pair of ranges ``(n_pf_range, n_dimer_range)``, each
    with ``lo >= 1``: a hole is at least one protofilament by one dimer.
    """
    raw = params.get("MT_HOLE_SIZE", ((1, 2), (1, 3)))
    if len(raw) != 2:
        raise ValueError(
            "MT_HOLE_SIZE must be a pair (n_pf_range, n_dimer_range)."
        )
    n_pf_range = _as_int_range(raw[0], "MT_HOLE_SIZE n_pf_range")
    n_dimer_range = _as_int_range(raw[1], "MT_HOLE_SIZE n_dimer_range")
    if n_pf_range[0] < 1:
        raise ValueError("MT_HOLE_SIZE n_pf_range must satisfy 1 <= lo <= hi.")
    if n_dimer_range[0] < 1:
        raise ValueError(
            "MT_HOLE_SIZE n_dimer_range must satisfy 1 <= lo <= hi."
        )
    return (n_pf_range, n_dimer_range)


_MT_DECORATION_KEYS = (
    "code",
    "site",
    "prob",
    "coverage",
    "run",
    "gradient_A",
)


def _mt_decorations(params: dict) -> list[DecorationSpec]:
    """Parse ``MT_DECORATIONS`` into a list of :class:`DecorationSpec`.

    An absent or empty ``MT_DECORATIONS`` means no decoration species and
    gives an empty list.

    Args:
        params (dict): Parsed ``.flms`` configuration; reads
            ``MT_DECORATIONS``, a sequence of per-species dicts with the
            keys ``code``, ``site``, ``prob``, ``coverage`` and ``run``,
            and optionally ``gradient_A``.

    Returns:
        list[DecorationSpec]: One spec per entry, in ``.flms`` order,
        which is the order of the draws and of the units.

    Raises:
        ValueError: If an entry has a key outside ``_MT_DECORATION_KEYS``
            (named in the message), if ``coverage`` or ``run`` is outside
            its bounds, or if :class:`DecorationSpec` rejects ``site``,
            ``gradient_A`` or another value.
        KeyError: If an entry lacks ``code``, ``site``, ``prob``,
            ``coverage`` or ``run``.
    """
    raw = params.get("MT_DECORATIONS")
    if not raw:
        return []
    specs = []
    for entry in raw:
        unknown = [k for k in entry if k not in _MT_DECORATION_KEYS]
        if unknown:
            raise ValueError(
                f"Unknown key(s) in MT_DECORATIONS entry: {unknown}."
            )
        kwargs = dict(
            code=entry["code"],
            site=entry["site"],
            prob=float(entry["prob"]),
            coverage=_as_float_range(
                entry["coverage"],
                "MT_DECORATIONS coverage",
                lo_bound=0.0,
                hi_bound=1.0,
            ),
            run=_as_float_range(
                entry["run"], "MT_DECORATIONS run", lo_bound=1.0
            ),
        )
        # Absent or None means uniform (the default of DecorationSpec,
        # inf); a finite value is passed on for DecorationSpec to check.
        gradient_A = entry.get("gradient_A")
        if gradient_A is not None:
            kwargs["gradient_A"] = float(gradient_A)
        specs.append(DecorationSpec(**kwargs))
    return specs


_MT_LUMEN_KEYS = ("codes", "prob", "density", "min_gap_A")


def _mt_lumen(params: dict) -> LumenSpec | None:
    """Parse ``MT_LUMEN`` into a :class:`LumenSpec`, or ``None``.

    Args:
        params (dict): Parsed ``.flms`` configuration; reads ``MT_LUMEN``,
            a dict with the keys ``codes``, ``prob``, ``density`` and
            ``min_gap_A``.

    Returns:
        LumenSpec | None: The parsed spec, or ``None`` when ``MT_LUMEN``
        is absent or empty.

    Raises:
        ValueError: If the dict has a key outside ``_MT_LUMEN_KEYS``
            (named in the message), if ``density`` is outside its bounds,
            or if :class:`LumenSpec` rejects ``codes``, ``prob`` or
            ``min_gap_A``.
        KeyError: If the dict lacks ``codes``, ``prob``, ``density`` or
            ``min_gap_A``.
    """
    raw = params.get("MT_LUMEN")
    if not raw:
        return None
    unknown = [k for k in raw if k not in _MT_LUMEN_KEYS]
    if unknown:
        raise ValueError(f"Unknown key(s) in MT_LUMEN: {unknown}.")
    return LumenSpec(
        codes=tuple(str(c) for c in raw["codes"]),
        prob=float(raw["prob"]),
        density=_as_float_range(
            raw["density"], "MT_LUMEN density", lo_bound=0.0
        ),
        min_gap_A=float(raw["min_gap_A"]),
    )


def load_decoration_unit(
    code: str, params: dict, v_size: float, registry: "Registry"
) -> FootprintUnit:
    """Load the footprint of one decoration or lumen species.

    Args:
        code (str): Registry code of the unit, whose footprint is given
            in the frame of the dimer.
        params (dict): Parsed ``.flms`` configuration; reads
            ``MT_MMER_ISO`` and, if present, ``MT_SURF_DEC`` (default
            0.9), the keys that the dimer uses.
        v_size (float): Voxel size in A.
        registry (polnet.templates.Registry): Loaded template registry,
            where ``code`` is looked up.

    Returns:
        FootprintUnit: The unit. Its surface is in the dimer frame, so
        posing it with the quaternion and centre of a site (the pose of
        the host dimer) puts it at its place on the microtubule.

    Raises:
        KeyError: If ``MT_MMER_ISO`` is missing from ``params``.
    """
    from ....templates import cache as template_cache

    footprint = template_cache.footprint(registry, code, v_size)
    return FootprintUnit(
        tomo=footprint,
        v_size=v_size,
        mmer_iso=params["MT_MMER_ISO"],
        surf_dec=params.get("MT_SURF_DEC", 0.9),
    )


def create_mt(
    params: dict, v_size: float, occ: float, registry: "Registry"
) -> tuple[list[UnitSpec], FlmsParamGen, type[NetMT], dict]:
    """Build the units and the network arguments of an MT ``.flms`` entry.

    Args:
        params (dict): Parsed ``.flms`` configuration. ``MT_DIMER_CODE``,
            ``MT_MMER_ISO``, ``MT_N_PF``, ``MT_N_DIMERS``, ``MT_MON_LEN``
            and ``MT_MON_WIDTH`` are required; the other ``MT_*`` keys
            (curl, bend, jitter, end spread, holes, tolerance, tries,
            decorations, lumen) are optional and have defaults.
        v_size (float): Voxel size in A.
        occ (float): Target occupancy in percent.
        registry (polnet.templates.Registry): Loaded template registry.

    Returns:
        tuple: ``(units, param_gen, net_class, net_kwargs)`` where

        * ``units`` -- ``list[UnitSpec]``, indexed by monomer ID: the
          dimer (role ``"filament"``) first, then the decoration species
          in configuration order, then the lumen species.
        * ``param_gen`` -- a :class:`FlmsParamGen`.
        * ``net_class`` -- :class:`NetMT`.
        * ``net_kwargs`` -- keyword arguments for ``NetMT`` besides the
          VOI and the voxel size. ``decorations`` and ``lumen`` are
          present only if configured.

    Raises:
        KeyError: If a required key is missing from ``params``.
        ValueError: If a value is out of range or malformed, as raised
            while parsing the ranges, the end spread, the holes, the
            decorations and the lumen.
    """
    dimer = load_dimer(params, v_size, registry)

    sampling_spec = MTSamplingSpec(
        n_pf=_as_int_range(params["MT_N_PF"], "MT_N_PF"),
        n_dimers=_as_int_range(params["MT_N_DIMERS"], "MT_N_DIMERS"),
        mon_len=float(params["MT_MON_LEN"]),
        mon_width=float(params["MT_MON_WIDTH"]),
        curl_prob=float(params.get("MT_CURL_PROB", 0.0)),
        curl_fraction=_as_float_range(
            params.get("MT_CURL_FRACTION", 0.0),
            "MT_CURL_FRACTION",
            lo_bound=0.0,
            hi_bound=1.0,
        ),
        curl_kappa=_as_float_range(
            params.get("MT_CURL_KAPPA", 0.0),
            "MT_CURL_KAPPA",
            lo_bound=0.0,
        ),
        curl_ramp_frac=_as_float_range(
            params.get("MT_CURL_RAMP_FRAC", 0.5),
            "MT_CURL_RAMP_FRAC",
            lo_bound=0.0,
            hi_bound=1.0,
        ),
        bend_prob=float(params.get("MT_BEND_PROB", 0.0)),
        bend_kappa=_as_float_range(
            params.get("MT_BEND_KAPPA", 0.0),
            "MT_BEND_KAPPA",
            lo_bound=0.0,
        ),
        bend_onset_frac=_as_float_range(
            params.get("MT_BEND_ONSET_FRAC", 0.0),
            "MT_BEND_ONSET_FRAC",
            lo_bound=0.0,
            hi_bound=1.0,
        ),
        bend_ramp_frac=_as_float_range(
            params.get("MT_BEND_RAMP_FRAC", 1.0),
            "MT_BEND_RAMP_FRAC",
            lo_bound=0.0,
            hi_bound=1.0,
        ),
        jitter_trans=_as_float_range(
            params.get("MT_JITTER_TRANS", (0.5, 2.0)),
            "MT_JITTER_TRANS",
            lo_bound=0.0,
        ),
        jitter_rot=_as_float_range(
            params.get("MT_JITTER_ROT", (0.5, 2.0)),
            "MT_JITTER_ROT",
            lo_bound=0.0,
        ),
        end_spread=_mt_end_spread(params),
        hole_rate=_mt_hole_rate(params),
        hole_size=_mt_hole_size(params),
    )

    decoration_specs = _mt_decorations(params)
    lumen_spec = _mt_lumen(params)

    net_kwargs = dict(
        dimer=dimer,
        sampling_spec=sampling_spec,
        occ=occ,
        over_tolerance=OverlapTolerance.uniform(
            float(params.get("MT_OVER_TOL", 0.0))
        ),
        max_tries=int(params.get("MT_MAX_TRIES", 200)),
    )
    # The unit list is indexed by mmer_id: 0 is the dimer, then any
    # MT_DECORATIONS species in config order, then the lumen species.
    units = [UnitSpec(dimer, params["MT_DIMER_CODE"], "filament")]
    if decoration_specs:
        decoration_units = [
            load_decoration_unit(spec.code, params, v_size, registry)
            for spec in decoration_specs
        ]
        # Only set when there is at least one species, so an undecorated
        # configuration passes no ``decorations`` argument.
        net_kwargs["decorations"] = list(
            zip(decoration_specs, decoration_units)
        )
        units += [
            UnitSpec(unit, spec.code, "decoration")
            for spec, unit in zip(decoration_specs, decoration_units)
        ]
    if lumen_spec is not None:
        lumen_units = [
            load_decoration_unit(code, params, v_size, registry)
            for code in lumen_spec.codes
        ]
        # Only set when a lumen is configured.
        net_kwargs["lumen"] = (lumen_spec, lumen_units)
        units += [
            UnitSpec(unit, code, "lumen")
            for code, unit in zip(lumen_spec.codes, lumen_units)
        ]
    return units, FlmsParamGen(), NetMT, net_kwargs
