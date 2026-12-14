"""Actin ``.flms`` builder.

Parses the ``.flms`` config keys for ``FLMS_TYPE = actin``: rejects
the keys of the 1.x actin schema
(:func:`reject_legacy_actin_schema`), loads the PDB-derived
:class:`ActinSubunit` footprint from the template registry via
``ACT_MONOMER_CODE`` and the :class:`Arp23Unit` branch-junction
footprint via ``ACT_ARP_CODE``, loads imported filament paths
(:func:`load_actin_paths`), derives the helix period and the
intra-filament overlap floor via :mod:`.rules`, and assembles the
:class:`NetHelixFiberB` constructor kwargs (:func:`create_actin`).
"""

import logging
from pathlib import Path
from typing import TYPE_CHECKING, Any

import vtk
from vtk.util.numpy_support import vtk_to_numpy

from . import rules
from .arp23 import Arp23Unit
from .network import NetHelixFiberB
from .params import HxParamGenBranched
from .subunit import ActinSubunit
from ..unit_spec import UnitSpec
from ...polymers import OverlapTolerance

if TYPE_CHECKING:  # annotations only
    import os

    import numpy as np

    from ....templates.registry import Registry

logger = logging.getLogger(__name__)

_ACTIN_LEGACY_KEYS = (
    "HX_MMER_RAD",
    "HX_PMER_L",
    "ACT_DIMER_MRC",
    "ACT_BR_ANGLE",
    "ACT_BR_OFFSET",
    "ACT_MONOMER_MRC",
    "ACT_ARP_MRC",
    "ACT_PDB_TO_LOCAL",
    "HX_DEN_CF_RG",
    "HX_HP_LEN",
    "HX_OVER_TOL",
    "ACT_LINK_LEN",
    "HX_MZ_LEN_F",
    "ACT_BR_ANGLE_STD",
)


def reject_legacy_actin_schema(params: dict) -> None:
    """Raise ``ValueError`` if keys of the 1.x actin schema are present.

    The keys below have no meaning in the actin schema. A config that
    carries one is refused instead of being ignored silently. The
    refused keys and what replaces them are:

    - ``HX_MMER_RAD``, ``HX_PMER_L``: the two-sphere fiber unit and
      its link length. The repeat unit is a PDB-derived subunit
      density (:class:`ActinSubunit`, ``ACT_MONOMER_CODE``).
    - ``ACT_DIMER_MRC``: a dimer map, which tiles at half the rise of
      the single-subunit unit. The unit is ``ACT_MONOMER_CODE``.
    - ``ACT_BR_ANGLE``, ``ACT_BR_OFFSET``: the branch angle and the
      seed offset. Both come from the 7TPT fit
      (``BRANCH_ANGLE_DEG`` and ``DAUGHTER_SEED`` in
      ``arp23/geom.py``) and are not configurable: they are
      constrained by the rest of the fitted junction geometry, so a
      key could not tell a deliberate override from a stray copy.
    - ``ACT_MONOMER_MRC``, ``ACT_ARP_MRC``: MRC files. Both densities
      come from the template registry through ``ACT_MONOMER_CODE``
      and ``ACT_ARP_CODE``.
    - ``ACT_PDB_TO_LOCAL``: a rotation of the template. An
      orientation fix belongs in the registry's ``local_frame``, the
      only frame the renderer reads.
    - ``HX_DEN_CF_RG``: a density correction factor. The sample stage
      builds no density volume, so the key has no consumer.
    - ``HX_HP_LEN``: the axial period, which is derived from
      ``ACT_TWIST_DEG`` as ``H = 360 Delta z / (twist mod 360)``.
    - ``HX_OVER_TOL``: one overlap tolerance for all tests. The
      intra-filament fraction is derived from the template
      (:func:`.rules.intra_overlap_floor`), and the other two are
      ``ACT_OVER_TOL_INTER`` and ``ACT_OVER_TOL_VOI``.
    - ``ACT_LINK_LEN``, ``HX_MZ_LEN_F``: the curve-time step and the
      z elevation factor of a deterministic helix. The
      worm-like-chain step is the axial rise, ``HX_MZ_LEN``, and a
      random tangent walk has no elevation factor.
    - ``ACT_BR_ANGLE_STD``: the standard deviation of the Arp2/3
      tilt, in degrees, is ``ACT_ARP_TILT_STD_DEG``.

    Args:
        params (dict): Parsed ``.flms`` config dict.

    Raises:
        ValueError: If ``params`` contains any of the keys above; the
            message lists them.
    """
    found = [k for k in _ACTIN_LEGACY_KEYS if k in params]
    if found:
        raise ValueError(
            f"Keys of the 1.x actin schema in the .flms config: {found}. "
            "HX_MMER_RAD and HX_PMER_L: the repeat unit is one "
            "subunit density from the template registry, selected by "
            "ACT_MONOMER_CODE (with ACT_MMER_ISO and ACT_SURF_DEC). "
            "ACT_DIMER_MRC: a dimer map tiles at half the rise of the "
            "single-subunit unit; the unit is ACT_MONOMER_CODE. "
            "ACT_MONOMER_MRC and ACT_ARP_MRC: both densities come "
            "from the template registry, selected by ACT_MONOMER_CODE "
            "and ACT_ARP_CODE. ACT_BR_ANGLE and ACT_BR_OFFSET: the "
            "branch angle and the seed offset are fitted from PDB "
            "7TPT (arp23/geom.py) and are not configurable. "
            "ACT_PDB_TO_LOCAL: an orientation fix belongs in the "
            "local_frame of the template registry. HX_DEN_CF_RG: the "
            "sample stage builds no density volume, so the key has no "
            "consumer. HX_HP_LEN: the axial period is derived from "
            "ACT_TWIST_DEG (H = 360 Delta z / (twist mod 360)). "
            "HX_OVER_TOL: the intra-filament overlap fraction is "
            "derived from the template, and the other two are "
            "ACT_OVER_TOL_INTER and ACT_OVER_TOL_VOI. ACT_LINK_LEN: "
            "the worm-like-chain contour step is the axial rise, "
            "HX_MZ_LEN. HX_MZ_LEN_F: a random tangent walk has no z "
            "elevation factor. ACT_BR_ANGLE_STD: the standard "
            "deviation of the Arp2/3 tilt, in degrees, is "
            "ACT_ARP_TILT_STD_DEG. Write the file with the keys "
            "ACT_MONOMER_CODE, ACT_MMER_ISO, ACT_TWIST_DEG, HX_MZ_LEN, "
            "ACT_ARP_CODE, ACT_ARP_TILT_STD_DEG, ..."
        )


def load_actin_subunit(
    params: dict, v_size: float, registry: "Registry"
) -> ActinSubunit:
    """Load the actin subunit footprint from ``ACT_MONOMER_CODE``.

    Args:
        params (dict): Parsed ``.flms`` config dict (reads
            ``ACT_MONOMER_CODE`` / ``ACT_MMER_ISO`` /
            ``ACT_SURF_DEC``).
        v_size (float): Voxel size in A.
        registry (polnet.templates.Registry): Loaded template
            registry; ``ACT_MONOMER_CODE`` is looked up in it.

    Returns:
        ActinSubunit: The subunit unit built from the footprint.

    Raises:
        KeyError: If ``ACT_MONOMER_CODE`` or ``ACT_MMER_ISO`` is
            missing from ``params``, or the code is not in the
            registry.
        FileNotFoundError: If the registry entry's source file is
            missing.
        ValueError: If the footprint cannot give a surface, as
            :class:`~polnet.sample.filaments.footprint_unit.FootprintUnit`
            raises it.
    """
    from ....templates import cache as template_cache

    code = params["ACT_MONOMER_CODE"]
    footprint = template_cache.footprint(registry, code, v_size)
    return ActinSubunit(
        tomo=footprint,
        v_size=v_size,
        mmer_iso=params["ACT_MMER_ISO"],
        surf_dec=params.get("ACT_SURF_DEC", 0.9),
    )


def load_arp23_unit(
    params: dict, v_size: float, registry: "Registry"
) -> Arp23Unit:
    """Load the Arp2/3 complex footprint from ``ACT_ARP_CODE``.

    Args:
        params (dict): Parsed ``.flms`` config dict (reads
            ``ACT_ARP_CODE`` / ``ACT_ARP_MMER_ISO`` /
            ``ACT_ARP_SURF_DEC``).
        v_size (float): Voxel size in A.
        registry (polnet.templates.Registry): Loaded template
            registry; ``ACT_ARP_CODE`` is looked up in it.

    Returns:
        Arp23Unit: The Arp2/3 unit built from the footprint.

    Raises:
        KeyError: If ``ACT_ARP_CODE`` or ``ACT_ARP_MMER_ISO`` is
            missing from ``params``, or the code is not in the
            registry.
        FileNotFoundError: If the registry entry's source file is
            missing.
        ValueError: If the footprint cannot give a surface, as
            :class:`~polnet.sample.filaments.footprint_unit.FootprintUnit`
            raises it.
    """
    from ....templates import cache as template_cache

    code = params["ACT_ARP_CODE"]
    footprint = template_cache.footprint(registry, code, v_size)
    return Arp23Unit(
        tomo=footprint,
        v_size=v_size,
        mmer_iso=params["ACT_ARP_MMER_ISO"],
        surf_dec=params.get("ACT_ARP_SURF_DEC", 0.9),
    )


def load_actin_paths(
    path: "str | os.PathLike",
) -> "tuple[list[np.ndarray], list[int] | None]":
    """Load imported filament paths from a VTK polydata file.

    One line cell per filament; points in A in the sample
    box frame (no flip, scale or offset is applied). Lines with
    fewer than two points are ignored. If the file carries a
    point-data array ``trace_id``, its value at each line's first
    point is returned as that filament's trace id.

    Args:
        path (str | os.PathLike): The ``.vtp`` file.

    Returns:
        tuple[list[np.ndarray], list[int] | None]: ``(paths, trace_ids)``: a
        list of ``(n, 3)`` float arrays, and a parallel list of ints, which is
        None if the file has no ``trace_id`` array.

    Raises:
        ValueError: If the file does not exist, cannot be read as
            VTK XML polydata, or has no line with two points.
    """
    path = Path(path)
    if not path.is_file():
        raise ValueError(f"ACT_PATHS_FILE {str(path)!r} does not exist.")
    reader = vtk.vtkXMLPolyDataReader()
    reader.SetFileName(str(path))
    reader.Update()
    poly = reader.GetOutput()
    if poly.GetNumberOfPoints() == 0:
        raise ValueError(
            f"ACT_PATHS_FILE {str(path)!r} is empty or not a .vtp "
            "polydata file."
        )
    points = vtk_to_numpy(poly.GetPoints().GetData()).astype(float)
    arr = poly.GetPointData().GetArray("trace_id")
    ids_all = None if arr is None else vtk_to_numpy(arr).reshape(-1)
    paths, trace_ids = [], []
    lines = poly.GetLines()
    lines.InitTraversal()
    id_list = vtk.vtkIdList()
    while lines.GetNextCell(id_list):
        if id_list.GetNumberOfIds() < 2:
            continue
        idx = [id_list.GetId(k) for k in range(id_list.GetNumberOfIds())]
        paths.append(points[idx].copy())
        if ids_all is not None:
            trace_ids.append(int(ids_all[idx[0]]))
    if not paths:
        raise ValueError(
            f"ACT_PATHS_FILE {str(path)!r} has no line with at least "
            "two points."
        )
    return paths, (trace_ids if ids_all is not None else None)


def _resolve_paths_file(
    name: str, data_path: "str | os.PathLike | None"
) -> Path:
    """Resolve ``ACT_PATHS_FILE`` against the input folder.

    Args:
        name (str): Value of the key.
        data_path (str | os.PathLike | None): The config's ``input`` folder; an
            absolute ``name`` ignores it, and None leaves a relative
            ``name`` relative to the working directory.

    Returns:
        Path: The file path.
    """
    p = Path(str(name))
    if not p.is_absolute() and data_path is not None:
        p = Path(data_path) / p
    return p


def create_actin(
    params: dict,
    v_size: float,
    occ: float,
    registry: "Registry",
    data_path: "str | os.PathLike | None" = None,
) -> tuple[
    list[UnitSpec], HxParamGenBranched, type[NetHelixFiberB], dict[str, Any]
]:
    """Build the actin network components from a ``.flms`` dict.

    Args:
        params (dict): Parsed ``.flms`` config dict.
        v_size (float): Voxel size in A.
        occ (float): Target occupancy in percent; ignored for an
            imported-path build (``ACT_PATHS_FILE``).
        registry (polnet.templates.Registry): Loaded template
            registry.
        data_path (str | os.PathLike | None): The config's ``input`` folder,
            against which ``ACT_PATHS_FILE`` is resolved.

    Returns:
        tuple[list[UnitSpec], HxParamGenBranched, type[NetHelixFiberB],
        dict[str, Any]]: ``(units, param_gen, NetHelixFiberB, net_kwargs)``:
        the list of :class:`UnitSpec` indexed by ``mmer_id`` (actin subunit,
        then Arp2/3 complex), the :class:`HxParamGenBranched` instance, the
        network class, and the dict of its constructor keyword arguments.

    Raises:
        ValueError: If ``ACT_PATHS_FILE`` is combined with a branching
            key (``A_BPROP`` or ``A_MAX_P_BRANCH`` above 0), the file
            is missing or holds no line with two points, or
            ``ACT_TWIST_DEG`` is 0 modulo 360.
        KeyError: If a required key is missing, such as
            ``ACT_MONOMER_CODE``, ``ACT_ARP_CODE``, ``HX_MZ_LEN``,
            ``ACT_TWIST_DEG`` or ``HX_MIN_P_LEN``, or the code of a
            unit is not in the registry.
        FileNotFoundError: If the source file of a registry entry is
            missing.
    """
    paths_name = params.get("ACT_PATHS_FILE")
    paths = trace_ids = None
    if paths_name is not None:
        for key in ("A_BPROP", "A_MAX_P_BRANCH"):
            if float(params.get(key, 0)) > 0:
                raise ValueError(
                    f"ACT_PATHS_FILE is set, so {key} must be 0 or "
                    "absent: imported paths carry no branch markers."
                )
        if "HX_PMER_OCC" in params:
            logger.warning(
                "ACT_PATHS_FILE is set: HX_PMER_OCC is ignored, every "
                "path is placed."
            )
        paths, trace_ids = load_actin_paths(
            _resolve_paths_file(paths_name, data_path)
        )
    subunit = load_actin_subunit(params, v_size, registry)
    arp_unit = load_arp23_unit(params, v_size, registry)
    param_gen = HxParamGenBranched()

    mz_len = float(params["HX_MZ_LEN"])
    hp_len = rules.period_from_twist(mz_len, float(params["ACT_TWIST_DEG"]))
    # Consecutive subunits interdigitate, so a one-subunit tile needs
    # a nonzero intra-filament overlap tolerance: at 0 only one unit
    # per filament is accepted.
    floor = rules.intra_overlap_floor(subunit.vtp, mz_len, hp_len)

    net_kwargs = {
        "m_surf": subunit.vtp,
        "arp_surf": arp_unit.vtp,
        "gen_hfib_params": param_gen,
        "occ": occ,
        "min_p_len": params["HX_MIN_P_LEN"],
        "hp_len": hp_len,
        "mz_len": mz_len,
        "over_tolerance": OverlapTolerance(
            intra=floor,
            inter=float(params.get("ACT_OVER_TOL_INTER", 0.0)),
            boundary=float(params.get("ACT_OVER_TOL_VOI", 0.0)),
        ),
        "b_prop": params["A_BPROP"] if paths is None else 0,
        "max_p_branch": int(params["A_MAX_P_BRANCH"]) if paths is None else 0,
        "arp_tilt_std_deg": float(params.get("ACT_ARP_TILT_STD_DEG", 7.0)),
        "p_len_scale": float(params.get("HX_P_LEN_SCALE", 0.0)),
        "max_tries": int(params.get("HX_MAX_TRIES", 1000)),
    }
    if paths is not None:
        net_kwargs.update(
            paths=paths, paths_file=str(paths_name), trace_ids=trace_ids
        )
    # The unit list is indexed by mmer_id: 0 is the actin subunit,
    # 1 is the Arp2/3 complex.
    units = [
        UnitSpec(subunit, params["ACT_MONOMER_CODE"], "filament"),
        UnitSpec(arp_unit, params["ACT_ARP_CODE"], "arp23"),
    ]
    return units, param_gen, NetHelixFiberB, net_kwargs
