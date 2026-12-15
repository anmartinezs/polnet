"""Synthetic sample representation for cryo-ET simulation.

Defines :class:`SyntheticSample`, which models the full 3-D volume
of interest (VOI) containing membranes, filaments, cytosolic
proteins, and membrane-bound proteins, together with their
ground-truth geometric annotations: the motif table (one row per
placed rigid body) and the label registry (one entry per placed
entity of the sample).
"""

from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path
import random
import time
from typing import TYPE_CHECKING

import numpy as np
import vtk

from .filaments import FlmsFactory
from .membranes import MbError, MbFactory
from .pms import PmGen
from .pns import (
    PnGen,
    PnSAWLCNet,
)
from ..logging_conf import _LOGGER as logger
from ..motifs.table import MOTIF_DTYPE
from ..utils.poly import (
    GTRUTH_VTP_LBLS,
    add_label_to_poly,
    merge_polys,
    poly_surface_area,
)
from ..utils.utils import (
    poly_forget_volume,
    poly_threshold,
)

if TYPE_CHECKING:
    import os

    from .membranes.field import ScalarField
    from .membranes.lipid import Lipid
    from .membranes.mb import Mb
    from .membranes.packing import PackingParams
    from .membranes.placement import BilayerPlacement
    from .polymers.network import Network
    from ..templates.registry import Registry


def _vtp_for_mmer_id(vtp: vtk.vtkPolyData, mmer_id: int) -> vtk.vtkPolyData:
    """Return the cells of a network's merged surface belonging to one species.

    ``Polymer.vtp`` tags the cells of every monomer's surface with its
    ``mmer_id`` under ``GTRUTH_VTP_LBLS`` and ``net.vtp`` merges every
    species of a network, so the commit of one species takes its own cells
    from it instead of the whole surface.

    Args:
        vtp (vtk.vtkPolyData): Surface with a ``GTRUTH_VTP_LBLS`` cell array.
        mmer_id (int): The ``mmer_id`` to keep.

    Returns:
        vtk.vtkPolyData: The cells of ``vtp`` tagged with ``mmer_id``.
    """
    return poly_threshold(
        vtp, GTRUTH_VTP_LBLS, mode="cells", low_th=mmer_id, hi_th=mmer_id
    )


# add_helicoidal_network's type-key lookup: the "filament" role's key
# depends on which network is being built (an MT or an actin filament),
# while every other role's key is fixed regardless of ``hx_type``.
# Two small tables plus _type_key_for, so
# a new FLMS_TYPE or a new role only ever adds one entry.
_FILAMENT_TYPE_KEYS = {"mt": "microtubule", "actin": "actin"}
_ROLE_TYPE_KEYS = {
    "arp23": "arp23",
    "decoration": "mt_decoration",
    "lumen": "mt_lumen",
}


def _type_key_for(hx_type: str, role: str) -> str:
    """Return the ``OUTPUT_LABELS`` key of a helicoidal network's unit.

    Args:
        hx_type (str): ``FLMS_TYPE`` of the network being built
            (``"mt"`` or ``"actin"``).
        role (str): The role of the unit's
            :class:`~.filaments.unit_spec.UnitSpec`, e.g. ``"filament"``.

    Returns:
        str: The ``OUTPUT_LABELS`` / ``_structure_counts`` key of the unit:
        ``_FILAMENT_TYPE_KEYS[hx_type]`` for the role ``"filament"``, whose
        key depends on the network type, otherwise ``_ROLE_TYPE_KEYS[role]``.

    Raises:
        ValueError: If ``hx_type`` (for the role ``"filament"``) or ``role``
            (otherwise) is not one of the known values.
    """
    if role == "filament":
        try:
            return _FILAMENT_TYPE_KEYS[hx_type]
        except KeyError:
            raise ValueError(f"Unknown FLMS_TYPE {hx_type!r}.") from None
    try:
        return _ROLE_TYPE_KEYS[role]
    except KeyError:
        raise ValueError(f"Unknown UnitSpec role {role!r}.") from None


# ---------------------------------------------------------------------------
# Atomistic lipid membranes: the steps of ``add_set_lipid_membranes``, one
# helper each. The lipid engine (scipy KD-tree, VTK) is imported lazily
# inside them, so the sample stage loads it only on this path.
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class _LipidMembraneSpec:
    """The parsed content of a lipid ``.mbs``, resolved with the registry."""

    mb_type: str
    species: str
    ensemble_rel: str
    ensemble_path: Path
    ensemble: "tuple[Lipid, ...]"
    templates: list[str]
    offset: float
    depth: float | None
    area: float
    edge_a: float
    bound_a: float
    field_backend: str
    d_max_apriori: float
    packing: object
    tiling: object


def _lipid_membrane_spec(
    params: dict, registry: "Registry", data_path: "str | os.PathLike"
) -> _LipidMembraneSpec:
    """Parse a lipid ``.mbs`` into a ``_LipidMembraneSpec``.

    The spec holds the knobs, the template codes, the loaded ensemble, the
    a-priori band, the packing and the tiling.

    ``packing`` is ``None`` with ``MB_LIPID_PACKING = off`` (the comparison
    mode, the blind placement); otherwise it holds the default knobs with
    the overrides of the ``.mbs``, its backend ``auto`` already resolved.
    The field's backend is the packing's unless ``MB_LIPID_FIELD_BACKEND``
    says otherwise (``lipids.field_backend``).

    Raises:
        KeyError: If ``params`` lacks ``MB_TYPE`` or ``MB_LIPID_ENSEMBLE``,
            or a template code is not registered.
        ValueError: If a registered code's ``model`` is not its conformer
            number, if the ensemble does not parse or its size is not
            ``MB_LIPID_N_CONFORMERS``, or if a backend, packing or tiling
            key is unknown or holds a value out of range.
        OSError: If the ensemble file cannot be read.
    """
    from .membranes import lipids as lp

    mb_type = lp.generator_type(params)
    prefix = str(params.get("MB_LIPID_CODE", "popc_c"))
    species = str(params.get("MB_LIPID_SPECIES", "POPC"))
    n_conformers = int(params.get("MB_LIPID_N_CONFORMERS", 200))
    ensemble_rel = str(params[lp.LIPID_ENSEMBLE_KEY])
    offset = float(params.get("MB_LIPID_OFFSET_A", lp.DEFAULT_OFFSET_A))
    depth = params.get("MB_LIPID_DEPTH_A", lp.PIVOTAL_DEPTH_A)
    depth = None if depth is None else float(depth)
    area = float(params.get("MB_LIPID_AREA_A2", lp.DEFAULT_AREA_PER_LIPID_A2))
    edge_a = float(params.get("MB_LIPID_MESH_EDGE_A", lp.DEFAULT_MESH_EDGE_A))
    bound_a = float(
        params.get("MB_LIPID_MESH_BOUND_A", lp.DEFAULT_MESH_BOUND_A)
    )

    templates = lp.template_codes(prefix, n_conformers, registry)
    ensemble_path = Path(data_path) / ensemble_rel
    ensemble = lp.load_ensemble(ensemble_path)
    if len(ensemble) != n_conformers:
        raise ValueError(
            f"{ensemble_path}: {len(ensemble)} conformers, expected "
            f"MB_LIPID_N_CONFORMERS = {n_conformers}"
        )
    d_max_apriori = lp.d_max_from_ensemble(ensemble, offset)
    return _LipidMembraneSpec(
        mb_type=mb_type,
        species=species,
        ensemble_rel=ensemble_rel,
        ensemble_path=ensemble_path,
        ensemble=ensemble,
        templates=templates,
        offset=offset,
        depth=depth,
        area=area,
        edge_a=edge_a,
        bound_a=bound_a,
        field_backend=lp.field_backend(params),
        d_max_apriori=d_max_apriori,
        packing=lp.packing_params(params),
        tiling=lp.tiling_params(params),
    )


#: Draws of one membrane that may miss the VOI before the run stops: a
#: draw misses it when its surface does not cross the VOI grid, because the
#: membrane holds the whole VOI or lies outside it. Such a draw is rejected
#: and drawn again (:func:`_draw_lipid_midsurface`). A constant of the
#: module, not a key of the ``.mbs`` file.
MAX_MISSED_DRAWS = 10

# For the error of MAX_MISSED_DRAWS, per MB_TYPE: the key that bounds the
# drawn size and the key that fixes the size.
_MB_SIZE_KEYS = {
    "sphere": ("MB_MAX_RAD", "MB_RADIUS_A"),
    "toroid": ("MB_MAX_RAD", "MB_RADII_A"),
    "ellipsoid": ("MB_MAX_AXIS", "MB_AXES_A"),
}


def _crosses_the_voi(shape_field: np.ndarray) -> bool:
    """Return whether a shape field has its zero level set on the grid.

    The field is negative inside the membrane's surface. It crosses the
    grid when one node is below zero and another is not: the test of
    the mesher (``vtkFlyingEdges3D`` cuts an edge with one end ``< 0``
    and the other ``>= 0``), so a field that passes gives a mesh. No
    random number is drawn.
    """
    return bool(np.min(shape_field) < 0.0 <= np.max(shape_field))


def _missed_draws_error(
    mb_type: str,
    params: dict,
    shape: tuple[int, int, int],
    v_size: float,
    mbs_path: "str | os.PathLike | None",
) -> ValueError:
    """Build the error of a membrane whose draws all missed the VOI.

    The message names the ``.mbs`` file (when known), the type and the
    volume, and the key to set: the one that bounds the drawn size
    (``MB_MAX_RAD``, or ``MB_MAX_AXIS`` for an ellipsoid), with half the
    shortest side of the volume as the value to stay under, or the key
    that fixes the size when the file sets it.
    """
    sides = [n * v_size for n in shape]
    text = (
        f"{'The membrane' if mbs_path is None else mbs_path}: "
        f"{MAX_MISSED_DRAWS} draws of the {mb_type} membrane "
        "(MB_TYPE) were rejected, because none crosses the volume of "
        f"{sides[0]:g} x {sides[1]:g} x {sides[2]:g} A: each one holds "
        "the whole volume or lies outside it."
    )
    max_key, fixed_key = _MB_SIZE_KEYS.get(mb_type, (None, None))
    if fixed_key is not None and params.get(fixed_key) is not None:
        text += (
            f" Check {fixed_key} and MB_CENTER_A of that file against "
            "the volume."
        )
    elif max_key is not None:
        text += (
            f" Set {max_key} in that file to at most half the shortest "
            f"side of the volume ({0.5 * min(sides):g} A here); without "
            "it the size is drawn up to about 1.7 times the longest side."
        )
    return ValueError(text)


def _draw_lipid_midsurface(
    mb_type: str,
    params: dict,
    shape: tuple[int, int, int],
    v_size: float,
    max_tries: int,
    mbs_path: "str | os.PathLike | None" = None,
) -> "Mb | None":
    """Draw one ``Mb`` with its shape field, drawing again when one fails.

    Every attempt is a fresh draw from the global RNGs the pipeline seeds
    (``random``, ``np.random`` and ``torch``, whichever the generator
    reads). The draw is asked shape-only (``full_draw=False``), as nothing
    here reads the binary mask or the VTK surface: ``curvatubes`` then
    builds neither, while ``sphere``, ``ellipsoid`` and ``toroid``, which
    have no cheaper route, build both all the same.

    Two things make a draw fail, each with its own count:

    * the generator raises ``MbError``: ``None`` (logged as a warning)
      when ``max_tries`` draws failed so;
    * the surface misses the VOI (:func:`_crosses_the_voi`), as a sphere
      drawn larger than the volume does: the draw is rejected, and the
      run stops when :data:`MAX_MISSED_DRAWS` draws were. The test reads
      the field and draws nothing, so a draw that is accepted leaves the
      random streams where it left them without the test.

    Raises:
        ValueError: If ``mb_type`` is not a registered generator or the
            generator refuses ``params`` (:meth:`MbFactory.create`), if
            :data:`MAX_MISSED_DRAWS` draws missed the VOI (the message
            names ``mbs_path`` and the key to set), or if the draw
            carries no shape field, which the four generators of the
            package always set.
    """
    mb_generator = MbFactory.create(mb_type, {**params, "MB_TYPE": mb_type})
    mb = None
    last_error = None
    failed = missed = 0
    while failed < max_tries:
        try:
            draw = mb_generator.build(shape, v_size, full_draw=False)
        except MbError as exc:
            failed += 1
            last_error = exc
            logger.debug(
                "Lipid membrane (%s): generator draw %d/%d failed: %s",
                mb_type,
                failed,
                max_tries,
                exc,
            )
            continue
        if draw.shape is None or _crosses_the_voi(draw.shape):
            mb = draw
            break
        missed += 1
        out_of_draws = missed >= MAX_MISSED_DRAWS
        logger.info(
            "Lipid membrane (%s): draw rejected (%d of at most %d), its "
            "surface does not cross the volume%s",
            mb_type,
            missed,
            MAX_MISSED_DRAWS,
            "." if out_of_draws else "; drawing again.",
        )
        if out_of_draws:
            raise _missed_draws_error(mb_type, params, shape, v_size, mbs_path)
    if mb is None:
        logger.warning(
            "Lipid membrane (%s) could not be generated: %d generator "
            "draws failed, last error: %s; skipped.",
            mb_type,
            max_tries,
            last_error,
        )
        return None
    if mb.shape is None:
        raise ValueError(
            f"membrane generator {mb_type!r} provides no shape field"
        )
    return mb


def _warn_no_area(mb_entity: int, mb_type: str, mbs_path: str | None) -> None:
    """Warn that a lipid membrane gets no membrane proteins.

    For a membrane whose mid-surface has no area in the placement domain
    (:meth:`SyntheticSample.add_set_mb_proteins`). The message names the
    membrane by its entity id and ``MB_TYPE``, and by its ``.mbs`` file
    when ``mbs_path`` is not ``None``.
    """
    logger.warning(
        "Lipid membrane %d (%s%s): its mid-surface has no area inside the "
        "placement domain (the volume without its sample.voi_offset "
        "border), so no membrane proteins were placed on it; the membrane "
        "is kept.",
        mb_entity,
        mb_type,
        "" if mbs_path is None else f", {mbs_path}",
    )


def _log_lipid_packing(
    mb_type: str,
    placement: "BilayerPlacement",
    packing: "PackingParams | None",
) -> None:
    """Log the packing and tiling records of a placed membrane.

    The packing record gives its statistics, or why it was not applied; the
    tiling record exists when the membrane was placed by blocks.

    A blind placement has no packing record and logs nothing.
    """
    record = placement.packing
    if record is None:
        return
    if record.get("applied"):
        before, after = record["before"], record["after"]
        logger.info(
            "Lipid packing (%s): %d lipids, %d iterations, %d conformer "
            "swap sweeps, %.1f s; heavy atoms within 2 A of another "
            "lipid %.2f %% -> %.2f %%, within 3 A %.1f %% -> %.1f %%; "
            "tilt mean %.1f / p95 %.1f deg (bound %.0f), P depth sd "
            "%.2f A (bound %.1f), slide median %.2f A, %d lipids "
            "changed conformer.",
            mb_type,
            record["n_lipids"],
            record["iterations"],
            record["swap_sweeps"],
            record["wall_s"],
            100.0 * before["overlap_lt_2A"],
            100.0 * after["overlap_lt_2A"],
            100.0 * before["overlap_lt_3A"],
            100.0 * after["overlap_lt_3A"],
            after["tilt_mean_deg"],
            after["tilt_p95_deg"],
            packing.tilt_max_deg,
            after["P_depth_sd_A"],
            packing.normal_freedom_a,
            after["slide_median_A"],
            record["n_conformer_changes"],
        )
    else:
        logger.warning(
            "Lipid packing (%s) not applied: %s.",
            mb_type,
            record.get("reason", "unknown reason"),
        )
    tiling = placement.tiling
    if tiling is not None:
        profile = [
            row for row in tiling.get("seam_profile", []) if row.get("n")
        ]
        logger.info(
            "Lipid placement by blocks (%s): %d slab(s) along %s, halo %.0f "
            "A, seam dither %.0f A, %s order, seam pass %d it; device memory "
            "in use at most %.1f GiB; heavy atoms within 2 A at the seams "
            "(0-10 A) %.3f %% vs the interior %.3f %%.",
            mb_type,
            tiling["n_blocks"],
            tiling["axis"],
            tiling["halo_a"],
            tiling.get("seam_dither", {}).get("width_a", 0.0),
            tiling.get("order", "sequential"),
            tiling.get("seam_pass", {}).get("iterations", 0),
            tiling.get("device_used_gib_max", 0.0),
            100.0 * profile[0]["overlap_lt_2A"] if profile else float("nan"),
            100.0 * profile[-1]["overlap_lt_2A"] if profile else float("nan"),
        )


def _lipid_band(
    field: "ScalarField",
    placement: "BilayerPlacement",
    d_max_apriori: float,
    bg_voi: np.ndarray,
) -> tuple[float, float, np.ndarray, int]:
    """Return the membrane's band ``|d| <= d_max`` inside the placement box.

    The band must cover every rendered (heavy) atom: on a curved
    mid-surface the laterally splayed head atoms reach beyond the axial
    a-priori d_max, so the measured envelope is taken when larger (rounded
    up to 0.01 A). One membrane is one entity whatever the count of band
    pieces (e.g. a periodic texture cut by the box); the count is recorded,
    not enforced.

    Returns:
        tuple[float, float, np.ndarray, int]:
        ``(d_max, envelope, band, n_components)``.
    """
    from .membranes import lipids as lp

    envelope = lp.max_abs_d(placement, field)
    d_max = max(d_max_apriori, float(np.ceil(envelope * 100.0) / 100.0))
    band = lp.band_mask(field, d_max) & bg_voi
    return d_max, envelope, band, lp.band_components(band)


def _lipid_sidecar_membrane(
    entity: int,
    d_max: float,
    n_components: int,
    geometry: dict,
    label_box: list[list[float]],
    distance_xyz: np.ndarray,
) -> dict:
    """Return the sidecar ``membranes`` entry of a lipid band.

    The render reads it for the band's label and solvent exclusion.
    """
    from .membranes import lipids as lp

    return {
        "entity": entity,
        "kind": lp.LIPID_KIND,
        "d_max_A": float(d_max),
        "n_components": int(n_components),
        "geometry": geometry,
        # The placement domain (``bg_voi``: VOI minus the
        # ``voi_offset`` border) in A, half-open
        # ``lo <= centre < hi``. Lipids are dropped outside it
        # and the collision band is clipped to it, so the render
        # clips the membrane label and the solvent override to
        # the same box (a sidecar without this key renders the
        # whole band).
        "label_box_A": label_box,
        # the field itself, (nx, ny, nz) float32; the tomogram
        # step writes it and replaces this key by the filename
        "_distance": distance_xyz,
    }


class SyntheticSample:
    """A synthetic cryo-ET sample: the VOI and what has been placed in it.

    Holds the free VOI (the box minus the ``offset`` border, out of which
    every placed component is carved), the merged surfaces, the motif table
    and the label registry. The ``add_*`` methods place the components;
    each committed entity takes the next entity id, counted from 1, and its
    surfaces carry it in their ``Entity`` array, with the ``OUTPUT_LABELS``
    value of its structure type in ``Type``.

    * :attr:`motifs`: one :data:`~polnet.motifs.table.MOTIF_DTYPE` row per
      placed rigid body, with ``label`` (the entity id, key into the label
      registry), ``polymer`` (instance within the entity), ``monomer``
      (index along the polymer), ``x``, ``y``, ``z`` (position in A, VOI
      frame) and ``q1``..``q4`` (unit quaternion ``(w, x, y, z)``, active
      rotation). The rows of a lipid membrane are its lipids
      (see :func:`~polnet.sample.membranes.lipids.to_motifs`).
    * :attr:`label_registry`: one dict ``{label, type, code, kind}`` per
      entity. A rigid entry adds ``template`` (the registry code the entity
      was stamped from) and, for a membrane protein, a ``membrane`` block.
      The entry of a lipid membrane (``kind = "lipid"``) has no
      ``template`` and adds ``templates``, ``band`` and ``lipid``.
    * :attr:`membranes`: the sidecar's ``membranes`` block, one dict
      ``{entity, kind, d_max_A, n_components, geometry, label_box_A,
      _distance}`` per lipid membrane. The tomogram step takes
      ``_distance`` out to write it and adds the filenames of the VTP and
      of the band ``.mrc``.

    Args:
        shape (tuple[int, int, int]): VOI shape in voxels,
            ``(nx, ny, nz)``.
        v_size (float): Voxel size in A.
        offset (Sequence[int]): Border width in voxels, per axis, left out of
            the VOI at both ends of that axis.
    """

    OUTPUT_LABELS = {
        "membrane": 1,
        "actin": 2,
        "microtubule": 3,
        "cprotein": 4,
        "mbprotein": 5,
        "arp23": 6,
        "mt_decoration": 7,
        "mt_lumen": 8,
    }

    def __init__(
        self,
        shape: tuple[int, int, int],
        v_size: float,
        offset: Sequence[int] = (4, 4, 4),
    ) -> None:
        self._shape = shape
        self._v_size = v_size
        self._offset = offset
        self.reset()

    def reset(self) -> None:
        """Clear the sample: the whole VOI free again and nothing placed.

        The VOI goes back to the box minus the ``offset`` border; the
        surfaces, the motif table, the label registry, the counts and the
        sidecar blocks are emptied and the entity id restarts at 1.
        """
        self._voi = np.zeros(shape=self._shape, dtype=bool)
        self._voi[
            self._offset[0] : self._shape[0] - self._offset[0],
            self._offset[1] : self._shape[1] - self._offset[1],
            self._offset[2] : self._shape[2] - self._offset[2],
        ] = True
        self._voi_voxels = self._voi.sum()
        self._bg_voi = self._voi.copy()
        self._poly_vtp = None
        self._skel_vtp = None
        self._mbs_vtp = None
        self._structure_counts: dict[str, int] = {}
        self._voxel_counts: dict[str, int] = {}
        self._entity_id_counter = 1
        self._label_registry: list[dict] = []
        self._membranes: list[dict] = []
        # entity -> distance field of each atomistic lipid membrane, for
        # the membrane proteins placed after it (add_set_mb_proteins)
        self._lipid_fields: "dict[int, ScalarField]" = {}
        # entity -> (MB_TYPE, .mbs path or None) of each lipid membrane,
        # for the messages that name it
        self._lipid_sources: dict[int, tuple[str, str | None]] = {}
        # entities of the lipid membranes whose mid-surface has no area in
        # the placement domain, once a set of membrane proteins met that
        # (_add_mb_proteins_on_field): no later set is placed on them
        self._mbs_without_area: set[int] = set()
        # mbprotein entity -> (template, PMER_REMOVE_LIPIDS, PMER_CLASH_A) of
        # the proteins placed on a lipid membrane, for
        # remove_displaced_lipids
        self._mb_protein_displacement: dict[int, tuple] = {}
        self._motifs = np.empty(0, dtype=MOTIF_DTYPE)

    @property
    def poly_vtp(self) -> vtk.vtkPolyData | None:
        """Merged polygon surface of all inserted components, or ``None``."""
        return self._poly_vtp

    @property
    def skel_vtp(self) -> vtk.vtkPolyData | None:
        """Merged skeleton polydata of all inserted components, or ``None``."""
        return self._skel_vtp

    @property
    def mbs_vtp(self) -> vtk.vtkPolyData | None:
        """Merged membrane-only polygon surface, or ``None``."""
        return self._mbs_vtp

    @property
    def v_size(self) -> float:
        """Voxel size in A."""
        return self._v_size

    @property
    def motifs(self) -> np.ndarray:
        """The motif table, one row per placed rigid body; not a copy."""
        return self._motifs

    @property
    def label_registry(self) -> list[dict]:
        """A shallow copy of the label registry, one dict per entity."""
        return self._label_registry.copy()

    @property
    def membranes(self) -> list[dict]:
        """A shallow copy of the sidecar's ``membranes`` block entries."""
        return self._membranes.copy()

    def structure_count(self, struct_type: str) -> int:
        """Return the count booked under a structure type.

        Args:
            struct_type (str): The structure type, a key of
                ``OUTPUT_LABELS`` (``"membrane"``, ``"actin"``...).

        Returns:
            int: The sum of the counts committed under ``struct_type``: one
            per lipid membrane, the monomers of a protein set, the polymers
            of a filament species. ``0``, with a warning logged, for a type
            nothing was committed under.
        """
        if struct_type not in self._structure_counts:
            logger.warning("%s structure count not found.", struct_type)
        return self._structure_counts.get(struct_type, 0)

    def _commit_component(
        self,
        type_key: str,
        model_name: str,
        count: int,
        voxels: int,
        hold_vtp: vtk.vtkPolyData,
        hold_skel_vtp: vtk.vtkPolyData | None = None,
        is_membrane: bool = False,
        template: str | None = None,
        extra: dict | None = None,
    ) -> None:
        """Book one inserted component: registry entry, counts and surfaces.

        Appends the label registry entry under the current entity id, adds
        ``count`` and ``voxels`` to the totals of ``type_key``, labels the
        surfaces in place (``Entity`` and ``Type`` arrays), merges them
        into the sample's and moves on to the next entity id.

        Args:
            type_key (str): The key for the component type (e.g. 'actin',
                'microtubule', 'membrane').
            model_name (str): The model identifier for the label registry
                (e.g. 'popc', 'mt', 'pdb_1bxn').
            count (int): The count of the component (e.g. number of
                filaments, number of membranes).
            voxels (int): VOI voxels this component carved (voxels
                before the carve minus voxels after), booked under
                type_key for the per-type occupancy in print_summary.
            hold_vtp (vtk.vtkPolyData): The polydata for the component.
            hold_skel_vtp (vtk.vtkPolyData | None): The skeletal polydata for
                the component; ``None`` reuses ``hold_vtp``.
            is_membrane (bool): Whether the component is a
                membrane: its registry ``type`` is ``"membrane"``, it gets
                no ``template`` key and its surface also goes to the
                membrane-only merge.
            template (str | None): Registry code of the rigid
                footprint this component was stamped from (e.g.
                ``MT_DIMER_CODE``, ``MMER_ID``). Stored in the label
                registry entry for rigid entities; membranes carry no
                template.
            extra (dict | None): Keys merged into the label registry
                entry after the common ones, e.g. the ``kind``,
                ``templates``, ``band`` and ``lipid`` keys of an
                atomistic lipid membrane
                (``sample/membranes/lipids.py``).
        """
        # Derived rather than threaded through every call site: only
        # membranes and the two protein kinds need a motif type other
        # than "filament" (the registry's `type` column).
        motif_type = (
            "membrane"
            if is_membrane
            else (
                type_key
                if type_key in ("cprotein", "mbprotein")
                else "filament"
            )
        )
        entry = {
            "label": self._entity_id_counter,
            "type": motif_type,
            "code": model_name,
            "kind": "rigid",
        }
        if not is_membrane:
            entry["template"] = template
        if extra:
            entry.update(extra)
        self._label_registry.append(entry)

        if type_key not in self._structure_counts:
            self._structure_counts[type_key] = 0
            self._voxel_counts[type_key] = 0
        self._structure_counts[type_key] += count
        self._voxel_counts[type_key] += voxels

        type_label = self.OUTPUT_LABELS.get(type_key, self._entity_id_counter)
        # A monomer's surface carries the volume it encloses as field
        # data (poly_decimate), and the merge of a network's monomers
        # inherits the array: it is not written.
        poly_forget_volume(hold_vtp)
        if hold_skel_vtp is not None:
            poly_forget_volume(hold_skel_vtp)
        add_label_to_poly(
            hold_vtp, self._entity_id_counter, "Entity", mode="both"
        )
        add_label_to_poly(hold_vtp, type_label, "Type", mode="both")
        if hold_skel_vtp is None:
            hold_skel_vtp = hold_vtp
        else:
            add_label_to_poly(
                hold_skel_vtp, self._entity_id_counter, "Entity", mode="both"
            )
            add_label_to_poly(hold_skel_vtp, type_label, "Type", mode="both")

        if self._poly_vtp is None:
            self._poly_vtp = hold_vtp
            self._skel_vtp = hold_skel_vtp
        else:
            self._poly_vtp = merge_polys(self._poly_vtp, hold_vtp)
            self._skel_vtp = merge_polys(self._skel_vtp, hold_skel_vtp)

        if is_membrane:
            if self._mbs_vtp is None:
                self._mbs_vtp = hold_vtp
            else:
                self._mbs_vtp = merge_polys(self._mbs_vtp, hold_vtp)

        self._entity_id_counter += 1

    def _collect_network_motifs(
        self, net: "Network", mmer_id: int | None = None
    ) -> None:
        """Append a network's monomers to the motif table, one row each.

        The rows take the entity id the next ``_commit_component`` will
        book, so this runs right before it. A network without a monomer to
        collect appends nothing.

        Args:
            net (Network): A network with ``pmers_list``.
            mmer_id (int | None): If given, only the monomers whose
                ``Polymer.get_mmer_id(m_id)`` equals it are collected (one
                species of a mixed network); ``None`` (default) collects
                every monomer.
        """
        rows = []
        label = self._entity_id_counter
        for pmer_id, pmer in enumerate(net.pmers_list):
            for m_id in range(pmer.num_monomers):
                if mmer_id is not None and pmer.get_mmer_id(m_id) != mmer_id:
                    continue
                c = pmer.get_mmer_center(m_id)
                q = pmer.get_mmer_rotation(m_id)
                rows.append(
                    (
                        label,
                        pmer_id,
                        m_id,
                        c[0],
                        c[1],
                        c[2],
                        q[0],
                        q[1],
                        q[2],
                        q[3],
                    )
                )
        if rows:
            chunk = np.array(rows, dtype=MOTIF_DTYPE)
            self._motifs = np.concatenate((self._motifs, chunk))

    def _stamp_network(self, net: "Network", mask: np.ndarray) -> None:
        """Carve a network's occupied voxels out of the VOI.

        Args:
            net (Network): A Network object with insert_density_svol().
            mask (np.ndarray): Boolean mask of the monomer subvolume
                (True = empty/background, False = occupied).
        """
        net.insert_density_svol(mask, self._voi, self._v_size, merge="min")

    def add_set_lipid_membranes(
        self,
        params: dict,
        registry: "Registry",
        *,
        data_path: "str | os.PathLike",
        tomo_index: int,
        seed: int | None = None,
        max_tries: int = 10,
        mbs_path: "str | os.PathLike | None" = None,
    ) -> None:
        """Place one atomistic lipid membrane (``kind = "lipid"``).

        One draw of the generator named by ``MB_TYPE`` (``sphere``,
        ``ellipsoid``, ``toroid``, ``curvatubes``; ``lipid_sphere`` is an
        alias of ``sphere``), asked shape-only (``full_draw=False``), gives the
        mid-surface; the generator's occupancy loop is not used. The lipids
        are placed on both leaflets of its distance field
        (:func:`~polnet.sample.membranes.lipids.place_lipids`, which says
        when the GPU backend and the placement by blocks run): with the
        packing, on by default, or blind in the comparison mode
        (``MB_LIPID_PACKING = off``). The lipids anchored in the placement
        domain (the VOI box minus its border) are the motif rows of the
        membrane's entity. The band ``|d| <= d_max`` within that domain is
        carved out of the VOI and recorded, with the distance field, in
        :attr:`membranes`. The membrane is skipped with a warning when every
        draw fails or no lipid is anchored in the domain. A draw whose
        surface does not cross the VOI (a sphere larger than the volume)
        is rejected and drawn again, :data:`MAX_MISSED_DRAWS` times at
        most.

        Args:
            params (dict): Parsed ``.mbs`` dict; see
                ``data/in_mbs/vesicle_r100.mbs`` for the keys.
                ``MB_LIPID_ENSEMBLE`` is required; ``MB_LIPID_CODE``
                (``popc_c``), ``MB_LIPID_SPECIES`` (``POPC``) and
                ``MB_LIPID_N_CONFORMERS`` (``200``) have these defaults.
            registry (polnet.templates.Registry): Loaded template registry
                holding the per-conformer entries ``<MB_LIPID_CODE>001..NNN``.
            data_path (str | os.PathLike): Input data directory, against
                which ``MB_LIPID_ENSEMBLE`` is resolved.
            tomo_index (int): Tomogram index, part of the placement seed.
            seed (int | None): ``global.seed``. The placement generator is
                ``default_rng([seed, tomo_index, entity])``, or an unseeded
                one when ``seed`` is ``None``.
            max_tries (int): Generator draws attempted, each a fresh draw
                from the global RNGs, before the membrane is skipped.
            mbs_path (str | os.PathLike | None): The ``.mbs`` file
                ``params`` was read from, named in the error of the
                rejected draws and in the warning of a membrane without
                area in the placement domain (:meth:`add_set_mb_proteins`);
                ``None`` when there is none.

        Raises:
            KeyError: If ``params`` lacks ``MB_TYPE`` or ``MB_LIPID_ENSEMBLE``,
                or a template code is not registered.
            ValueError: If a registered code's ``model`` is not its conformer
                number, if the ensemble does not parse or its size is not
                ``MB_LIPID_N_CONFORMERS``, if a backend, packing or tiling key
                is unknown or out of range, if ``MB_TYPE`` is not a registered
                generator or the generator refuses its keys, if
                :data:`MAX_MISSED_DRAWS` draws of the membrane missed the
                VOI (the message names the key to set), or as
                ``lipids.build_distance_field`` and ``lipids.place_lipids``
                raise for the field and for the placement.
            OSError: If the ensemble file cannot be read.
        """
        # Lazy import: the lipid engine (scipy KD-tree, VTK) is loaded
        # only on this path (the sample stage never needs it otherwise).
        from .membranes import lipids as lp

        spec = _lipid_membrane_spec(params, registry, data_path)
        mb_type = spec.mb_type
        entity = self._entity_id_counter

        mb = _draw_lipid_midsurface(
            mb_type, params, self._shape, self._v_size, max_tries, mbs_path
        )
        if mb is None:
            return
        # The draw's shape field becomes the signed distance of the
        # mid-surface on the VOI grid, on the backend the ``.mbs`` asks
        # for (``lipids.field_backend``).
        field, field_backend = lp.build_distance_field(
            mb.shape,
            self._v_size,
            edge_a=spec.edge_a,
            bound_a=spec.bound_a,
            backend=spec.field_backend,
        )
        geometry = lp.field_geometry(
            self._v_size,
            self._shape,
            mb.geometry,
            edge_a=spec.edge_a,
            bound_a=spec.bound_a,
            # the backend that built the field, recorded only when the
            # accelerated one was asked for (the default block is unchanged)
            backend=None if spec.field_backend == "cpu" else field_backend,
        )
        del mb

        rng = lp.lipid_rng(seed, tomo_index, entity)
        placement = lp.place_lipids(
            field,
            spec.ensemble,
            offset_a=spec.offset,
            area_per_lipid_a2=spec.area,
            sampling_depth_a=spec.depth,
            rng=rng,
            packing=spec.packing,
            tiling=spec.tiling,
        )
        _log_lipid_packing(mb_type, placement, spec.packing)
        motifs, n_dropped = lp.to_motifs(
            placement, label=entity, bg_voi=self._bg_voi, v_size=self._v_size
        )
        if len(motifs) == 0:
            logger.warning(
                "No lipids placed on the %s membrane; membrane skipped.",
                mb_type,
            )
            return

        # The band ``|d| <= d_max`` is the membrane's collision
        # footprint: carved out of the VOI here and recorded below in
        # the sidecar's ``membranes`` block with the distance field,
        # which the tomogram step writes as ``tomo_NNN_band_EEE.mrc``.
        d_max, envelope, band, n_components = _lipid_band(
            field, placement, spec.d_max_apriori, self._bg_voi
        )
        voi_before = int(self._voi.sum())
        self._voi &= ~band
        voxels = voi_before - int(self._voi.sum())

        self._motifs = np.concatenate((self._motifs, motifs))
        poly = lp.midsurface_poly(field, self._bg_voi)
        distance_xyz = np.ascontiguousarray(
            field.values.transpose(2, 1, 0), dtype=np.float32
        )
        # The membrane proteins read the field back
        # (sample/pms/pm_field.py) as a view of this very band array: no
        # copy, and the values are the placement field's, which was
        # quantised through float32 (lipids.quantise_field).
        self._lipid_fields[entity] = lp.ScalarField(
            values=distance_xyz.transpose(2, 1, 0),
            origin=np.asarray(field.origin, dtype=np.float64).copy(),
            spacing=float(field.spacing),
        )
        self._lipid_sources[entity] = (
            mb_type,
            None if mbs_path is None else str(mbs_path),
        )
        self._membranes.append(
            _lipid_sidecar_membrane(
                entity,
                d_max,
                n_components,
                geometry,
                lp.label_box_a(self._shape, self._offset, self._v_size),
                distance_xyz,
            )
        )
        entry = lp.lipid_registry_entry(
            label=entity,
            code=spec.species.lower(),
            templates=spec.templates,
            d_max_a=d_max,
            d_max_apriori_a=spec.d_max_apriori,
            envelope_a=envelope,
            n_components=n_components,
            placement=placement,
            n_rows=int(len(motifs)),
            n_dropped=n_dropped,
            geometry=geometry,
            params={
                "species": spec.species,
                "ensemble": spec.ensemble_rel,
                "offset_a": spec.offset,
                "sampling_depth_a": spec.depth,
                "area_per_lipid_a2": spec.area,
            },
            ensemble_path=spec.ensemble_path,
            v_size=self._v_size,
            seeds=lp.seed_list(seed, tomo_index, entity),
        )
        logger.info(
            "Inserted lipid membrane (%s): %d lipids "
            "(%d outer, %d inner, %d dropped at the border), band "
            "|d| <= %.2f A (a priori %.2f, envelope %.2f, %d component(s)) "
            "carved %d voxels.",
            mb_type,
            len(motifs),
            len(placement.outer),
            len(placement.inner),
            n_dropped,
            d_max,
            spec.d_max_apriori,
            envelope,
            n_components,
            voxels,
        )
        self._commit_component(
            type_key="membrane",
            model_name=spec.species.lower(),
            count=1,
            voxels=voxels,
            hold_vtp=poly,
            hold_skel_vtp=poly,
            is_membrane=True,
            extra=entry,
        )

    def add_helicoidal_network(
        self,
        params: dict,
        registry: "Registry | None" = None,
        data_path: "str | os.PathLike | None" = None,
    ) -> None:
        """Build a helicoidal filament network and add it to the sample.

        :meth:`FlmsFactory.create` gives the network class and its unit
        species for ``FLMS_TYPE``. Each species is committed as its own
        entity, in the order of the units; a decoration or lumen species
        without placed monomers is skipped.
        Nothing is added when the network generates no fibre.

        Args:
            params (dict): Parsed ``.flms`` configuration dict. Read here:
                ``FLMS_TYPE``, ``HX_PMER_OCC`` (a ``(min, max)`` list or
                tuple is one ``random.uniform`` draw) and, for a type other
                than ``mt``, ``HX_MIN_NMMER``; the factory reads
                the rest.
            registry (polnet.templates.Registry | None): Loaded template
                registry, used to resolve the
                MT dimer / actin subunit / Arp2/3 footprint codes.
                Required by every
                ``FLMS_TYPE`` (``"mt"`` and ``"actin"``).
            data_path (str | os.PathLike | None): The config's ``input``
                folder, against which an actin ``ACT_PATHS_FILE`` is resolved.
                An imported-path build writes its summary
                (``NetHelixFiberB.path_summary``) under the ``actin_paths`` key
                of the filament species' label registry entry (the motif table
                metadata).

        Raises:
            KeyError: If ``params`` lacks ``FLMS_TYPE`` or ``HX_PMER_OCC``.
            ValueError: If ``FLMS_TYPE`` is not ``mt`` or ``actin``,
                if ``registry`` is ``None``, or as :meth:`FlmsFactory.create`
                raises for the keys of the type.
        """
        hx_type = params["FLMS_TYPE"]

        occ = params["HX_PMER_OCC"]
        if isinstance(occ, (list, tuple)):
            occ = random.uniform(occ[0], occ[1])

        units, _, NetworkCls, net_kwargs = FlmsFactory.create(
            hx_type,
            params,
            self._v_size,
            occ,
            registry=registry,
            data_path=data_path,
        )
        tomos = [spec.unit.tomo for spec in units]
        masks = [t < 0.05 for t in tomos]

        net = NetworkCls(voi=self._voi, v_size=self._v_size, **net_kwargs)
        if hx_type != "mt" and params.get("HX_MIN_NMMER") is not None:
            net.set_min_nmmer(params["HX_MIN_NMMER"])
        # Filament networks carve the VOI only in insert_density_svol
        # below; voi_before is read here for uniformity with the
        # protein paths, whose networks carve during build_network().
        voi_before = self._voi.sum()
        net.build_network()

        if net.num_pmers == 0:
            logger.info(
                "No %s fibers generated "
                "(occupancy target may be unreachable).",
                hx_type,
            )
            return

        # Every species carves the VOI in one pass, as
        # _stamp_network does for a single-species network.
        net.insert_density_svol(masks, self._voi, self._v_size, merge="min")
        voxels = int(voi_before - self._voi.sum())

        if len(units) == 1:
            # Must run before _commit_component (reads
            # _entity_id_counter before it is incremented).
            self._collect_network_motifs(net)
            self._commit_component(
                type_key=_type_key_for(hx_type, units[0].role),
                model_name=hx_type,
                count=net.num_pmers,
                voxels=voxels,
                hold_vtp=net.vtp,
                hold_skel_vtp=net.get_skel(),
                template=units[0].code,
            )
            return

        # Each species' motifs must be collected immediately before
        # its own commit: _collect_network_motifs reads
        # _entity_id_counter before _commit_component increments it,
        # so collecting every species up front would give every
        # later species the first commit's entity id.
        # hold_vtp is filtered to each species' own cells
        # (_vtp_for_mmer_id): net.vtp merges every species, and
        # passing it unfiltered to more than one commit would
        # double- (or N-fold) stamp self._poly_vtp with every
        # monomer under more than one entity id.
        # Only the network's first "filament" species (index 0) keeps
        # the skeleton and the joint voxel delta booked above; every
        # other species -- "arp23", or a rigid-body
        # "decoration" / "lumen" --
        # commits with zero voxels and an empty skeleton polydata (it
        # cannot get None: _commit_component reads None as "reuse
        # hold_vtp", which would put the species' surface into the
        # skeleton).
        net_vtp = net.vtp
        path_summary = getattr(net, "path_summary", None)
        for k, spec in enumerate(units):
            if spec.role == "filament":
                self._collect_network_motifs(net, mmer_id=k)
                self._commit_component(
                    type_key=_type_key_for(hx_type, spec.role),
                    model_name=hx_type,
                    count=net.num_pmers,
                    voxels=voxels if k == 0 else 0,
                    hold_vtp=_vtp_for_mmer_id(net_vtp, k),
                    hold_skel_vtp=(
                        net.get_skel() if k == 0 else vtk.vtkPolyData()
                    ),
                    template=spec.code,
                    extra=(
                        {"actin_paths": path_summary}
                        if k == 0 and path_summary is not None
                        else None
                    ),
                )
            elif spec.role == "arp23":
                self._collect_network_motifs(net, mmer_id=k)
                # Every species carved the VOI together in the
                # single call above; the joint delta is booked under
                # the filament species, arp23 gets zero.
                self._commit_component(
                    type_key=_type_key_for(hx_type, spec.role),
                    model_name="arp23",
                    count=len(net.branch_list),
                    voxels=0,
                    hold_vtp=_vtp_for_mmer_id(net_vtp, k),
                    hold_skel_vtp=vtk.vtkPolyData(),
                    template=spec.code,
                )
            else:
                # "decoration" / "lumen": own type_key from the role
                # table, zero voxels
                # (the carve is booked under the first
                # filament species above), empty skeleton (no
                # centerline of its own). A species with no placed
                # monomers is skipped entirely: no motifs, no
                # registry entry.
                count = sum(
                    1
                    for pmer in net.pmers_list
                    for m_id in range(pmer.num_monomers)
                    if pmer.get_mmer_id(m_id) == k
                )
                if count == 0:
                    logger.info(
                        "No monomers placed for %s species %r; "
                        "skipping its commit.",
                        spec.role,
                        spec.code,
                    )
                    continue
                self._collect_network_motifs(net, mmer_id=k)
                self._commit_component(
                    type_key=_type_key_for(hx_type, spec.role),
                    model_name=spec.code,
                    count=count,
                    voxels=0,
                    hold_vtp=_vtp_for_mmer_id(net_vtp, k),
                    hold_skel_vtp=vtk.vtkPolyData(),
                    template=spec.code,
                )

    def add_set_cproteins(
        self,
        params: dict,
        registry: "Registry",
        surf_dec: float = 0.9,
        mmer_tries: int = 20,
        pmer_tries: int = 100,
    ) -> None:
        """Place one set of cytosolic proteins (one ``.pns``) in the free VOI.

        A :class:`~polnet.sample.pns.pn_network.NetSAWLC` network grows
        chains of the ``MMER_ID`` template up to one ``random.uniform`` draw
        of ``PMER_OCC``, a percentage of the volume the VOI has free when
        the set is placed. The monomers are carved out of the VOI and make
        one entity; nothing is added when no monomer is placed.

        Args:
            params (dict): Parsed ``.pns`` dict, with the keys
                :meth:`PnGen.from_params` reads (``MMER_ID``,
                ``MMER_ISO``, ``PMER_L``, ``PMER_L_MAX``, ``PMER_OCC``
                and, optionally, ``PMER_OVER_TOL``).
            registry (polnet.templates.Registry): Loaded template
                registry used to resolve the ``MMER_ID`` footprint.
            surf_dec (float): Target reduction of the decimation of the
                monomer's surface.
            mmer_tries (int): ``tries_mmer`` of the network: a failed
                monomer attempt ends its polymer once the polymer has made
                this many attempts, the seed included.
            pmer_tries (int): ``tries_pmer`` of the network: it stops
                after ``pmer_tries + 1`` consecutive seeds rejected by the
                VOI check.

        Raises:
            KeyError: If ``params`` lacks ``MMER_ID``, ``MMER_ISO``,
                ``PMER_L``, ``PMER_L_MAX`` or ``PMER_OCC``.
            ValueError: If ``params`` holds ``MMER_SVOL``, or a value the
                network refuses: an occupancy draw outside ``[0, 100]``, a
                ``PMER_OVER_TOL`` outside ``[0, 1]``, a negative
                ``PMER_L_MAX`` or a ``PMER_L`` that is not positive.
        """

        pn_generator = PnGen.from_params(
            params, registry=registry, surf_dec=surf_dec, v_size=self._v_size
        )
        pn_generator.set_scale(self._v_size)

        set_pns = PnSAWLCNet(
            voi=self._voi,
            v_size=self._v_size,
            l_length=pn_generator.pmer_l * pn_generator.surf_diam,
            m_surf=pn_generator.surf,
            max_p_length=pn_generator.pmer_l_max,
            occ=pn_generator.rnd_occ(),
            over_tolerance=pn_generator.over_tolerance,
            poly=None,
            svol=pn_generator.svol,
            tries_mmer=mmer_tries,
            tries_pmer=pmer_tries,
        )

        # build_network() carves the VOI (PnSAWLCNet), so voi_before
        # must be read before it, or the delta is silently zero.
        voi_before = self._voi.sum()
        set_pns.build_network()

        if set_pns.num_mmers == 0:
            logger.info(
                "No %s proteins generated.",
                params.get("MMER_ID", "unknown"),
            )
            return

        self._stamp_network(set_pns, pn_generator.mask)
        voxels = int(voi_before - self._voi.sum())

        # Must run before _commit_component (reads
        # _entity_id_counter before it is incremented).
        self._collect_network_motifs(set_pns)

        self._commit_component(
            type_key="cprotein",
            model_name=params["MMER_ID"],
            count=set_pns.num_mmers,
            voxels=voxels,
            hold_vtp=set_pns.vtp,
            hold_skel_vtp=set_pns.get_skel(),
            template=params["MMER_ID"],
        )

    def add_set_mb_proteins(
        self,
        params: dict,
        registry: "Registry",
        surf_dec: float = 0.9,
        mmer_tries: int = 20,
        pmer_tries: int = 100,
    ) -> None:
        """Place the membrane proteins of one ``.pms`` on the lipid membranes.

        The proteins go on every atomistic lipid membrane already in the
        sample, framed by the membrane's distance field
        (:class:`~polnet.sample.pms.pm_field.NetSAWLCPolyField`), which is
        the only placement path: without lipid membranes nothing is placed,
        with a warning. On each membrane the set has its own
        ``random.uniform`` draw of ``PMER_OCC``, a percentage of the area of
        the membrane's mid-surface mesh, and makes one entity; a membrane
        where no monomer is placed gets none.

        The mesh is clipped to the placement domain (the VOI box minus its
        border). A membrane that crosses the volume only inside the border
        keeps no triangle of it there, so the occupancy has no area to be a
        percentage of. The first set that would place a protein on such a
        membrane leaves the sample as it found it and logs one warning that
        names the membrane; that set and the later ones place nothing on
        it. The membrane itself stays, and nothing about this is written
        to the sidecar.

        Args:
            params (dict): Parsed ``.pms`` dict, with the keys
                :meth:`PmGen.from_params` reads on the field path, plus
                ``PMER_REMOVE_LIPIDS`` and ``PMER_CLASH_A``.
            registry (polnet.templates.Registry): Loaded template
                registry used to resolve the ``MMER_ID`` footprint; the
                entry must carry a ``membrane`` block.
            surf_dec (float): Target reduction of the decimation of the
                monomer's surface.
            mmer_tries (int): As in :meth:`add_set_cproteins`.
            pmer_tries (int): As in :meth:`add_set_cproteins`.

        Raises:
            KeyError: With a lipid membrane in the sample, if ``params``
                lacks a key :meth:`PmGen.from_params` requires or
                ``MMER_ID`` is not a registered code.
            ValueError: With a lipid membrane in the sample, as
                :meth:`PmGen.from_params` raises on the field path, if
                ``PMER_REMOVE_LIPIDS`` or ``PMER_CLASH_A`` is not valid
                (``displacement.displacement_params``), or for a value the
                network refuses, as in :meth:`add_set_cproteins`.
        """
        if not self._lipid_fields:
            logger.warning("No lipid membranes; skipping membrane protein.")
            return

        pm_gen = PmGen.from_params(
            params,
            registry=registry,
            surf_dec=surf_dec,
            v_size=self._v_size,
            field_path=True,
        )
        pm_gen.set_scale(self._v_size)

        for mb_entity in self._lipid_fields:
            if mb_entity in self._mbs_without_area:
                continue
            self._add_mb_proteins_on_field(
                params, registry, pm_gen, mb_entity, mmer_tries, pmer_tries
            )

    def _add_mb_proteins_on_field(
        self,
        params: dict,
        registry: "Registry",
        pm_gen: PmGen,
        mb_entity: int,
        mmer_tries: int,
        pmer_tries: int,
    ) -> None:
        """Place one ``.pms`` on one atomistic lipid membrane.

        The candidate points are the membrane's mid-surface mesh; each
        monomer is anchored on the level set ``d = s * PMER_DEPTH_A`` of the
        membrane's distance field with its transmembrane axis (template
        ``+z``) along ``s * grad d``, and its membrane domain is the band
        ``|d| <= d_max`` (``sample/pms/pm_field.py``). One entity per
        membrane, whose registry entry carries a ``membrane`` block:
        ``entity`` (the lipid membrane), ``side``, ``depth_A``, ``d_max_A``
        (its band), ``remove_lipids``, ``clash_A`` and, from the template
        registry, ``half_thickness_A``, ``frame_source`` and
        ``needs_review`` (a flag).

        The occupancy is a percentage of the area of that mesh, which is
        clipped to the placement domain. With no area there, registering
        the first polymer divides by zero
        (:meth:`~polnet.sample.polymers.network.Network.add_polymer`).
        That case alone is handled here: the VOI is put back as it was
        before the network, nothing is committed, the membrane joins
        ``_mbs_without_area`` and one warning names it. A network on such
        a mesh that registers no polymer (every seed rejected, or an
        occupancy of 0) ends as on any other membrane.

        Args:
            params (dict): Parsed ``.pms`` dict.
            registry (polnet.templates.Registry): Loaded template registry.
            pm_gen (PmGen): The ``.pms`` generator, scaled to the VOI.
            mb_entity (int): Entity id of the lipid membrane.
            mmer_tries (int): As in :meth:`add_set_mb_proteins`.
            pmer_tries (int): As in :meth:`add_set_mb_proteins`.
        """
        # Lazy imports, like the lipid adapter's: only this path loads them.
        from .membranes import lipids as lp
        from .pms.pm_field import NetSAWLCPolyField

        from .membranes.displacement import displacement_params

        code = params["MMER_ID"]
        remove_lipids, clash = displacement_params(params)
        field = self._lipid_fields[mb_entity]
        d_max = next(
            float(m["d_max_A"])
            for m in self._membranes
            if m["entity"] == mb_entity
        )
        # the membrane's own mid-surface, as committed (the merged
        # _mbs_vtp may hold other membranes)
        poly = lp.midsurface_poly(field, self._bg_voi)
        net = NetSAWLCPolyField(
            voi=self._voi,
            v_size=self._v_size,
            l_length=pm_gen.pmer_l * pm_gen.surf_diam,
            m_surf=pm_gen.surf,
            max_p_length=pm_gen.pmer_l_max,
            occ=pm_gen.rnd_occ(),
            poly=poly,
            field=field,
            d_max=d_max,
            side=pm_gen.side,
            depth_a=pm_gen.depth_a,
            over_tolerance=pm_gen.over_tolerance,
            svol=pm_gen.svol,
            tries_mmer=mmer_tries,
            tries_pmer=pmer_tries,
        )
        # build_network() carves the VOI, so voi_before must be read first
        voi_before = self._voi.sum()
        # Without area in the placement domain the first polymer the
        # network registers divides by zero, after its monomers were carved
        # out of the VOI: a copy to put back, taken in that case only. A
        # mesh without cells is not measured (VTK reports an error for it).
        no_area = (
            poly.GetNumberOfCells() == 0 or poly_surface_area(poly) == 0.0
        )
        voi_saved = self._voi.copy() if no_area else None
        try:
            net.build_network()
        except ZeroDivisionError:
            if not no_area:
                raise
            self._voi[...] = voi_saved
            self._mbs_without_area.add(mb_entity)
            _warn_no_area(mb_entity, *self._lipid_sources[mb_entity])
            return

        if net.num_mmers == 0:
            logger.info(
                "No %s membrane proteins generated on membrane %d.",
                code,
                mb_entity,
            )
            return

        self._stamp_network(net, pm_gen.mask)
        voxels = int(voi_before - self._voi.sum())

        spec = registry[code].membrane
        logger.info(
            "Inserted %d %s membrane proteins on lipid membrane %d (%s side, "
            "depth %.2f A, membrane domain |d| <= %.2f A).",
            net.num_mmers,
            code,
            mb_entity,
            pm_gen.side,
            pm_gen.depth_a,
            d_max,
        )
        self._mb_protein_displacement[self._entity_id_counter] = (
            code,
            remove_lipids,
            clash,
        )
        # Must run before _commit_component (reads _entity_id_counter before it
        # is incremented)
        self._collect_network_motifs(net)
        self._commit_component(
            type_key="mbprotein",
            model_name=code,
            count=net.num_mmers,
            voxels=voxels,
            hold_vtp=net.vtp,
            hold_skel_vtp=net.get_skel(),
            template=code,
            extra={
                "membrane": {
                    "entity": int(mb_entity),
                    "side": pm_gen.side,
                    "depth_A": float(pm_gen.depth_a),
                    "half_thickness_A": float(spec.half_thickness_A),
                    "frame_source": spec.source,
                    "needs_review": bool(spec.needs_review),
                    "d_max_A": d_max,
                    "remove_lipids": remove_lipids,
                    "clash_A": clash,
                }
            },
        )

    def remove_displaced_lipids(self, registry: "Registry") -> None:
        """Remove the lipids the placed membrane proteins displace.

        The tomogram step calls it once, after every ``.pms`` is placed. A
        lipid of any lipid membrane is dropped from the motif table, whole,
        when one of its heavy atoms clashes with a heavy atom of a membrane
        protein placed with ``PMER_REMOVE_LIPIDS``: closer than that
        protein's ``PMER_CLASH_A``, or by the van der Waals criterion with
        ``PMER_CLASH_A = vdw`` (``displacement.remove_displaced_lipids``).
        Each lipid membrane's registry entry gets, in its ``lipid`` block,
        ``n_removed_by_proteins`` and ``removed_by`` (protein label, as a
        string -> lipids removed), and its ``n_outer``, ``n_inner`` and
        ``n_rows`` are reduced by the lipids removed. Its :attr:`membranes`
        entry gets ``n_removed_by_proteins`` and ``proteins`` (the labels
        that displaced at least one lipid).

        Nothing is done unless a membrane protein was placed on a lipid
        membrane. Once one was, the keys are written even if no protein
        removes lipids, with zero counts.

        Args:
            registry (polnet.templates.Registry): Loaded template registry.
        """
        if not self._mb_protein_displacement:
            return
        from .membranes import lipids as lp
        from .membranes.displacement import remove_displaced_lipids

        lipid_entries = [
            e for e in self._label_registry if e["kind"] == lp.LIPID_KIND
        ]
        proteins = [
            {"label": label, "template": code, "clash_A": clash}
            for label, (code, remove, clash) in sorted(
                self._mb_protein_displacement.items()
            )
            if remove
        ]
        tic = time.time()
        keep, report = remove_displaced_lipids(
            self._motifs, lipid_entries, proteins, registry
        )
        self._motifs = self._motifs[keep]

        for entry in lipid_entries:
            label = int(entry["label"])
            mb = report["by_membrane"][label]
            block = entry["lipid"]
            block["n_outer"] -= mb["n_outer"]
            block["n_inner"] -= mb["n_inner"]
            block["n_rows"] -= mb["n_removed"]
            block["n_removed_by_proteins"] = mb["n_removed"]
            block["removed_by"] = {
                str(p): n for p, n in sorted(mb["by_protein"].items())
            }
            for sidecar_entry in self._membranes:
                if sidecar_entry["entity"] == label:
                    sidecar_entry["n_removed_by_proteins"] = mb["n_removed"]
                    sidecar_entry["proteins"] = sorted(mb["by_protein"])

        codes = {
            label: code
            for label, (code, _, _) in self._mb_protein_displacement.items()
        }
        for label, n in sorted(report["by_protein"].items()):
            logger.info(
                "Membrane protein entity %d (%s, %d placed) displaced %d "
                "lipids.",
                label,
                codes[label],
                int((self._motifs["label"] == label).sum()),
                n,
            )
        for entry in lipid_entries:
            label = int(entry["label"])
            logger.info(
                "Removed %d lipids displaced by membrane proteins from lipid "
                "membrane %d (%d candidates posed; %d rows left, %d outer, "
                "%d inner) in %.2f s.",
                report["by_membrane"][label]["n_removed"],
                label,
                report["n_candidates"],
                entry["lipid"]["n_rows"],
                entry["lipid"]["n_outer"],
                entry["lipid"]["n_inner"],
                time.time() - tic,
            )

    def print_summary(self) -> None:
        """Log a summary of the sample at ``INFO``.

        The shape, the voxel size, the voxels of the VOI before anything was
        placed and, per structure type, its count and its occupancy: the
        voxels its components carved over those of that VOI, in percent.
        """
        message = "Synthetic Sample Summary:\n"
        message += f"  Shape: {self._shape}\n"
        message += f"  Voxel Size: {self._v_size} A\n"
        message += f"  VOI Voxels: {self._voi_voxels}\n"
        message += "  Structure Counts:\n"
        for struct_type, count in self._structure_counts.items():
            message += f"    {struct_type}:\n"
            message += f"      Count: {count}\n"
            struct_voxels = self._voxel_counts.get(struct_type, 0)
            occupancy = 100.0 * struct_voxels / self._voi_voxels
            message += f"      Occupancy: {occupancy:.4f} %\n"
        logger.info(message)
