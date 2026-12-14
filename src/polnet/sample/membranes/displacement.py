"""Lipids displaced by membrane proteins.

:func:`remove_displaced_lipids` finds, once every membrane protein of
the scene is placed, the lipid rows of the motif table that a protein
displaces, as whole lipids, in two passes:

* **prefilter** -- a KD-tree over the lipid anchors keeps the lipids
  within ``R_protein + R_lipid + tolerance`` of a protein row (the
  bounding radii of the protein template and of the lipid conformers);
* **confirmation** -- the heavy atoms of each candidate and of every
  protein are posed by the renderer's ``transform_atoms`` and the lipid
  is removed when any lipid-protein heavy-atom pair is closer than the
  tolerance: ``PMER_CLASH_A`` (default :data:`DEFAULT_CLASH_A`), or the
  sum of the two Bondi radii minus :data:`VDW_OVERLAP_A` with
  ``PMER_CLASH_A = vdw``.

Also here: :func:`displacement_params` (the ``.pms`` keys),
:func:`pose_rows` and :func:`vdw_radius_a`. There is no random draw:
the same placed rows give the same removal.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np
from scipy.spatial import cKDTree

from ...render.density import Instances, transform_atoms
from ...templates import cache as template_cache
from .lipids import LEAFLET_OUTER

if TYPE_CHECKING:  # annotations only
    from ...templates.atoms import AtomSet
    from ...templates.registry import Registry

#: Default lipid-protein heavy-atom clash distance, A (``PMER_CLASH_A``).
DEFAULT_CLASH_A = 3.0

#: ``PMER_CLASH_A`` value selecting the per-pair van der Waals criterion.
CLASH_VDW = "vdw"

#: Overlap allowed under :data:`CLASH_VDW`, in A. A pair clashes below
#: ``r_lipid + r_protein - VDW_OVERLAP_A``.
VDW_OVERLAP_A = 0.4

#: The only criterion implemented, an anchor prefilter then an atomic clash.
CRITERION_HYBRID = "hybrid"


def displacement_params(params: dict) -> tuple:
    """Return the lipid-removal settings of a ``.pms`` dict.

    Args:
        params (dict): The keys and values of a ``.pms`` file.
            ``PMER_REMOVE_LIPIDS`` (default ``True``) must be a bool;
            ``PMER_CLASH_A`` (default :data:`DEFAULT_CLASH_A`) a positive
            distance in A or :data:`CLASH_VDW`, in upper or lower case.

    Returns:
        tuple: ``(remove, clash)``: whether to remove the displaced lipids,
        and the clash distance in A as a float, or :data:`CLASH_VDW`.

    Raises:
        ValueError: If ``PMER_REMOVE_LIPIDS`` is not a bool, or if
            ``PMER_CLASH_A`` is a string other than ``vdw`` (a numeric one
            too), a bool, or a number that is not finite and positive.
        TypeError: If ``PMER_CLASH_A`` is neither a string nor a number,
            ``None`` included.
    """
    remove = params.get("PMER_REMOVE_LIPIDS", True)
    if not isinstance(remove, (bool, np.bool_)):
        raise ValueError(
            f"PMER_REMOVE_LIPIDS must be True or False, got {remove!r}."
        )
    clash = params.get("PMER_CLASH_A", DEFAULT_CLASH_A)
    if isinstance(clash, str):
        if clash.strip().lower() != CLASH_VDW:
            raise ValueError(
                f"PMER_CLASH_A must be a distance in A or {CLASH_VDW!r}, "
                f"got {clash!r}."
            )
        clash = CLASH_VDW
    elif (
        isinstance(clash, (bool, np.bool_))
        or not np.isfinite(float(clash))
        or float(clash) <= 0.0
    ):
        raise ValueError(
            f"PMER_CLASH_A must be a positive distance in A or "
            f"{CLASH_VDW!r}, got {clash!r}."
        )
    else:
        clash = float(clash)
    return bool(remove), clash


def vdw_radius_a(atom_set: AtomSet) -> np.ndarray:
    """Bondi radius per atom, back from the template's van der Waals volumes.

    Args:
        atom_set (AtomSet): The atoms of a template; its ``vdw_volume_A3``
            holds ``4/3 pi r^3`` per atom.

    Returns:
        np.ndarray: ``(n_atoms,)`` radii in A.
    """
    volume = np.asarray(atom_set.vdw_volume_A3, dtype=np.float64)
    return np.cbrt(3.0 * volume / (4.0 * np.pi))


def pose_rows(atom_set: AtomSet, rows: np.ndarray) -> np.ndarray:
    """Heavy atoms of motif rows, posed as the renderer poses them.

    The rows' positions and quaternions go through float32, as the motif
    table stores them, so a check that poses the stored table sees the very
    distances the removal decided on.

    Args:
        atom_set (AtomSet): The atoms of the rows' template.
        rows (np.ndarray): Motif rows (``MOTIF_DTYPE``) of that template.

    Returns:
        np.ndarray: ``(n_rows, n_atoms, 3)`` positions in A, float64.
    """
    inst = Instances(
        atoms=atom_set,
        positions=np.stack([rows["x"], rows["y"], rows["z"]], 1).astype(
            np.float32
        ),
        quaternions=np.stack(
            [rows["q1"], rows["q2"], rows["q3"], rows["q4"]], 1
        ).astype(np.float32),
        entity=0,
        row_index=np.arange(len(rows), dtype=np.int32),
    )
    xyz, _, _, _ = transform_atoms(inst, "cpu")
    return xyz.cpu().numpy().astype(np.float64).reshape(len(rows), -1, 3)


def _protein_atoms(
    motifs: np.ndarray,
    protein_entries: list,
    registry: Registry,
    clash_a: float | str,
) -> tuple | None:
    """Posed heavy atoms of every membrane protein with rows in ``motifs``.

    Returns ``None`` when no protein has rows, else ``(xyz, label, radius,
    tol, centres, reach)``: per atom its position, entity, Bondi radius and
    clash tolerance (NaN under :data:`CLASH_VDW`); per row its position
    (through float32, as the table stores it) and the template's bounding
    radius about it.
    """
    p_xyz, p_label, p_radius, p_tol = [], [], [], []
    centres, reach = [], []
    for entry in protein_entries:
        label = int(entry["label"])
        rows = motifs[motifs["label"] == label]
        if len(rows) == 0:
            continue
        atom_set = template_cache.atoms(registry, entry["template"])
        xyz = pose_rows(atom_set, rows).reshape(-1, 3)
        radius = np.tile(vdw_radius_a(atom_set), len(rows))
        clash = entry.get("clash_A", clash_a)
        tol = (
            np.full(len(xyz), np.nan)
            if clash == CLASH_VDW
            else np.full(len(xyz), float(clash))
        )
        p_xyz.append(xyz)
        p_label.append(np.full(len(xyz), label, dtype=np.int64))
        p_radius.append(radius)
        p_tol.append(tol)
        centres.append(
            np.stack([rows["x"], rows["y"], rows["z"]], 1)
            .astype(np.float32)
            .astype(np.float64)
        )
        reach.append(np.full(len(rows), atom_set.bounding_radius_A))
    if not p_xyz:
        return None
    return tuple(
        np.concatenate(part)
        for part in (p_xyz, p_label, p_radius, p_tol, centres, reach)
    )


def _lipid_conformers(
    motifs: np.ndarray,
    lipid_rows: np.ndarray,
    lipid_by_label: dict,
    registry: Registry,
) -> tuple:
    """Return the conformers of the lipid rows, phosphorus at the origin.

    Returns ``(conformers, reach, r_max)``: ``{(label, ref): atoms}``, the
    largest bounding radius and the largest Bondi radius over them.
    """
    conformers = {}
    lipid_reach = 0.0
    lipid_r_max = 0.0
    for label, entry in lipid_by_label.items():
        refs = np.unique(
            motifs["monomer"][lipid_rows[motifs["label"][lipid_rows] == label]]
        )
        for ref in refs.tolist():
            atom_set = template_cache.atoms(
                registry, entry["templates"][int(ref) - 1]
            )
            conformers[(label, int(ref))] = atom_set
            lipid_reach = max(lipid_reach, atom_set.bounding_radius_A)
            lipid_r_max = max(lipid_r_max, float(vdw_radius_a(atom_set).max()))
    return conformers, lipid_reach, lipid_r_max


def _clash_radius(
    p_tol: np.ndarray, p_radius: np.ndarray, lipid_r_max: float
) -> float:
    """Return the largest distance a lipid-protein pair can clash at.

    It is the search radius.
    """
    vdw = np.isnan(p_tol)
    return max(
        float(np.nanmax(p_tol)) if (~vdw).any() else 0.0,
        (
            float(p_radius[vdw].max() + lipid_r_max - VDW_OVERLAP_A)
            if vdw.any()
            else 0.0
        ),
    )


def _candidate_lipids(
    motifs: np.ndarray,
    lipid_rows: np.ndarray,
    centres: np.ndarray,
    reach: np.ndarray,
    lipid_reach: float,
    tol_max: float,
) -> np.ndarray:
    """Prefilter: the lipid rows whose anchor is within reach of a protein row.

    A row is kept when its anchor lies within ``R_protein + R_lipid +
    tolerance`` of a protein row's position.
    The anchor is the phosphorus (the row's ``x, y, z``), ``R_protein``
    the template's bounding radius about its local origin (the row's
    position) and ``R_lipid`` the largest bounding radius about the
    phosphorus over the conformers the rows reference. No heavy atom of
    a lipid outside that ball can come within the tolerance of a protein
    heavy atom, so the prefilter loses nothing.
    """
    anchors = (
        np.stack(
            [
                motifs["x"][lipid_rows],
                motifs["y"][lipid_rows],
                motifs["z"][lipid_rows],
            ],
            1,
        )
        .astype(np.float32)
        .astype(np.float64)
    )
    hits = cKDTree(anchors).query_ball_point(
        centres, reach + lipid_reach + tol_max
    )
    cand = np.unique(
        np.concatenate([np.asarray(h, dtype=np.int64) for h in hits])
    )
    return lipid_rows[cand]


def _clashing_lipids(
    motifs: np.ndarray,
    cand: np.ndarray,
    conformers: dict,
    proteins: tuple,
    tol_max: float,
) -> tuple:
    """Confirm the candidates against the protein heavy atoms.

    The comparison uses the posed heavy atoms of each candidate.

    Returns ``(removed, culprit)``: the candidate rows with a lipid-protein
    heavy-atom pair under the tolerance, each booked once to the protein of
    its closest clashing pair (ties to the lower label); both empty when
    nothing clashes.
    """
    p_xyz, p_label, p_radius, p_tol = proteins
    l_xyz, l_row, l_radius = [], [], []
    cand_rows = motifs[cand]
    for key in sorted(conformers):
        label, ref = key
        sel = np.nonzero(
            (cand_rows["label"] == label) & (cand_rows["monomer"] == ref)
        )[0]
        if len(sel) == 0:
            continue
        atom_set = conformers[key]
        l_xyz.append(pose_rows(atom_set, cand_rows[sel]).reshape(-1, 3))
        l_row.append(np.repeat(cand[sel], atom_set.n_atoms))
        l_radius.append(np.tile(vdw_radius_a(atom_set), len(sel)))
    l_xyz = np.concatenate(l_xyz)
    l_row = np.concatenate(l_row)
    l_radius = np.concatenate(l_radius)

    pairs = cKDTree(l_xyz).sparse_distance_matrix(
        cKDTree(p_xyz), tol_max, output_type="ndarray"
    )
    i, j, dist = pairs["i"], pairs["j"], pairs["v"]
    threshold = np.where(
        np.isnan(p_tol[j]), l_radius[i] + p_radius[j] - VDW_OVERLAP_A, p_tol[j]
    )
    clash = dist < threshold
    row, label, dist = l_row[i[clash]], p_label[j[clash]], dist[clash]
    if len(row) == 0:
        return row, label
    # one booking per lipid: its closest clashing pair, ties to the lower label
    order = np.lexsort((label, dist, row))
    first = np.ones(len(order), dtype=bool)
    first[1:] = row[order][1:] != row[order][:-1]
    return row[order][first], label[order][first]


def _book_removals(
    report: dict, motifs: np.ndarray, removed: np.ndarray, culprit: np.ndarray
) -> None:
    """Book the removed lipids into ``report``.

    Counts per membrane, leaflet and protein.
    """
    report["n_removed"] = int(len(removed))
    for r, p in zip(removed.tolist(), culprit.tolist()):
        mb = report["by_membrane"][int(motifs["label"][r])]
        mb["n_removed"] += 1
        if int(motifs["polymer"][r]) == LEAFLET_OUTER:
            mb["n_outer"] += 1
        else:
            mb["n_inner"] += 1
        mb["by_protein"][p] = mb["by_protein"].get(p, 0) + 1
        report["by_protein"][p] += 1


def remove_displaced_lipids(
    motifs: np.ndarray,
    lipid_entries: list,
    protein_entries: list,
    registry: Registry,
    *,
    criterion: str = CRITERION_HYBRID,
    clash_a: float | str = DEFAULT_CLASH_A,
) -> tuple:
    """Rows of ``motifs`` to keep once the displaced lipids are removed.

    The candidates are chosen by proximity, not by entity: a lipid of any
    lipid membrane that clashes is removed, and the removal is booked to
    its own membrane.

    Args:
        motifs (np.ndarray): The scene's motif table (``MOTIF_DTYPE``).
        lipid_entries (list): Label-registry entries of the lipid membranes
            (``kind = "lipid"``); ``label`` and ``templates`` are read.
        protein_entries (list): One dict per membrane-protein entity taking
            part, with ``label``, ``template`` (registry code) and
            optionally ``clash_A`` (in A, or ``"vdw"``; ``clash_a``
            when absent).
        registry (Registry): The loaded template registry.
        criterion (str): Only ``"hybrid"`` (anchor prefilter, then
            atomic clash).
        clash_a (float | str): Tolerance of the entities with no ``clash_A``
            of their own, in A or ``"vdw"``.

    Returns:
        tuple: ``(keep_mask, report)``. ``keep_mask`` is a bool array over
        the rows of ``motifs`` (False = a removed lipid). ``report`` holds
        ``n_candidates`` (lipids posed), ``n_removed``, ``by_protein``
        (protein label -> lipids removed), ``by_membrane`` (lipid label ->
        ``{"n_removed", "n_outer", "n_inner", "by_protein"}``). A lipid
        clashing with several proteins is removed once and booked to the
        protein of its closest clashing pair (ties to the lower label).

    Raises:
        ValueError: For an unknown ``criterion``.
    """
    if criterion != CRITERION_HYBRID:
        raise ValueError(
            f"criterion must be {CRITERION_HYBRID!r}, got {criterion!r}."
        )
    keep = np.ones(len(motifs), dtype=bool)
    lipid_by_label = {int(e["label"]): e for e in lipid_entries}
    report = {
        "n_candidates": 0,
        "n_removed": 0,
        "by_protein": {int(p["label"]): 0 for p in protein_entries},
        "by_membrane": {
            label: {
                "n_removed": 0,
                "n_outer": 0,
                "n_inner": 0,
                "by_protein": {},
            }
            for label in lipid_by_label
        },
    }
    lipid_rows = np.nonzero(np.isin(motifs["label"], list(lipid_by_label)))[0]
    if len(lipid_rows) == 0 or not protein_entries:
        return keep, report

    proteins = _protein_atoms(motifs, protein_entries, registry, clash_a)
    if proteins is None:
        return keep, report
    p_xyz, p_label, p_radius, p_tol, centres, reach = proteins
    conformers, lipid_reach, lipid_r_max = _lipid_conformers(
        motifs, lipid_rows, lipid_by_label, registry
    )
    tol_max = _clash_radius(p_tol, p_radius, lipid_r_max)

    cand = _candidate_lipids(
        motifs, lipid_rows, centres, reach, lipid_reach, tol_max
    )
    report["n_candidates"] = int(len(cand))
    if len(cand) == 0:
        return keep, report

    removed, culprit = _clashing_lipids(
        motifs, cand, conformers, (p_xyz, p_label, p_radius, p_tol), tol_max
    )
    if len(removed) == 0:
        return keep, report
    keep[removed] = False
    _book_removals(report, motifs, removed, culprit)
    return keep, report
