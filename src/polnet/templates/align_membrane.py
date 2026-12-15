"""Membrane-normal alignment for membrane-protein registry templates.

Two independent ways to find a membrane protein's local frame:

* :func:`opm_lookup` and :func:`opm_frame` — fetch the oriented
  coordinates published by the `Orientations of Proteins in
  Membranes <https://opm.phar.umich.edu>`_ (OPM) database, when an
  exact-match entry exists there, and Kabsch-fit the deposited CA
  atoms onto them.
* :func:`local_fit` — a hydrophobic-slab fit on the deposited atoms
  alone, the fallback for templates absent from OPM.

The module also holds the frame-comparison helpers
(:func:`angle_deg`, :func:`axis_deg`, :func:`sign_agrees`,
:func:`centre_offset_A`, :func:`flip_frame_local_x`) and a CLI
(:func:`main`). The CLI runs both fits on every processed template,
compares them against each other and against the template's current
registry frame, prints a markdown table, and writes a JSON report.
``--write`` folds the result back into ``registry.yaml`` under the
per-entry rule of ``_apply_write``.
"""

import argparse
import json
import math
import re
import urllib.request
from dataclasses import dataclass
from pathlib import Path
from collections.abc import Container
from typing import TYPE_CHECKING

import gemmi
import numpy as np
from scipy.optimize import minimize
from scipy.spatial import cKDTree
from scipy.spatial.transform import Rotation

from polnet.utils.affine import (
    quat_mult,
    quat_to_mat,
    quat_two_vectors,
    rot_to_quat,
)

from .registry import DEFAULTS, Registry, write_registry

if TYPE_CHECKING:  # annotations only
    import os

    import numpy.typing as npt

    from .registry import TemplateEntry

OPM_SEARCH_URL = (
    "https://opm-back.cc.lehigh.edu/opm-backend/primary_structures"
    "?search={pdb_id}&pageSize=5"
)
OPM_PDB_URL = "https://opm-assets.storage.googleapis.com/pdb/{pdb_id}.pdb"

_HALF_THICKNESS_RE = re.compile(
    r"1/2 of bilayer thickness:\s*([-+]?\d+\.?\d*)"
)
_CURVED_MARGIN_A = 4.0

STANDARD_AA = frozenset(
    {
        "ALA",
        "ARG",
        "ASN",
        "ASP",
        "CYS",
        "GLN",
        "GLU",
        "GLY",
        "HIS",
        "ILE",
        "LEU",
        "LYS",
        "MET",
        "PHE",
        "PRO",
        "SER",
        "THR",
        "TRP",
        "TYR",
        "VAL",
    }
)
_HYDROPHOBIC = frozenset(
    {"ALA", "VAL", "LEU", "ILE", "MET", "PHE", "TRP", "CYS"}
)
_CHARGED = frozenset({"ASP", "GLU", "LYS", "ARG"})

_SLAB_HALF_WIDTH_A = 15.0
_EXPOSURE_RADIUS_A = 10.0
_EXPOSURE_MAX_NEIGHBORS = 20
_FIB_DIRECTIONS = 2000
_CENTRE_STEP_A = 2.0
LOCAL_HALF_THICKNESS_A = 15.0

WATER_NAMES = frozenset({"HOH", "WAT", "DOD", "H2O"})


# ---------------------------------------------------------------------------
# OPM lookup
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class OpmEntry:
    """One resolved OPM oriented-structure entry.

    Attributes:
        pdb_id (str): Lower-case PDB accession, as matched against OPM.
        half_thickness_A (float): Half the bilayer thickness in A, parsed
            from the oriented PDB file (:func:`parse_opm_header`).
        pdb_path (Path): Path to the cached oriented PDB file.
        curved (bool): True when the modelled ``DUM`` membrane is not
            planar (dummy-atom z range beyond ``2 * half_thickness_A +
            4`` A).
        opm_id (str): OPM's internal database id for this structure.
    """

    pdb_id: str
    half_thickness_A: float
    pdb_path: Path
    curved: bool
    opm_id: str


def parse_opm_header(text: str) -> tuple[float, bool]:
    """Parse an OPM oriented-PDB file for thickness and curvature.

    The half thickness is the number after ``1/2 of bilayer thickness:``
    on the first line that holds that text. The dummy atoms of the
    membrane are the ``HETATM`` records of residue ``DUM``, their z read
    from columns 47-54.

    Args:
        text (str): Full contents of the OPM PDB file.

    Returns:
        tuple[float, bool]: ``(half_thickness_A, curved)``.
        ``curved`` is True when the ``DUM`` dummy-atom z range
        exceeds ``2 * half_thickness_A + 4``, and False for a file with
        no ``DUM`` atom.

    Raises:
        ValueError: If no line holds the bilayer thickness, or if the z
            field of a ``DUM`` record is not a number.
    """
    half_thickness = None
    z_values = []
    for line in text.splitlines():
        if half_thickness is None:
            match = _HALF_THICKNESS_RE.search(line)
            if match:
                half_thickness = float(match.group(1))
        if line.startswith("HETATM") and line[17:20].strip() == "DUM":
            z_values.append(float(line[46:54]))
    if half_thickness is None:
        raise ValueError("no bilayer-thickness REMARK line found")
    curved = False
    if z_values:
        z_range = max(z_values) - min(z_values)
        curved = z_range > 2.0 * half_thickness + _CURVED_MARGIN_A
    return half_thickness, curved


def opm_lookup(pdb_id: str, cache_dir: "str | os.PathLike") -> OpmEntry | None:
    """Look up and cache an OPM oriented structure for a PDB id.

    Two files are cached under ``cache_dir``, independently: the search
    result ``<pdb_id>.json`` and the oriented structure ``<pdb_id>.pdb``,
    the id in lower case. Either being present already skips the
    corresponding network call (60 s timeout), including a cached
    negative search result. A search hit is an object of the response
    whose ``pdbid`` equals the id, case aside.

    Args:
        pdb_id (str): PDB accession, any case.
        cache_dir (str | os.PathLike): Directory for cached search
            results and PDB downloads; created if missing.

    Returns:
        OpmEntry | None: The entry, or ``None`` if OPM has no exact-match
        entry for the id.

    Raises:
        ValueError: If the oriented PDB file holds no bilayer thickness,
            as :func:`parse_opm_header` raises it.
        urllib.error.URLError: If a request cannot be opened. No error
            of the network calls is caught.
    """
    pdb_id = pdb_id.lower()
    cache_dir = Path(cache_dir)
    cache_dir.mkdir(parents=True, exist_ok=True)
    meta_path = cache_dir / f"{pdb_id}.json"
    pdb_path = cache_dir / f"{pdb_id}.pdb"

    if meta_path.is_file():
        meta = json.loads(meta_path.read_text(encoding="utf-8"))
    else:
        url = OPM_SEARCH_URL.format(pdb_id=pdb_id)
        with urllib.request.urlopen(url, timeout=60) as response:
            payload = json.loads(response.read().decode("utf-8"))
        meta = {"found": False}
        if payload.get("total_objects", 0):
            for obj in payload.get("objects", []):
                if str(obj.get("pdbid", "")).lower() == pdb_id:
                    meta = {"found": True, "opm_id": str(obj["id"])}
                    break
        meta_path.write_text(json.dumps(meta), encoding="utf-8")

    if not meta.get("found"):
        return None

    if not pdb_path.is_file():
        url = OPM_PDB_URL.format(pdb_id=pdb_id)
        with urllib.request.urlopen(url, timeout=60) as response:
            pdb_path.write_bytes(response.read())

    half_thickness, curved = parse_opm_header(
        pdb_path.read_text(encoding="utf-8", errors="ignore")
    )
    return OpmEntry(
        pdb_id=pdb_id,
        half_thickness_A=half_thickness,
        pdb_path=pdb_path,
        curved=curved,
        opm_id=meta["opm_id"],
    )


# ---------------------------------------------------------------------------
# OPM Kabsch frame
# ---------------------------------------------------------------------------


def _protein_ca_chains(
    structure: gemmi.Structure,
) -> list[tuple[str, np.ndarray, tuple[str, ...]]]:
    """Per-chain CA positions and residue-name tuples, model 1.

    HETATM residues are skipped; chains left with no CA atom are dropped.

    Returns:
        list[tuple[str, np.ndarray, tuple[str, ...]]]: ``(chain_name,
        ca_xyz, resnames)`` for each remaining chain, in file order.
    """
    model = structure[0]
    chains = []
    for chain in model:
        names = []
        xyz = []
        for residue in chain:
            if residue.het_flag == "H":
                continue
            ca = None
            for atom in residue:
                if atom.name == "CA":
                    ca = atom
                    break
            if ca is None:
                continue
            names.append(residue.name)
            xyz.append((ca.pos.x, ca.pos.y, ca.pos.z))
        if names:
            chains.append(
                (chain.name, np.asarray(xyz, dtype=np.float64), tuple(names))
            )
    return chains


def _kabsch(P: np.ndarray, Q: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Return ``(R, t)`` with ``Q_i ~= R @ P_i + t`` (Kabsch fit)."""
    p_c = P.mean(axis=0)
    q_c = Q.mean(axis=0)
    rotation, _ = Rotation.align_vectors(Q - q_c, P - p_c)
    R = rotation.as_matrix()
    t = q_c - R @ p_c
    return R, t


def _score_kabsch_candidate(
    xyz: np.ndarray,
    oxyz: np.ndarray,
    all_src_xyz: np.ndarray,
    tree: cKDTree,
    n_ca: int,
) -> tuple[float, np.ndarray, np.ndarray, float, int]:
    """Kabsch-fit one candidate chain pair and score the whole fit.

    Returns:
        tuple[float, np.ndarray, np.ndarray, float, int]:
        ``(score, R, t, rmsd, n_matched)`` for this candidate transform;
        ``score = n_matched / n_ca`` is the fraction of ``all_src_xyz`` landing
        within 1 A of an OPM CA under it.
    """
    R, t = _kabsch(xyz, oxyz)
    transformed = all_src_xyz @ R.T + t
    dist, _ = tree.query(transformed)
    n_matched = int(np.sum(dist <= 1.0))
    residual = xyz @ R.T + t - oxyz
    rmsd = float(np.sqrt(np.mean(np.sum(residual**2, axis=1))))
    return n_matched / n_ca, R, t, rmsd, n_matched


def _best_kabsch_candidate(
    src_chains: list[tuple[str, np.ndarray, tuple[str, ...]]],
    opm_chains: list[tuple[str, np.ndarray, tuple[str, ...]]],
) -> tuple[float, np.ndarray, np.ndarray, float, int, int] | None:
    """Find the best OPM chain match of the largest matchable deposited chain.

    Tries deposited chains largest first; the first one with any
    identically-sequenced OPM chain is scored against every such
    candidate, and the search stops there (per :func:`opm_frame`'s
    matching rule).

    Returns:
        tuple[float, np.ndarray, np.ndarray, float, int, int] | None:
        ``(score, R, t, rmsd, n_matched, n_ca)`` for the winning candidate, or
        None if no deposited chain has an identically-sequenced OPM chain.
    """
    all_src_xyz = np.concatenate([c[1] for c in src_chains], axis=0)
    tree = cKDTree(np.concatenate([c[1] for c in opm_chains], axis=0))
    n_ca = all_src_xyz.shape[0]

    best = None
    for _, xyz, names in sorted(src_chains, key=lambda c: -len(c[2])):
        candidates = [oc[1] for oc in opm_chains if oc[2] == names]
        if not candidates:
            continue
        for oxyz in candidates:
            candidate = _score_kabsch_candidate(
                xyz, oxyz, all_src_xyz, tree, n_ca
            )
            if best is None or candidate[0] > best[0]:
                best = candidate
        break

    return None if best is None else best + (n_ca,)


def opm_frame(
    source_cif: "str | os.PathLike", opm_pdb: "str | os.PathLike"
) -> tuple[np.ndarray, np.ndarray, float, int, int]:
    """Kabsch-fit deposited CA atoms onto an OPM oriented structure.

    Both files are read as chains of CA atoms: first model, HETATM
    residues skipped. Deposited chains are matched to OPM chains by
    identical residue-name sequence (not by chain label, since an OPM
    file can be a renamed biological assembly). The largest deposited
    chain with such a match is fitted onto each of its
    identically-sequenced OPM candidates; a candidate is scored by the
    fraction of ALL deposited CAs landing within 1 A of some OPM CA
    after its Kabsch transform, and the best candidate wins.

    Args:
        source_cif (str | os.PathLike): Path to the deposited source,
            mmCIF or PDB.
        opm_pdb (str | os.PathLike): Path to the OPM oriented PDB file.

    Returns:
        tuple[np.ndarray, np.ndarray, float, int, int]: ``(R, t, rmsd,
        n_matched, n_ca)``. ``R`` ``(3, 3)`` and ``t`` ``(3,)`` map
        deposited source coordinates into the OPM frame:
        ``r_opm = R @ r_src + t``. ``rmsd``, in A, is over the winning
        chain's own CA pairs; ``n_matched`` of the ``n_ca`` deposited
        CAs lie within 1 A of an OPM CA under that transform.

    Raises:
        ValueError: If either file has no CA atom outside HETATM
            residues in its first model, or if no deposited chain has
            an identically sequenced OPM chain.
    """
    src_chains = _protein_ca_chains(gemmi.read_structure(str(source_cif)))
    opm_chains = _protein_ca_chains(gemmi.read_structure(str(opm_pdb)))
    if not src_chains or not opm_chains:
        raise ValueError(f"{source_cif}: no protein chains with CA atoms")

    best = _best_kabsch_candidate(src_chains, opm_chains)
    if best is None:
        raise ValueError(
            f"{Path(source_cif).stem}: no OPM chain matches any "
            "deposited chain by residue sequence"
        )

    _, R, t, rmsd, n_matched, n_ca = best
    return R, t, rmsd, n_matched, n_ca


# ---------------------------------------------------------------------------
# Local hydrophobic-slab fit
# ---------------------------------------------------------------------------


def _fibonacci_hemisphere(n: int) -> np.ndarray:
    """Return n unit vectors spread over the +z hemisphere."""
    golden_angle = np.pi * (3.0 - np.sqrt(5.0))
    i = np.arange(n) + 0.5
    z = 1.0 - i / n
    radius = np.sqrt(np.clip(1.0 - z * z, 0.0, None))
    theta = golden_angle * i
    x = radius * np.cos(theta)
    y = radius * np.sin(theta)
    return np.stack([x, y, z], axis=1)


def _heavy_atoms(structure: gemmi.Structure) -> tuple[np.ndarray, np.ndarray]:
    """All non-hydrogen, non-water atoms of the first model.

    Returns:
        tuple[np.ndarray, np.ndarray]: ``(xyz, z)``, float64 arrays of shape
        ``(N, 3)`` and ``(N,)`` (atomic number).
    """
    xyz = []
    z = []
    for chain in structure[0]:
        for residue in chain:
            if residue.name in WATER_NAMES:
                continue
            for atom in residue:
                if atom.element.name in ("H", "D"):
                    continue
                xyz.append((atom.pos.x, atom.pos.y, atom.pos.z))
                z.append(atom.element.atomic_number)
    return (
        np.asarray(xyz, dtype=np.float64),
        np.asarray(z, dtype=np.float64),
    )


def _residue_points(
    structure: gemmi.Structure,
) -> tuple[np.ndarray, np.ndarray]:
    """CB (or CA) point and hydrophobicity of each standard residue.

    One point per standard amino-acid residue of the first model.
    CB is preferred (GLY has none, and a backbone-only model may
    have none at all); CA is the fallback, not a GLY-only special
    case, so a backbone-only structure like a stripped ``5ide.cif``
    still yields a point per residue instead of an empty set.

    Returns:
        tuple[np.ndarray, np.ndarray]: ``(points, h)``, float64 arrays of shape
        ``(N, 3)`` and ``(N,)``, ``h`` in ``{-1, 0, 1}``.
    """
    points = []
    h = []
    for chain in structure[0]:
        for residue in chain:
            name = residue.name
            if name not in STANDARD_AA:
                continue
            atom = None
            fallback = None
            for a in residue:
                if a.name == "CB":
                    atom = a
                    break
                if a.name == "CA":
                    fallback = a
            if atom is None:
                atom = fallback
            if atom is None:
                continue
            points.append((atom.pos.x, atom.pos.y, atom.pos.z))
            if name in _HYDROPHOBIC:
                h.append(1.0)
            elif name in _CHARGED:
                h.append(-1.0)
            else:
                h.append(0.0)
    return (
        np.asarray(points, dtype=np.float64),
        np.asarray(h, dtype=np.float64),
    )


def _exposed_mask(points: np.ndarray) -> np.ndarray:
    """Return True where a point has fewer than 20 neighbours within 10 A."""
    tree = cKDTree(points)
    counts = tree.query_ball_point(
        points, r=_EXPOSURE_RADIUS_A, return_length=True
    )
    return (counts - 1) < _EXPOSURE_MAX_NEIGHBORS


def _coarse_slab_search(
    points: np.ndarray, weighted_h: np.ndarray
) -> tuple[np.ndarray, float, float]:
    """Fibonacci-hemisphere x 2 A centre-step search for the slab.

    Returns:
        tuple[np.ndarray, float, float]: ``(best_n, best_c, best_score)`` under
        the exact ``score(n, c)`` formula.
    """
    directions = _fibonacci_hemisphere(_FIB_DIRECTIONS)
    best_score = -np.inf
    best_n = directions[0]
    best_c = 0.0
    for n in directions:
        proj = points @ n
        lo, hi = float(proj.min()), float(proj.max())
        n_steps = max(1, int(math.ceil((hi - lo) / _CENTRE_STEP_A)) + 1)
        centres = np.linspace(lo, hi, n_steps)
        mask = np.abs(proj[:, None] - centres[None, :]) <= _SLAB_HALF_WIDTH_A
        scores = (mask * weighted_h[:, None]).sum(axis=0)
        idx = int(np.argmax(scores))
        if scores[idx] > best_score:
            best_score = float(scores[idx])
            best_n = n
            best_c = float(centres[idx])
    return best_n, best_c, best_score


def _slab_direction(theta: float, phi: float) -> np.ndarray:
    """Return the unit vector from spherical angles (colatitude, azimuth)."""
    return np.array(
        [
            math.sin(theta) * math.cos(phi),
            math.sin(theta) * math.sin(phi),
            math.cos(theta),
        ]
    )


def _slab_hard_score(
    points: np.ndarray, weighted_h: np.ndarray, n: np.ndarray, c: float
) -> float:
    """Return the exact ``score(n, c)``: weighted hydrophobicity in slab."""
    proj = points @ n
    mask = np.abs(proj - c) <= _SLAB_HALF_WIDTH_A
    return float(np.sum(weighted_h[mask]))


def _refine_slab_fit(
    points: np.ndarray,
    weighted_h: np.ndarray,
    best_n: np.ndarray,
    best_c: float,
    best_score: float,
) -> tuple[np.ndarray, float, float]:
    """Nelder-Mead refinement against a smoothed proxy of score(n, c).

    ``score(n, c)`` is a step function of ``(theta, phi, c)``: flat
    almost everywhere, so Nelder-Mead has no gradient signal to
    climb against the exact indicator. This instead tapers the slab
    edge over ``_CENTRE_STEP_A`` so the search can out-resolve the
    coarse grid; the result is re-scored exactly and only accepted
    if it beats the coarse best, so the returned score always uses
    the literal ``|n . r - c| <= 15`` rule.

    Returns:
        tuple[np.ndarray, float, float]: ``(best_n, best_c, best_score)``,
        refined if that improved on the coarse-search input.
    """
    theta0 = math.acos(float(np.clip(best_n[2], -1.0, 1.0)))
    phi0 = math.atan2(best_n[1], best_n[0])
    c_bound = float(np.max(np.linalg.norm(points, axis=1))) + 1.0

    def _soft_objective(x: np.ndarray) -> float:
        """Negative soft-window slab score at ``(theta, phi, c)``."""
        theta, phi, c = x
        n = _slab_direction(theta, phi)
        proj = points @ n
        window = 0.5 * (
            1.0
            + np.tanh((_SLAB_HALF_WIDTH_A - np.abs(proj - c)) / _CENTRE_STEP_A)
        )
        return -float(np.sum(weighted_h * window))

    result = minimize(
        _soft_objective,
        x0=np.array([theta0, phi0, best_c]),
        method="Nelder-Mead",
        bounds=[(0.0, math.pi), (-math.pi, math.pi), (-c_bound, c_bound)],
    )
    theta, phi, c = result.x
    n_refined = _slab_direction(theta, phi)
    refined_score = _slab_hard_score(points, weighted_h, n_refined, c)
    if refined_score > best_score:
        return n_refined, float(c), refined_score
    return best_n, best_c, best_score


def _fix_normal_sign(
    structure: gemmi.Structure, n0: np.ndarray, c0: float
) -> tuple[np.ndarray, float, np.ndarray]:
    """Flip ``(n0, c0)`` if the Z-weighted heavy atoms sit at negative z.

    The weighted sum of ``n0 . r - c0`` over all heavy atoms, each
    weighted by its atomic number, decides.

    Returns:
        tuple[np.ndarray, float, np.ndarray]: ``(n0, c0, all_xyz)``;
        ``all_xyz`` (the heavy-atom set) is returned too since the caller needs
        it to place the frame's origin.
    """
    all_xyz, all_z = _heavy_atoms(structure)
    weighted_z = np.sum(all_z * (all_xyz @ n0 - c0))
    if weighted_z < 0:
        n0 = -n0
        c0 = -c0
    return n0, c0, all_xyz


def _slab_frame(
    n0: np.ndarray, c0: float, all_xyz: np.ndarray
) -> tuple[np.ndarray, np.ndarray]:
    """Quaternion and translation of the fitted local frame.

    The membrane is centred at z = 0 and the atom centroid sits at
    x = y = 0.
    """
    quaternion = quat_two_vectors(n0, np.array([0.0, 0.0, 1.0]))
    R = quat_to_mat(quaternion)
    p_all = all_xyz.mean(axis=0)
    p_m = p_all + (c0 - float(n0 @ p_all)) * n0
    t = -R @ p_m
    return quaternion, t


def local_fit(
    source_cif: "str | os.PathLike",
) -> tuple[np.ndarray, float, float, np.ndarray, np.ndarray]:
    """Hydrophobic-slab fit of a membrane normal on deposited atoms.

    Every standard amino-acid residue of the first model gives one
    point, its CB (or CA if none), scored +1 if hydrophobic (ALA, VAL,
    LEU, ILE, MET, PHE, TRP, CYS), -1 if charged (ASP, GLU, LYS, ARG)
    and 0 otherwise, and 0 as well unless solvent-exposed (fewer than
    20 other points within 10 A). The fit maximises the summed score
    inside a 30 A slab ``|n . r - c| <= 15``: 2000 Fibonacci-sphere
    hemisphere directions x centre steps of at most 2 A, then a
    Nelder-Mead refinement, kept only if it raises the score. The
    normal's sign is fixed so that the atomic-number-weighted sum of
    ``n . r - c`` over all heavy, non-water atoms is not negative.

    Args:
        source_cif (str | os.PathLike): Path to the deposited source,
            mmCIF or PDB.

    Returns:
        tuple[np.ndarray, float, float, np.ndarray, np.ndarray]: In order,
        ``(normal, centre_A, score, quaternion, translation_A)``. The
        slab's mid-plane is ``normal . r = centre_A`` in source
        coordinates, ``normal`` a unit ``(3,)`` vector, and ``score``
        the slab's summed score. ``quaternion`` ``(4,)``, as
        ``(w, x, y, z)``, and ``translation_A`` ``(3,)`` map the source
        into a local frame with ``normal`` on +z, the slab's mid-plane
        at z = 0 and the centroid of the heavy atoms at x = y = 0:
        ``r_local = quat_to_mat(quaternion) @ r_src + translation_A``.

    Raises:
        ValueError: If the first model has no standard amino-acid
            residue with a CB or CA atom.
    """
    structure = gemmi.read_structure(str(source_cif))
    points, h = _residue_points(structure)
    if points.shape[0] == 0:
        raise ValueError(f"{source_cif}: no standard amino-acid residues")
    weighted_h = np.where(_exposed_mask(points), h, 0.0)

    best_n, best_c, best_score = _coarse_slab_search(points, weighted_h)
    best_n, best_c, best_score = _refine_slab_fit(
        points, weighted_h, best_n, best_c, best_score
    )

    n0 = best_n / np.linalg.norm(best_n)
    n0, c0, all_xyz = _fix_normal_sign(structure, n0, best_c)
    quaternion, t = _slab_frame(n0, c0, all_xyz)

    return n0, c0, best_score, quaternion, t


# ---------------------------------------------------------------------------
# Frame comparison
# ---------------------------------------------------------------------------


def normal_in_source(R: np.ndarray) -> np.ndarray:
    """Return a frame's local +z axis, expressed back in source coordinates.

    Args:
        R (np.ndarray): ``(3, 3)`` rotation mapping source coordinates
            into the frame (``r_frame = R @ r_source + t``).

    Returns:
        np.ndarray: ``(3,)`` vector ``R.T @ (0, 0, 1)``, the third row of
        ``R``; a unit vector when ``R`` is a rotation.
    """
    return np.asarray(R).T @ np.array([0.0, 0.0, 1.0])


def angle_deg(n1: np.ndarray, n2: np.ndarray) -> float:
    """Angle between two vectors, in degrees.

    Args:
        n1 (np.ndarray): ``(3,)`` vector; it need not be a unit vector.
        n2 (np.ndarray): ``(3,)`` vector; it need not be a unit vector.

    Returns:
        float: The angle, in ``[0, 180]``; NaN if either vector is zero.
    """
    u1 = n1 / np.linalg.norm(n1)
    u2 = n2 / np.linalg.norm(n2)
    return float(np.degrees(np.arccos(np.clip(np.dot(u1, u2), -1.0, 1.0))))


def axis_deg(angle: float) -> float:
    """Undirected axis error: folds an angle in [0, 180] to [0, 90].

    A membrane normal's sign is a separate question from whether the
    fitted axis itself is right; a near-180 ``angle_deg`` is a
    correct axis with the opposite sign, not a bad fit.

    Args:
        angle (float): Angle between two normals in degrees, as
            :func:`angle_deg` returns it.

    Returns:
        float: ``min(angle, 180 - angle)``.
    """
    return min(angle, 180.0 - angle)


def sign_agrees(n1: np.ndarray, n2: np.ndarray) -> bool:
    """Whether two normals point into the same half-space.

    Args:
        n1 (np.ndarray): ``(3,)`` vector.
        n2 (np.ndarray): ``(3,)`` vector.

    Returns:
        bool: ``True`` when their dot product is positive; orthogonal
        vectors do not agree.
    """
    return bool(np.dot(np.asarray(n1), np.asarray(n2)) > 0.0)


_FLIP_X180_QUATERNION = np.array([0.0, 1.0, 0.0, 0.0])
_FLIP_X180_MATRIX = np.diag([1.0, -1.0, -1.0])


def flip_frame_local_x(
    quaternion: "npt.ArrayLike", translation_A: "npt.ArrayLike"
) -> tuple[np.ndarray, np.ndarray]:
    """Compose a 180 degree rotation about the local x axis onto a frame.

    The flipped frame sends a source point to ``(x, -y, -z)`` of where
    the frame sends it, so local +z becomes -z. The source point at the
    frame's origin (where the bilayer centre sits) and the line of the
    z axis (where the atom centroid sits) are both kept, since it is a
    pure rotation about the local origin.

    Args:
        quaternion (npt.ArrayLike): The frame's quaternion,
            ``(w, x, y, z)``.
        translation_A (npt.ArrayLike): The frame's ``translation_A``,
            3 numbers.

    Returns:
        tuple[np.ndarray, np.ndarray]: The flipped
        ``(quaternion, translation_A)``, float64 arrays of shapes
        ``(4,)`` and ``(3,)``.
    """
    q_new = quat_mult(np.asarray(quaternion), _FLIP_X180_QUATERNION)
    t_new = _FLIP_X180_MATRIX @ np.asarray(translation_A)
    return q_new, t_new


def frame_centre_source(R: np.ndarray, t: "npt.ArrayLike") -> np.ndarray:
    """Return the source-coordinate point a frame maps to its own origin.

    Args:
        R (np.ndarray): ``(3, 3)`` rotation of the frame
            (``r_frame = R @ r_source + t``).
        t (npt.ArrayLike): ``(3,)`` translation of the frame.

    Returns:
        np.ndarray: ``(3,)`` point ``-R.T @ t``.
    """
    return -np.asarray(R).T @ np.asarray(t)


def centre_offset_A(
    p_a: np.ndarray, p_b: np.ndarray, n_ref: "npt.ArrayLike"
) -> float:
    """Signed distance between two frame-centre points, along n_ref.

    Args:
        p_a (np.ndarray): ``(3,)`` first point, in A.
        p_b (np.ndarray): ``(3,)`` second point, in A.
        n_ref (npt.ArrayLike): ``(3,)`` reference direction; it is
            normalised here.

    Returns:
        float: The component of ``p_b - p_a`` along ``n_ref``, in A;
        positive when ``p_b`` lies further along ``n_ref``.
    """
    u = np.asarray(n_ref) / np.linalg.norm(n_ref)
    return float(np.dot(np.asarray(p_b) - np.asarray(p_a), u))


@dataclass(frozen=True)
class _Frame:
    """A rigid frame's local origin and +z axis, in source coordinates."""

    point: np.ndarray
    normal: np.ndarray


def _frame_from_transform(R: np.ndarray, t: "npt.ArrayLike") -> _Frame:
    """Build a :class:`_Frame` from a source-to-frame rigid transform."""
    return _Frame(point=frame_centre_source(R, t), normal=normal_in_source(R))


_NULL_COMPARISON = {
    "angle": None,
    "axis": None,
    "sign_agrees": None,
    "offset_A": None,
}


def _compare_frames(reference: _Frame, other: _Frame) -> dict:
    """One pairwise comparison of a frame against a reference frame.

    Angle, axis error, sign agreement, and the other frame's centre
    offset along the reference normal.

    Returns:
        dict: ``{"angle", "axis", "sign_agrees", "offset_A"}``.
    """
    angle = angle_deg(other.normal, reference.normal)
    return {
        "angle": angle,
        "axis": axis_deg(angle),
        "sign_agrees": sign_agrees(other.normal, reference.normal),
        "offset_A": centre_offset_A(
            reference.point, other.point, reference.normal
        ),
    }


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------


def _opm_result(
    entry: "TemplateEntry", pdb_id: str, opm_cache_dir: "str | os.PathLike"
) -> dict | None:
    """OPM lookup and Kabsch frame for one code.

    Returns:
        dict | None: None if OPM has no entry for ``pdb_id``, else
        ``{"opm_entry", "frame", "R", "t", "rmsd", "n_matched", "n_ca"}``.
    """
    opm_entry = opm_lookup(pdb_id, opm_cache_dir)
    if opm_entry is None:
        return None
    R, t, rmsd, n_matched, n_ca = opm_frame(entry.source, opm_entry.pdb_path)
    return {
        "opm_entry": opm_entry,
        "frame": _frame_from_transform(R, t),
        "R": R,
        "t": t,
        "rmsd": rmsd,
        "n_matched": n_matched,
        "n_ca": n_ca,
    }


def _local_result(entry: "TemplateEntry") -> dict:
    """Return the local hydrophobic-slab fit and its frame, for one code."""
    normal, centre, score, quaternion, translation = local_fit(entry.source)
    return {
        "normal": normal,
        "centre_A": centre,
        "score": score,
        "quaternion": quaternion,
        "translation_A": translation,
        "frame": _Frame(
            point=frame_centre_source(quat_to_mat(quaternion), translation),
            normal=normal,
        ),
    }


def _build_row(
    code: str,
    registry_frame: _Frame,
    opm_result: dict | None,
    local_result: dict,
) -> dict:
    """Assemble one code's result dict from its three inputs.

    ``pdb_id`` is added by the caller (:func:`_process_code`);
    everything else lives here.
    """
    local_frame = local_result["frame"]
    local_vs_registry = _compare_frames(registry_frame, local_frame)

    if opm_result is None:
        local_vs_opm = _NULL_COMPARISON
        opm_vs_registry = _NULL_COMPARISON
        reference = "registry"
        offset_A = local_vs_registry["offset_A"]
    else:
        local_vs_opm = _compare_frames(opm_result["frame"], local_frame)
        opm_vs_registry = _compare_frames(registry_frame, opm_result["frame"])
        reference = "opm"
        offset_A = local_vs_opm["offset_A"]

    return {
        "code": code,
        "opm": None if opm_result is None else opm_result["opm_entry"],
        "R_opm": None if opm_result is None else opm_result["R"],
        "t_opm": None if opm_result is None else opm_result["t"],
        "kabsch_rmsd": None if opm_result is None else opm_result["rmsd"],
        "kabsch_n_matched": (
            None if opm_result is None else opm_result["n_matched"]
        ),
        "kabsch_n_ca": None if opm_result is None else opm_result["n_ca"],
        "local_normal": local_result["normal"],
        "local_centre_A": local_result["centre_A"],
        "local_score": local_result["score"],
        "local_quaternion": local_result["quaternion"],
        "local_translation_A": local_result["translation_A"],
        "angle_local_vs_opm": local_vs_opm["angle"],
        "axis_local_vs_opm": local_vs_opm["axis"],
        "sign_local_vs_opm": local_vs_opm["sign_agrees"],
        "angle_local_vs_registry": local_vs_registry["angle"],
        "axis_local_vs_registry": local_vs_registry["axis"],
        "sign_local_vs_registry": local_vs_registry["sign_agrees"],
        "angle_opm_vs_registry": opm_vs_registry["angle"],
        "axis_opm_vs_registry": opm_vs_registry["axis"],
        "sign_opm_vs_registry": opm_vs_registry["sign_agrees"],
        "offset_local_vs_registry": local_vs_registry["offset_A"],
        "offset_local_vs_opm": local_vs_opm["offset_A"],
        "reference": reference,
        "offset_A": offset_A,
    }


def _process_code(
    registry: Registry, code: str, opm_cache_dir: "str | os.PathLike"
) -> dict:
    """Run both alignment paths for one registry code and compare them."""
    entry = registry[code]
    pdb_id = entry.provenance.get("pdb_id")
    if not pdb_id:
        raise ValueError(f"{code}: provenance.pdb_id is required")

    registry_frame = _frame_from_transform(
        entry.local_frame.matrix(), entry.local_frame.translation_A
    )
    opm_result = _opm_result(entry, pdb_id, opm_cache_dir)
    local_result = _local_result(entry)

    row = _build_row(code, registry_frame, opm_result, local_result)
    row["pdb_id"] = pdb_id
    return row


def _fmt(value: float | bool | None, digits: int = 2) -> str:
    """Table-cell formatter: None -> "-", bool -> yes/no, else fixed."""
    if value is None:
        return "-"
    if isinstance(value, bool):
        return "yes" if value else "no"
    return f"{value:.{digits}f}"


_TABLE_HEADERS = [
    "code",
    "opm",
    "half_thickness_A",
    "kabsch_rmsd",
    "curved",
    "local_score",
    "angle_local_vs_opm",
    "axis_local_vs_opm",
    "sign_local_vs_opm",
    "angle_local_vs_registry",
    "axis_local_vs_registry",
    "sign_local_vs_registry",
    "angle_opm_vs_registry",
    "axis_opm_vs_registry",
    "sign_opm_vs_registry",
    "offset_A",
]


def _row_values(row: dict) -> list[str]:
    """Format one table row's cell values, in ``_TABLE_HEADERS`` order."""
    opm = row["opm"]
    half_thickness = (
        opm.half_thickness_A if opm is not None else LOCAL_HALF_THICKNESS_A
    )
    return [
        row["code"],
        opm.opm_id if opm is not None else "-",
        _fmt(half_thickness),
        _fmt(row["kabsch_rmsd"], 3),
        _fmt(opm.curved if opm is not None else None),
        _fmt(row["local_score"], 0),
        _fmt(row["angle_local_vs_opm"]),
        _fmt(row["axis_local_vs_opm"]),
        _fmt(row["sign_local_vs_opm"]),
        _fmt(row["angle_local_vs_registry"]),
        _fmt(row["axis_local_vs_registry"]),
        _fmt(row["sign_local_vs_registry"]),
        _fmt(row["angle_opm_vs_registry"]),
        _fmt(row["axis_opm_vs_registry"]),
        _fmt(row["sign_opm_vs_registry"]),
        _fmt(row["offset_A"]),
    ]


def _print_table(rows: list[dict]) -> None:
    """Print the comparison rows as a markdown table."""
    print("| " + " | ".join(_TABLE_HEADERS) + " |")
    print("|" + "|".join(["---"] * len(_TABLE_HEADERS)) + "|")
    for row in rows:
        print("| " + " | ".join(str(v) for v in _row_values(row)) + " |")


def _print_opm_axis_summary(rows: list[dict]) -> None:
    """Summarise local-fit-vs-OPM axis recovery over the OPM rows."""
    opm_rows = [row for row in rows if row["opm"] is not None]
    n = len(opm_rows)
    axis_le_10 = sum(1 for row in opm_rows if row["axis_local_vs_opm"] <= 10.0)
    axis_le_20 = sum(1 for row in opm_rows if row["axis_local_vs_opm"] <= 20.0)
    sign_ok = sum(1 for row in opm_rows if row["sign_local_vs_opm"])
    print(
        f"\n{n} OPM entries: local-vs-OPM axis_deg <= 10: {axis_le_10}/{n}; "
        f"<= 20: {axis_le_20}/{n}; sign agrees: {sign_ok}/{n}"
    )


def _to_json_row(row: dict) -> dict:
    """Return the JSON-serialisable form of one comparison row."""
    opm = row["opm"]
    return {
        "code": row["code"],
        "pdb_id": row["pdb_id"],
        "opm": (
            None
            if opm is None
            else {
                "opm_id": opm.opm_id,
                "half_thickness_A": opm.half_thickness_A,
                "curved": opm.curved,
                "kabsch_rmsd_A": row["kabsch_rmsd"],
                "kabsch_n_matched": row["kabsch_n_matched"],
                "kabsch_n_ca": row["kabsch_n_ca"],
            }
        ),
        "local_fit": {
            "normal": [float(v) for v in row["local_normal"]],
            "centre_A": row["local_centre_A"],
            "score": row["local_score"],
            "quaternion": [float(v) for v in row["local_quaternion"]],
            "translation_A": [float(v) for v in row["local_translation_A"]],
        },
        "angle_local_vs_opm_deg": row["angle_local_vs_opm"],
        "axis_local_vs_opm_deg": row["axis_local_vs_opm"],
        "sign_local_vs_opm_agrees": row["sign_local_vs_opm"],
        "angle_local_vs_registry_deg": row["angle_local_vs_registry"],
        "axis_local_vs_registry_deg": row["axis_local_vs_registry"],
        "sign_local_vs_registry_agrees": row["sign_local_vs_registry"],
        "angle_opm_vs_registry_deg": row["angle_opm_vs_registry"],
        "axis_opm_vs_registry_deg": row["axis_opm_vs_registry"],
        "sign_opm_vs_registry_agrees": row["sign_opm_vs_registry"],
        "offset_local_vs_registry_A": row["offset_local_vs_registry"],
        "offset_local_vs_opm_A": row["offset_local_vs_opm"],
        "reference": row["reference"],
        "offset_A": row["offset_A"],
    }


def _local_fit_provenance(row: dict) -> dict:
    """Return the ``provenance.local_fit`` block every processed entry gets."""
    return {
        "angle_to_registry_deg": round(row["angle_local_vs_registry"], 3),
        "axis_to_registry_deg": round(row["axis_local_vs_registry"], 3),
        "sign_agrees_registry": row["sign_local_vs_registry"],
        "offset_A": round(row["offset_local_vs_registry"], 3),
        "score": row["local_score"],
    }


def _adopt_local_fit(
    entry: "TemplateEntry",
    entry_dict: dict,
    row: dict,
    keep_current_side: Container[str],
) -> None:
    """Write the local-fit frame for a code with no OPM match.

    ``entry_dict["local_frame"]`` and ``["membrane"]`` still hold the
    pre-write registry values when this runs; the frame and the
    membrane's ``source`` are copied to ``provenance.legacy_frame``
    before both blocks are replaced. When ``row``'s
    code is in ``keep_current_side`` and the fitted normal's sign
    disagrees with ``entry``'s (pre-write) registry frame, the
    written frame is flipped 180 degrees about its local x axis and
    ``provenance.sign_override`` records it.
    """
    code = row["code"]
    quaternion = np.asarray(row["local_quaternion"], dtype=np.float64)
    translation = np.asarray(row["local_translation_A"], dtype=np.float64)

    if code in keep_current_side:
        registry_normal = normal_in_source(entry.local_frame.matrix())
        if sign_agrees(row["local_normal"], registry_normal):
            print(
                f"{code}: fitted sign already agrees with the current "
                "registry frame; no flip"
            )
        else:
            quaternion, translation = flip_frame_local_x(
                quaternion, translation
            )
            entry_dict["provenance"]["sign_override"] = "legacy_side"
            print(f"{code}: flipped to keep the current registry side")

    entry_dict["provenance"]["legacy_frame"] = {
        "quaternion": list(entry_dict["local_frame"]["quaternion"]),
        "translation_A": list(entry_dict["local_frame"]["translation_A"]),
        "source": entry_dict.get("membrane", {}).get("source"),
    }
    entry_dict["local_frame"] = {
        "quaternion": [round(float(v), 8) for v in quaternion],
        "translation_A": [round(float(v), 3) for v in translation],
    }
    entry_dict["membrane"] = {
        "normal": "+z",
        "half_thickness_A": LOCAL_HALF_THICKNESS_A,
        "source": "local_fit",
        "needs_review": True,
    }


def _apply_write(
    entry: "TemplateEntry",
    entry_dict: dict,
    row: dict,
    adopt_local_fit: bool = False,
    keep_current_side: Container[str] = (),
) -> None:
    """Apply the write rules for one entry, mutating ``entry_dict``.

    An OPM match replaces ``local_frame`` and ``membrane`` outright,
    applied to the source coordinates (not composed onto the
    existing frame). Without OPM, the default is to keep the
    existing frame and membrane block, forced to
    ``needs_review: true``; with ``adopt_local_fit``, the local-fit
    frame is written instead (see :func:`_adopt_local_fit`). Either
    way, ``provenance.local_fit`` is written.
    """
    entry_dict["provenance"]["local_fit"] = _local_fit_provenance(row)

    opm = row["opm"]
    if opm is None:
        if adopt_local_fit:
            _adopt_local_fit(entry, entry_dict, row, keep_current_side)
        elif "membrane" in entry_dict:
            entry_dict["membrane"]["needs_review"] = True
        return

    registry_origin_src = frame_centre_source(
        entry.local_frame.matrix(),
        np.asarray(entry.local_frame.translation_A),
    )
    origin_shift = row["R_opm"] @ registry_origin_src + row["t_opm"]
    quaternion = rot_to_quat(row["R_opm"])
    entry_dict["local_frame"] = {
        "quaternion": [round(float(v), 8) for v in quaternion],
        "translation_A": [round(float(v), 3) for v in row["t_opm"]],
    }
    entry_dict["membrane"] = {
        "normal": "+z",
        "half_thickness_A": opm.half_thickness_A,
        "source": "OPM",
        "needs_review": opm.curved,
    }
    entry_dict["provenance"]["opm_id"] = opm.opm_id
    entry_dict["provenance"]["opm_kabsch_rmsd_A"] = round(
        row["kabsch_rmsd"], 4
    )
    entry_dict["provenance"]["legacy_shift_A"] = [
        round(float(v), 2) for v in origin_shift
    ]


def _write_entries(
    registry_path: "str | os.PathLike",
    rows: list[dict],
    adopt_local_fit: bool = False,
    keep_current_side: Container[str] = (),
) -> None:
    """Fold the alignment result for every row back into the registry.

    Entries with an OPM match get ``local_frame`` and ``membrane``
    replaced outright, applied to the source coordinates (not
    composed onto the existing frame). Entries without OPM keep
    their current frame and membrane block, forced to
    ``needs_review: true``, unless ``adopt_local_fit`` is set (see
    :func:`_adopt_local_fit`). Every row gets ``provenance.local_fit``.
    """
    registry = Registry.load(registry_path)
    entries = {code: registry.entry_dict(code) for code in registry}

    for row in rows:
        code = row["code"]
        _apply_write(
            registry[code],
            entries[code],
            row,
            adopt_local_fit,
            keep_current_side,
        )

    # The file is rewritten whole: schema version 1 and the built-in
    # DEFAULTS, whatever the loaded file declared. entry_dict() has
    # already merged the file's own defaults into every entry.
    write_registry(registry_path, 1, DEFAULTS, entries)


def _write_json_report(
    out_path: "str | os.PathLike", report: dict, merge: bool
) -> None:
    """Write the alignment JSON report to ``out_path``.

    ``merge`` (set when ``--codes`` was given) updates only the
    processed codes' records in the existing file, leaving every
    other code's record unchanged. Without ``merge`` the file is
    overwritten in full.
    """
    output = report
    if merge and Path(out_path).is_file():
        with open(out_path, "r", encoding="utf-8") as fh:
            output = json.load(fh)
        output.update(report)
    with open(out_path, "w", encoding="utf-8") as fh:
        json.dump(output, fh, indent=2, sort_keys=True)


def main() -> None:
    """CLI entry point of ``python -m polnet.templates.align_membrane``.

    Processes the chosen codes (``--codes``, or every entry with a
    ``membrane`` block): the OPM lookup, with its Kabsch fit when OPM
    has the structure, and the local fit. Prints the comparison table
    and the OPM axis summary, and writes the JSON report to ``--out``,
    merged into an existing report when ``--codes`` is given. OPM files
    are cached in ``cache/opm`` beside the registry file. Entries are
    read from their source files as they are.

    With ``--write`` the result is folded back into the registry file,
    which is rewritten whole with ``version: 1`` and the built-in
    ``DEFAULTS`` as its ``defaults`` block.

    Raises:
        ValueError: If a processed entry has no ``provenance.pdb_id``.
    """
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument(
        "--registry", required=True, type=Path, help="path to registry.yaml"
    )
    parser.add_argument(
        "--codes",
        nargs="+",
        default=None,
        help=(
            "registry codes to process; default: every code that "
            "carries a 'membrane' block"
        ),
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=Path("data/templates/membrane_alignment.json"),
    )
    parser.add_argument(
        "--write",
        action="store_true",
        help="fold the result back into --registry (mutates it)",
    )
    parser.add_argument(
        "--adopt-local-fit",
        action="store_true",
        help=(
            "for codes without an OPM match, write the local-fit "
            "frame instead of keeping the existing one (--write only)"
        ),
    )
    parser.add_argument(
        "--keep-current-side",
        nargs="+",
        default=[],
        metavar="CODE",
        help=(
            "with --adopt-local-fit, flip the local-fit frame for "
            "these codes if its normal disagrees in sign with the "
            "current registry frame"
        ),
    )
    args = parser.parse_args()

    registry = Registry.load(args.registry)
    codes = args.codes or sorted(
        c for c in registry if registry[c].membrane is not None
    )
    opm_cache_dir = registry.root / "cache" / "opm"

    rows = [_process_code(registry, code, opm_cache_dir) for code in codes]

    _print_table(rows)
    _print_opm_axis_summary(rows)

    report = {row["code"]: _to_json_row(row) for row in rows}
    args.out.parent.mkdir(parents=True, exist_ok=True)
    _write_json_report(args.out, report, merge=args.codes is not None)
    print(f"\nwrote {args.out}")

    if args.write:
        _write_entries(
            args.registry,
            rows,
            args.adopt_local_fit,
            set(args.keep_current_side),
        )
        print(f"wrote {args.registry}")


if __name__ == "__main__":
    main()
