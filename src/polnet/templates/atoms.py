"""Atom-set loader: template source file -> :class:`AtomSet`.

:func:`load` reads a template's mmCIF/PDB source with gemmi, applies
the hetatm/altloc/model policy carried by its
:class:`~polnet.templates.registry.TemplateEntry` (hydrogens and waters
are dropped whatever the entry says), and returns an
:class:`AtomSet`: the kept atoms' coordinates in the template's local
frame, their atomic numbers, van der Waals volumes, mmCIF chains and
bonded-hydrogen counts.
"""

import logging
from dataclasses import dataclass, field

import gemmi
import numpy as np

from .hydrogens import H_COUNT, n_h_by_proximity, n_h_by_table
from .registry import TemplateEntry

logger = logging.getLogger(__name__)

VDW_RADIUS_A = {
    "H": 1.20,
    "C": 1.70,
    "N": 1.55,
    "O": 1.52,
    "S": 1.80,
    "P": 1.80,
}
VDW_RADIUS_DEFAULT_A = 1.80
WATER_NAMES = frozenset({"HOH", "WAT", "DOD", "H2O"})


@dataclass
class AtomSet:
    """Atoms of one template, transformed into its local frame.

    The dtypes below are the ones :func:`load` builds; the constructor
    neither converts nor checks its arrays. On a set with no atoms
    :attr:`bounding_radius_A` raises ``ValueError`` and :attr:`centroid`
    is NaN.

    Attributes:
        xyz (np.ndarray): float32 ``(N, 3)`` local-frame coordinates, in A.
        z (np.ndarray): int8 ``(N,)`` atomic numbers.
        vdw_volume_A3 (np.ndarray): float32 ``(N,)`` van der Waals
            volumes ``4/3 * pi * r**3``, in A^3.
        chain (np.ndarray): int32 ``(N,)`` index of each atom's chain in
            ``chain_ids``. Defaults to an empty array for atom sets
            built by hand (e.g. in tests) rather than through
            :func:`load`.
        chain_ids (tuple[str, ...]): Chain names (mmCIF
            chain/``auth_asym_id``), in first-appearance order; ``chain``
            indexes into this tuple. Defaults to empty.
        n_h (np.ndarray | None): int8 ``(N,)`` hydrogens bonded to each
            atom (dropped from the set; the renderer deposits them on the
            atom when it folds hydrogens). ``None``, the default,
            becomes zeros.
        n_atoms_without_h_rule (int): Kept atoms of residues deposited
            without hydrogens whose ``(residue, atom)`` pair is not in
            :data:`~polnet.templates.hydrogens.H_COUNT`, counted with
            no hydrogen; metadata only.
    """

    xyz: np.ndarray
    z: np.ndarray
    vdw_volume_A3: np.ndarray
    chain: np.ndarray = field(
        default_factory=lambda: np.zeros(0, dtype=np.int32)
    )
    chain_ids: tuple[str, ...] = ()
    n_h: np.ndarray | None = None
    n_atoms_without_h_rule: int = 0

    def __post_init__(self) -> None:
        if self.n_h is None:
            self.n_h = np.zeros(len(self.xyz), dtype=np.int8)

    @property
    def n_atoms(self) -> int:
        """Number of atoms in the set."""
        return self.xyz.shape[0]

    @property
    def centroid(self) -> np.ndarray:
        """Unweighted mean of ``xyz``, a float64 ``(3,)`` array."""
        return np.mean(self.xyz.astype(np.float64), axis=0)

    @property
    def bounding_radius_A(self) -> float:
        """Largest distance of an atom from the local origin, in A."""
        return float(
            np.max(np.linalg.norm(self.xyz.astype(np.float64), axis=1))
        )


def _vdw_volume_A3(element_name: str) -> float:
    """Return ``4/3 pi r**3`` for the Bondi radius of an element.

    An element not in ``VDW_RADIUS_A`` takes ``VDW_RADIUS_DEFAULT_A``.
    """
    radius = VDW_RADIUS_A.get(element_name.upper(), VDW_RADIUS_DEFAULT_A)
    return 4.0 / 3.0 * np.pi * radius**3


def _kept_atoms(model: gemmi.Model, entry: TemplateEntry) -> tuple[
    list[tuple[float, float, float]],
    list[int],
    list[float],
    list[str],
    list[int],
    int,
    int,
]:
    """Filter one model's atoms per the entry's residue/atom policy.

    Skips waters (by name) and, when ``entry.hetatm == "drop"``,
    HETATM residues; per atom, skips hydrogens and, when
    ``entry.altloc == "first"``, any atom whose altloc is set and
    differs from the first non-null altloc seen in that residue.

    The skipped hydrogens are not lost: a residue that contains any
    gives each kept heavy atom its bonded-hydrogen count by
    proximity; a residue without hydrogens uses the
    :func:`~polnet.templates.hydrogens.n_h_by_table` rule per atom.

    Returns:
        tuple[list[tuple[float, float, float]], list[int], list[float],
        list[str], list[int], int, int]: Parallel lists
        ``(xyz, z, volume, chain_name, n_h)``, the 4th holding each kept atom's
        mmCIF chain name and the 5th its bonded-hydrogen count, plus the number
        of kept atoms with no hydrogen rule and the number of unassigned
        hydrogens, as ``(..., n_without_rule, n_unassigned)``.
    """
    xyz = []
    z = []
    volume = []
    chain_name = []
    n_h: list[int] = []
    n_without_rule = 0
    n_unassigned = 0
    for chain in model:
        for residue in chain:
            if residue.name in WATER_NAMES:
                continue
            if entry.hetatm == "drop" and residue.het_flag == "H":
                continue
            first_altloc = None
            res_xyz = []
            res_names = []
            h_xyz = []
            for atom in residue:
                element = atom.element
                if entry.altloc == "first" and atom.altloc != "\0":
                    if first_altloc is None:
                        first_altloc = atom.altloc
                    elif atom.altloc != first_altloc:
                        continue
                pos = atom.pos
                if element.name in ("H", "D"):
                    h_xyz.append((pos.x, pos.y, pos.z))
                    continue
                res_xyz.append((pos.x, pos.y, pos.z))
                res_names.append(atom.name)
                z.append(element.atomic_number)
                volume.append(_vdw_volume_A3(element.name))
                chain_name.append(chain.name)
            xyz.extend(res_xyz)
            if h_xyz:
                counts, unassigned = n_h_by_proximity(res_xyz, h_xyz)
                n_h.extend(int(c) for c in counts)
                n_unassigned += unassigned
            else:
                for name in res_names:
                    count = n_h_by_table(residue.name, name)
                    if (residue.name, name) not in H_COUNT:
                        n_without_rule += 1
                    n_h.append(count)
    return xyz, z, volume, chain_name, n_h, n_without_rule, n_unassigned


def load(entry: TemplateEntry) -> AtomSet:
    """Load the kept atoms of a template, posed in its local frame.

    Reads ``entry.source`` with gemmi and takes ``entry.model``: one
    model, or every model of the structure, concatenated, when it is
    ``"all"`` (chains of the same name in different models then share
    one entry of ``chain_ids``). Waters (by residue name) and hydrogens
    (H and D) are dropped, ``entry.hydrogens`` is not read; HETATM
    residues are dropped when ``entry.hetatm == "drop"``; when
    ``entry.altloc == "first"``, an atom whose altloc is set is kept
    only if it carries the first altloc label seen in its residue. The
    kept coordinates are mapped through ``entry.local_frame``.

    Each kept atom takes its bonded-hydrogen count from the hydrogens
    of its residue, by proximity, or from the table when the residue
    holds none (:mod:`polnet.templates.hydrogens`). Hydrogens with no
    heavy atom of their residue closer than 1.3 A are not counted and
    are logged in one warning.

    Args:
        entry (TemplateEntry): A validated registry entry.

    Returns:
        AtomSet: The kept atoms, with the dtypes :class:`AtomSet` lists.

    Raises:
        FileNotFoundError: If ``entry.source`` does not exist.
        ValueError: If ``entry.model`` is an index beyond the number of
            models of the structure, or if the filtering leaves no atom.
    """
    if not entry.source.is_file():
        raise FileNotFoundError(
            f"{entry.code}: source not found at {entry.source}"
        )
    structure = gemmi.read_structure(str(entry.source))

    xyz = []
    z = []
    volume = []
    chain_name = []
    n_h = []
    n_without_rule = 0
    n_unassigned = 0
    if entry.model == "all":
        for model in structure:
            m_xyz, m_z, m_volume, m_chain, m_nh, m_nr, m_nu = _kept_atoms(
                model, entry
            )
            xyz.extend(m_xyz)
            z.extend(m_z)
            volume.extend(m_volume)
            chain_name.extend(m_chain)
            n_h.extend(m_nh)
            n_without_rule += m_nr
            n_unassigned += m_nu
    else:
        if len(structure) < entry.model:
            raise ValueError(
                f"{entry.code}: model {entry.model} requested but the "
                f"structure has {len(structure)} model(s)"
            )
        model = structure[entry.model - 1]
        (
            xyz,
            z,
            volume,
            chain_name,
            n_h,
            n_without_rule,
            n_unassigned,
        ) = _kept_atoms(model, entry)

    if not xyz:
        raise ValueError(f"{entry.code}: no atoms remain after filtering")

    if n_unassigned:
        logger.warning(
            "%s: %d hydrogen(s) have no heavy atom within 1.3 A and "
            "are not counted",
            entry.code,
            n_unassigned,
        )

    local_xyz = entry.local_frame.apply(np.asarray(xyz, dtype=np.float64))

    # Chain names in first-appearance order (dict preserves insertion
    # order; values are unused, only the key order matters).
    chain_ids = tuple(dict.fromkeys(chain_name))
    chain_index = {name: i for i, name in enumerate(chain_ids)}
    chain = np.asarray(
        [chain_index[name] for name in chain_name], dtype=np.int32
    )

    return AtomSet(
        xyz=local_xyz.astype(np.float32),
        z=np.asarray(z, dtype=np.int8),
        vdw_volume_A3=np.asarray(volume, dtype=np.float32),
        chain=chain,
        chain_ids=chain_ids,
        n_h=np.asarray(n_h, dtype=np.int8),
        n_atoms_without_h_rule=n_without_rule,
    )
