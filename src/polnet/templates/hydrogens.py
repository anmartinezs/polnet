"""Bonded-hydrogen counts per heavy atom, for hydrogen folding.

Template hydrogens are dropped at load; the renderer folds them onto
their heavy atoms through ``n_H``, the number of hydrogens bonded to
each kept atom. This module supplies ``n_H`` from two sources:

* :func:`n_h_by_table`, a lookup in :data:`H_COUNT`, the
  per-``(residue, atom)`` table (amino acids, MSE, RNA and DNA
  nucleotides) for residues deposited without hydrogens;
* :func:`n_h_by_proximity`, which counts the hydrogens a residue does
  carry, each assigned to its nearest heavy atom.

:func:`residue_total` sums the table over one residue.
"""

from typing import TYPE_CHECKING

import numpy as np
from scipy.spatial import cKDTree

if TYPE_CHECKING:  # annotations only
    import numpy.typing as npt

_BACKBONE = "N:1 CA:1 C:0 O:0 OXT:0"

_AMINO_ACIDS = {
    "ALA": "CB:3",
    "ARG": "CB:2 CG:2 CD:2 NE:1 CZ:0 NH1:1 NH2:2",
    "ASN": "CB:2 CG:0 OD1:0 ND2:2",
    "ASP": "CB:2 CG:0 OD1:0 OD2:0",
    "CYS": "CB:2 SG:1",
    "GLN": "CB:2 CG:2 CD:0 OE1:0 NE2:2",
    "GLU": "CB:2 CG:2 CD:0 OE1:0 OE2:0",
    "GLY": "",
    "HIS": "CB:2 CG:0 ND1:1 CD2:1 CE1:1 NE2:0",
    "ILE": "CB:1 CG1:2 CG2:3 CD1:3",
    "LEU": "CB:2 CG:1 CD1:3 CD2:3",
    "LYS": "CB:2 CG:2 CD:2 CE:2 NZ:2",
    "MET": "CB:2 CG:2 SD:0 CE:3",
    "PHE": "CB:2 CG:0 CD1:1 CD2:1 CE1:1 CE2:1 CZ:1",
    "PRO": "CB:2 CG:2 CD:2",
    "SER": "CB:2 OG:1",
    "THR": "CB:1 OG1:1 CG2:3",
    "TRP": "CB:2 CG:0 CD1:1 CD2:0 NE1:1 CE2:0 CE3:1 CZ2:1 CZ3:1 CH2:1",
    "TYR": "CB:2 CG:0 CD1:1 CD2:1 CE1:1 CE2:1 CZ:0 OH:1",
    "VAL": "CB:1 CG1:3 CG2:3",
}

_PHOSPHATE = "P:0 OP1:0 OP2:0 OP3:0 O5':0 O3':0"
_RNA_SUGAR = "C1':1 C2':1 O2':1 C3':1 C4':1 O4':0 C5':2"
_DNA_SUGAR = "C1':1 C2':2 C3':1 C4':1 O4':0 C5':2"
_BASES = {
    "A": "N9:0 C8:1 N7:0 C5:0 C6:0 N6:2 N1:0 C2:1 N3:0 C4:0",
    "C": "N1:0 C2:0 O2:0 N3:0 C4:0 N4:2 C5:1 C6:1",
    "G": "N9:0 C8:1 N7:0 C5:0 C6:0 O6:0 N1:1 C2:0 N2:2 N3:0 C4:0",
    "U": "N1:0 C2:0 O2:0 N3:1 C4:0 O4:0 C5:1 C6:1",
    "T": "N1:0 C2:0 O2:0 N3:1 C4:0 O4:0 C5:0 C7:3 C6:1",
}


def _parse(spec: str) -> dict:
    """Parse ``"N:1 CA:1"`` into ``{"N": 1, "CA": 1}``."""
    out = {}
    for token in spec.split():
        name, count = token.rsplit(":", 1)
        out[name] = int(count)
    return out


def _build_table() -> dict:
    """Assemble :data:`H_COUNT` from the per-residue specs.

    The table is the neutral-residue count of a residue inside a
    chain: backbone N carries one H (PRO none), CA one (GLY two), C
    and O none; carboxylates (ASP, GLU, nucleic-acid phosphates) are
    deprotonated, LYS NZ carries two, HIS is the ND1-protonated
    tautomer; terminal extra hydrogens are not added. Per-residue
    totals (:func:`residue_total`): ALA 5, ARG 12, ASN 6, ASP 4,
    CYS 5, GLN 8, GLU 6, GLY 3, HIS 7, ILE 11, LEU 11, LYS 12, MET 9
    (MSE alike), PHE 9, PRO 7, SER 5, THR 7, TRP 10, TYR 9, VAL 9;
    RNA A, C, G 11 and U 10; DNA DA, DC, DG 11 and DT 12.
    """
    table = {}

    def add(residue: str, spec: str) -> None:
        """Add the atoms of ``spec`` to the table under ``residue``."""
        for atom, count in _parse(spec).items():
            table[(residue, atom)] = count

    for name, side in _AMINO_ACIDS.items():
        add(name, _BACKBONE + " " + side)
    table[("GLY", "CA")] = 2
    table[("PRO", "N")] = 0
    # Selenomethionine: SE in place of SD, otherwise MET.
    add("MSE", _BACKBONE + " " + _AMINO_ACIDS["MET"].replace("SD", "SE"))
    for base in "ACGU":
        add(base, _PHOSPHATE + " " + _RNA_SUGAR + " " + _BASES[base])
    for base in "ACGT":
        add("D" + base, _PHOSPHATE + " " + _DNA_SUGAR + " " + _BASES[base])
    return table


H_COUNT = _build_table()
"""Bonded-hydrogen count per ``(residue_name, atom_name)``."""


def residue_total(residue_name: str) -> int:
    """Sum the table's hydrogen counts over one residue.

    Args:
        residue_name (str): Residue name as :data:`H_COUNT` spells it,
            e.g. ``"ALA"``; compared as given, without stripping blanks.

    Returns:
        int: Hydrogens of the residue as a chain member (ALA 5); 0 for a
        name the table does not hold.
    """
    return sum(n for (res, _), n in H_COUNT.items() if res == residue_name)


def n_h_by_table(residue_name: str, atom_name: str) -> int:
    """Bonded-hydrogen count of one atom, 0 when it has no rule.

    Args:
        residue_name (str): Residue name; surrounding blanks are stripped.
        atom_name (str): Atom name; surrounding blanks are stripped.

    Returns:
        int: The :data:`H_COUNT` entry, 0 for any pair not in the table.
    """
    return H_COUNT.get((residue_name.strip(), atom_name.strip()), 0)


def n_h_by_proximity(
    xyz_heavy: "npt.ArrayLike", xyz_h: "npt.ArrayLike", cutoff_A: float = 1.3
) -> tuple[np.ndarray, int]:
    """Count the hydrogens bonded to each heavy atom by distance.

    Each hydrogen goes to its nearest heavy atom when that atom is
    closer than ``cutoff_A``; a hydrogen whose nearest heavy atom is at
    ``cutoff_A`` or beyond is left unassigned.

    Args:
        xyz_heavy (npt.ArrayLike): ``(N, 3)`` heavy-atom coordinates in
            A; a sequence of N points is accepted too.
        xyz_h (npt.ArrayLike): ``(M, 3)`` hydrogen coordinates in A, or a
            sequence of M points.
        cutoff_A (float): Bond distance limit, in A.

    Returns:
        tuple[np.ndarray, int]: ``(n_h, n_unassigned)``, the int8 ``(N,)``
        count per heavy atom and the number of hydrogens left unassigned
        (:func:`polnet.templates.atoms.load` logs them as a warning).

    Raises:
        ValueError: If ``xyz_heavy`` or ``xyz_h`` does not hold a multiple
            of 3 numbers.
    """
    xyz_heavy = np.asarray(xyz_heavy, dtype=np.float64).reshape(-1, 3)
    xyz_h = np.asarray(xyz_h, dtype=np.float64).reshape(-1, 3)
    n_h = np.zeros(xyz_heavy.shape[0], dtype=np.int8)
    if xyz_h.shape[0] == 0:
        return n_h, 0
    if xyz_heavy.shape[0] == 0:
        return n_h, int(xyz_h.shape[0])
    dist, idx = cKDTree(xyz_heavy).query(xyz_h, distance_upper_bound=cutoff_A)
    found = np.isfinite(dist)
    np.add.at(n_h, idx[found], 1)
    return n_h, int(np.count_nonzero(~found))
