"""Unit tests for the bonded-hydrogen table and counts."""

import gemmi
import numpy as np

from polnet.templates import load_atoms
from polnet.templates.hydrogens import (
    H_COUNT,
    n_h_by_proximity,
    n_h_by_table,
    residue_total,
)

# Neutral residue inside a chain, terminal extras not added.
EXPECTED_TOTALS = {
    "ALA": 5, "ARG": 12, "ASN": 6, "ASP": 4, "CYS": 5, "GLN": 8,
    "GLU": 6, "GLY": 3, "HIS": 7, "ILE": 11, "LEU": 11, "LYS": 12,
    "MET": 9, "MSE": 9, "PHE": 9, "PRO": 7, "SER": 5, "THR": 7,
    "TRP": 10, "TYR": 9, "VAL": 9,
    "A": 11, "C": 11, "G": 11, "U": 10,
    "DA": 11, "DC": 11, "DG": 11, "DT": 12,
}  # fmt: skip


def test_every_table_residue_has_its_known_total():
    assert {r for r, _ in H_COUNT} == set(EXPECTED_TOTALS)
    for residue, total in EXPECTED_TOTALS.items():
        assert residue_total(residue) == total, residue


def test_backbone_rules():
    assert n_h_by_table("ALA", "N") == 1
    assert n_h_by_table("PRO", "N") == 0
    assert n_h_by_table("GLY", "CA") == 2
    assert n_h_by_table("ALA", "C") == 0


def test_unknown_pairs_are_zero():
    assert n_h_by_table("GDP", "P") == 0
    assert n_h_by_table("ALA", "ZZ") == 0
    assert n_h_by_table("XXX", "CA") == 0


def test_proximity_methane_with_stray_hydrogen():
    heavy = np.zeros((1, 3))
    d = 1.09 / np.sqrt(3.0)
    h = np.array(
        [[d, d, d], [d, -d, -d], [-d, d, -d], [-d, -d, d], [3.0, 0, 0]]
    )
    counts, unassigned = n_h_by_proximity(heavy, h)
    assert counts.dtype == np.int8
    assert list(counts) == [4]
    assert unassigned == 1


def test_proximity_picks_nearest_heavy_atom():
    heavy = np.array([[0.0, 0, 0], [2.0, 0, 0]])
    counts, unassigned = n_h_by_proximity(heavy, np.array([[1.1, 0, 0]]))
    assert list(counts) == [0, 1]
    assert unassigned == 0


def test_popc_conformer_1_has_82_hydrogens_none_unassigned(registry, caplog):
    with caplog.at_level("WARNING"):
        atom_set = load_atoms(registry["popc_c001"])
    assert int(atom_set.n_h.sum()) == 82
    assert atom_set.n_h.dtype == np.int8
    assert "no heavy atom" not in caplog.text


def test_6dpv_dimer_matches_sequence_hydrogen_count(registry):
    entry = registry["6dpv_dimer"]
    atom_set = load_atoms(entry)
    structure = gemmi.read_structure(str(entry.source))
    residues = [
        res for chain in structure[0] for res in chain if res.het_flag != "H"
    ]
    by_sequence = sum(residue_total(res.name) for res in residues)
    # The deposited model lacks the side-chain atoms of MET 1 (CG,
    # CE) in both chains, THR 56 of A (OG1, CG2) and LYS 176 / 326 of
    # B (CG..NZ): 2 * 5 + 4 + 2 * 8 = 30 hydrogens ride on atoms the
    # file does not have, so the folded count is the sequence count
    # (6435) minus 30.
    assert by_sequence == 6435
    assert int(atom_set.n_h.sum()) == by_sequence - 30  # 6405
    assert atom_set.n_atoms_without_h_rule == 0
