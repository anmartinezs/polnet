"""Reading the static conformer ensemble.

``read_pdb_ensemble`` parses a multi-MODEL PDB into one
:class:`~polnet.sample.membranes.lipid.Lipid` per MODEL, reusing the same
per-atom parsing ``read_pdb`` uses (the shared helper of ``lipid.py``), so
every model independently satisfies the input contract.

This module covers:

* the real ensemble file parses into 200 well-formed POPC conformers;
* the ensemble is genuinely diverse, not 200 identical copies;
* a file with no MODEL records degrades gracefully to a 1-tuple equal to
  ``read_pdb``'s result for that same file;
* ``read_pdb`` itself reads the two real single-model fixtures that
  ``test_engine_read_pdb_inference.py`` covers;
* model order is deterministic across repeated calls;
* ``read_pdb`` (the single-model reader) still refuses the ensemble file, by
  the one-phosphorus check, which counts 200 P;
* a model that violates the contract raises, naming the file and the 1-based
  model number.

The two real fixtures are read-only; see
``data/templates/membranes/PROVENANCE.md``. Lengths are in A.
"""

from collections import Counter
from pathlib import Path

import numpy as np
import pytest

from polnet.sample.membranes.lipid import (
    Lipid,
    read_pdb,
    read_pdb_ensemble,
)
from tests.unit.pdb_fixtures import write_pdb

DATA_DIR = (
    Path(__file__).resolve().parents[2] / "data" / "templates" / "membranes"
)
CHARMM36_PDB = DATA_DIR / "popc_charmm36_nmrlipids.pdb"
NAME_INFERENCE_PDB = DATA_DIR / "popc_name_inference.pdb"
ENSEMBLE_PDB = DATA_DIR / "popc_charmm36_ensemble.pdb"

# POPC, C42H82NO8P, hydrogens retained -- the composition every conformer,
# single-model or ensemble member, must yield.
POPC_COMPOSITION = {"C": 42, "H": 82, "N": 1, "O": 8, "P": 1}
POPC_N_ATOMS = 134
POPC_N_MODELS = 200


def _assert_is_popc(lipid: Lipid) -> None:
    """Assert a lipid is a well-formed POPC conformer, single or ensemble."""
    assert len(lipid.elements) == POPC_N_ATOMS
    assert lipid.positions.shape == (POPC_N_ATOMS, 3)
    assert dict(Counter(lipid.elements)) == POPC_COMPOSITION
    assert lipid.elements[lipid.head_index] == "P"


def test_ensemble_reads_two_hundred_conformers() -> None:
    """The committed ensemble file yields 200 well-formed POPC lipids."""
    lipids = read_pdb_ensemble(ENSEMBLE_PDB)

    assert isinstance(lipids, tuple)
    assert len(lipids) == POPC_N_MODELS
    for lipid in lipids:
        _assert_is_popc(lipid)


def test_ensemble_conformers_are_genuinely_diverse() -> None:
    """The 200 models are distinct conformers, not 200 identical copies.

    Identical rigid copies stack their terminal methyls on the same planes;
    the ensemble avoids that only if the models actually differ. Model 0 and
    model 100 are compared
    on the phosphorus-to-terminal-methyl axial distance, which is exactly the
    quantity the ensemble is meant to spread.
    """
    lipids = read_pdb_ensemble(ENSEMBLE_PDB)
    first, mid = lipids[0], lipids[100]

    # Not 200 copies at all: no atom position may agree exactly.
    assert not np.array_equal(first.positions, mid.positions)

    # The specific axial disorder the ensemble exists to supply: the P-to-
    # terminal-methyl distance (z of the last atom, a chain-end methyl,
    # relative to P) differs between conformers.
    def head_to_tail_z(lipid: Lipid) -> float:
        head_z = lipid.positions[lipid.head_index, 2]
        tail_z = lipid.positions[-1, 2]
        return float(tail_z - head_z)

    assert head_to_tail_z(first) != pytest.approx(
        head_to_tail_z(mid), abs=1e-3
    )


def test_ensemble_model_order_is_deterministic() -> None:
    """A second call over the same file returns models in the same order."""
    first_call = read_pdb_ensemble(ENSEMBLE_PDB)
    second_call = read_pdb_ensemble(ENSEMBLE_PDB)

    assert len(first_call) == len(second_call) == POPC_N_MODELS
    for a, b in zip(first_call, second_call):
        assert np.array_equal(a.positions, b.positions)
        assert a.elements == b.elements
        assert a.head_index == b.head_index


def test_no_model_records_degrades_to_a_one_tuple() -> None:
    """A plain single-model file (no MODEL/ENDMDL) yields a 1-tuple.

    The 1-tuple's lipid must equal what ``read_pdb`` returns for the exact
    same file: same atom count, elements, head_index and positions.
    """
    (ensemble_lipid,) = read_pdb_ensemble(CHARMM36_PDB)
    direct_lipid = read_pdb(CHARMM36_PDB)

    assert ensemble_lipid.elements == direct_lipid.elements
    assert ensemble_lipid.head_index == direct_lipid.head_index
    assert np.array_equal(ensemble_lipid.positions, direct_lipid.positions)


def test_read_pdb_still_reads_the_charmm36_single_model_file() -> None:
    """``read_pdb`` reads the CHARMM36 single-model file as a POPC.

    Same fixture and assertions as ``test_engine_read_pdb_inference.``
    ``test_charmm36_popc_reads_through_the_element_column``.
    """
    _assert_is_popc(read_pdb(CHARMM36_PDB))


def test_read_pdb_still_reads_the_name_inference_file() -> None:
    """``read_pdb`` reads the blank-element file through the name inference.

    Same fixture and assertions as ``test_engine_read_pdb_inference.``
    ``test_name_inference_popc_reads_through_name_inference``.
    """
    _assert_is_popc(read_pdb(NAME_INFERENCE_PDB))


INTACT_FLOOD_FILL_CUTOFF_A = 2.0


def _flood_fill_reach(
    positions: np.ndarray, cutoff: float = INTACT_FLOOD_FILL_CUTOFF_A
) -> int:
    """Count the atoms a covalent-distance flood-fill from atom 0 reaches.

    Two atoms are adjacent when their distance is <= ``cutoff`` (a covalent-
    bond proxy, ``data/templates/membranes/PROVENANCE.md``'s own criterion). A
    conformer extracted from an MD box without PBC unwrapping can have a
    fragment torn off across a periodic boundary -- displaced by a full box
    edge, tens of A, far above any covalent bond -- so its flood-fill reach
    from atom 0 falls far short of the atom count. Intact and torn are not a
    close call: intact conformers reach <= ~26 A from the phosphorus, torn ones
    >= 68 A.

    Args:
        positions: ``(M, 3)`` atom coordinates in A.
        cutoff: Covalent-adjacency distance in A.

    Returns:
        The size of the connected component containing atom 0.
    """
    n = len(positions)
    visited = np.zeros(n, dtype=bool)
    visited[0] = True
    frontier = [0]
    while frontier:
        current = positions[frontier]
        distances = np.linalg.norm(
            positions[np.newaxis, :, :] - current[:, np.newaxis, :], axis=-1
        )
        reachable = (distances <= cutoff).any(axis=0) & ~visited
        newly = np.nonzero(reachable)[0]
        if newly.size == 0:
            break
        visited[newly] = True
        frontier = newly.tolist()
    return int(visited.sum())


def test_ensemble_conformers_are_all_intact_single_molecules() -> None:
    """Every committed conformer is one connected molecule, not PBC-torn.

    Criterion used: a 2.0 A covalent-distance flood-fill from atom 0 must
    reach all 134 atoms of every one of the 200 committed conformers. This is
    the guard against the defect ST-C found: a conformer torn across
    the source MD box's periodic boundary passes the atom-count,
    composition, one-phosphorus and element-column checks unchanged -- tearing
    moves atoms without adding or removing any -- so none of those catch it.
    """
    lipids = read_pdb_ensemble(ENSEMBLE_PDB)
    assert len(lipids) == POPC_N_MODELS

    broken = [
        number
        for number, lipid in enumerate(lipids, start=1)
        if _flood_fill_reach(lipid.positions) != POPC_N_ATOMS
    ]
    assert not broken, (
        f"conformer(s) not a single connected molecule at a "
        f"{INTACT_FLOOD_FILL_CUTOFF_A} A covalent cutoff "
        f"(1-based model numbers): {broken}"
    )


def test_flood_fill_guard_catches_a_torn_conformer() -> None:
    """Negative case: the guard must fail on a deliberately torn conformer.

    A real conformer, copied, with its last atom displaced by 79.6 A -- a
    source MD box edge --
    exactly the kind of tear PBC unwrapping fixes. Proves the guard actually
    bites rather than passing on any input.
    """
    (reference,) = read_pdb_ensemble(CHARMM36_PDB)
    torn_positions = reference.positions.copy()
    torn_positions[-1, 0] += 79.6

    assert _flood_fill_reach(torn_positions) != POPC_N_ATOMS


def test_read_pdb_refuses_the_ensemble_file() -> None:
    """``read_pdb`` sees every model's atoms at once: 200 P, not 1.

    Pins that the single-model reader refuses the ensemble rather than
    silently concatenating all 200 conformers into one bogus "lipid".
    """
    with pytest.raises(ValueError, match="found 200"):
        read_pdb(ENSEMBLE_PDB)


def _write_two_model_fixture(tmp_path: Path, second_model_valid: bool) -> Path:
    """Build a tiny two-MODEL fixture: a valid model 1, a controllable model 2.

    Model 1 is always a valid two-atom lipid (one P, one C). Model 2 is the
    same two-atom shape but, when ``second_model_valid`` is ``False``, both
    atoms are carbon -- zero phosphorus, which :func:`_parse_atom_records`
    must reject.

    Args:
        tmp_path: pytest's per-test temporary directory.
        second_model_valid: Whether model 2 should itself be a valid lipid.

    Returns:
        The path of the written two-MODEL file.
    """
    template = tmp_path / "_template.pdb"
    write_pdb(
        template,
        Lipid(
            positions=np.array([[0.0, 0.0, 0.0], [0.0, 0.0, 5.0]]),
            elements=("P", "C"),
            head_index=0,
        ),
    )
    valid_head, valid_tail = template.read_text(encoding="ascii").splitlines()[
        :2
    ]

    if second_model_valid:
        second_head, second_tail = valid_head, valid_tail
    else:
        # Both atoms carbon: zero phosphorus in model 2.
        second_head = f"{valid_head[:76]} C"
        second_tail = valid_tail

    path = tmp_path / "two_model.pdb"
    path.write_text(
        "\n".join(
            [
                "MODEL        1",
                valid_head,
                valid_tail,
                "ENDMDL",
                "MODEL        2",
                second_head,
                second_tail,
                "ENDMDL",
                "END",
            ]
        )
        + "\n",
        encoding="ascii",
    )
    return path


def test_two_model_fixture_both_valid_reads_two_lipids(tmp_path) -> None:
    """Sanity check on the fixture builder: two valid models parse cleanly."""
    path = _write_two_model_fixture(tmp_path, second_model_valid=True)

    lipids = read_pdb_ensemble(path)

    assert len(lipids) == 2
    for lipid in lipids:
        assert len(lipid.elements) == 2
        assert lipid.elements[lipid.head_index] == "P"


def test_a_bad_model_raises_naming_the_file_and_model_number(tmp_path) -> None:
    """A contract-violating model raises with the file path and model number.

    Model 2 has zero phosphorus atoms; the error must identify it as model 2
    of this file, not just "some model" or a bare line number.
    """
    path = _write_two_model_fixture(tmp_path, second_model_valid=False)

    with pytest.raises(ValueError, match=r"model 2") as excinfo:
        read_pdb_ensemble(path)

    assert str(path) in str(excinfo.value)
    assert "found 0" in str(excinfo.value)
