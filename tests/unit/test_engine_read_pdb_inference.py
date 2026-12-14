"""Element inference from the atom name, and the two POPC fixtures.

The input contract of ``polnet.sample.membranes.lipid.read_pdb`` accepts
either a populated element column or an element inferrable from the atom
name. This module covers both branches end to end:

* the canonical CHARMM36 POPC reads through the **column** path, atom
  for atom;
* the name-inference fixture, the same molecule with the element column
  blank on all 134 records and 17 atom names written digit-first, reads
  through the **name** path and yields the same composition;
* the rule agrees with a populated column on every atom of a real file, the
  ground truth;
* the rule itself: leading digits stripped, the column preferred over the
  name, and a name with no letter refused rather than defaulted.

The two files are read-only fixtures committed under
``data/templates/membranes/``; see ``data/templates/membranes/PROVENANCE.md``.
Lengths are in A.
"""

from collections import Counter
from pathlib import Path

import numpy as np
import pytest

from polnet.sample.membranes.lipid import Lipid, read_pdb
from tests.unit.pdb_fixtures import write_pdb

DATA_DIR = (
    Path(__file__).resolve().parents[2] / "data" / "templates" / "membranes"
)
CHARMM36_PDB = DATA_DIR / "popc_charmm36_nmrlipids.pdb"
NAME_INFERENCE_PDB = DATA_DIR / "popc_name_inference.pdb"

# POPC, C42H82NO8P, hydrogens retained: the composition both files must yield,
# whichever path their elements arrive by.
POPC_COMPOSITION = {"C": 42, "H": 82, "N": 1, "O": 8, "P": 1}
POPC_N_ATOMS = 134

# The phosphorus is the 20th atom of both files, hence index 19. It is the
# anchor placement pins to the surface.
POPC_HEAD_INDEX = 19

# An unpopulated element column: the two blanks that occupy columns 77-78 of a
# record whose writer left the symbol out.
_BLANK_ELEMENT = "  "


def _assert_is_popc(lipid: Lipid) -> None:
    """Assert a lipid is the POPC of both fixtures, however it was parsed."""
    assert len(lipid.elements) == POPC_N_ATOMS
    assert lipid.positions.shape == (POPC_N_ATOMS, 3)
    assert dict(Counter(lipid.elements)) == POPC_COMPOSITION
    assert lipid.head_index == POPC_HEAD_INDEX
    assert lipid.elements[lipid.head_index] == "P"


def test_charmm36_popc_reads_through_the_element_column() -> None:
    """The canonical structure, whose element column is populated.

    The preferred branch: the column is read as is, and the composition is
    the POPC one atom for atom.
    """
    _assert_is_popc(read_pdb(CHARMM36_PDB))


def test_name_inference_popc_reads_through_name_inference() -> None:
    """The constructed fixture, whose element column is blank throughout.

    It satisfies the input contract by the name-inference alternative, and
    17 of its names are written digit-first (``0C21``, ``1H10``), so it
    also exercises the leading-digit tolerance on a whole molecule.
    """
    _assert_is_popc(read_pdb(NAME_INFERENCE_PDB))


def test_inference_reproduces_a_populated_element_column(tmp_path) -> None:
    """Ground truth: the rule agrees with the column on all 134 CHARMM36 atoms.

    The file is copied with columns 77-78 blanked, which forces every record
    down the inference path, and the two element tuples are compared. Any
    disagreement is a misinference on a real atom name.
    """
    blanked = tmp_path / "popc_charmm36_no_element_column.pdb"
    blanked.write_text(
        "\n".join(
            (
                line[:76] + _BLANK_ELEMENT
                if line[:6].strip() in {"ATOM", "HETATM"}
                else line
            )
            for line in CHARMM36_PDB.read_text(encoding="ascii").splitlines()
        )
        + "\n",
        encoding="ascii",
    )

    from_column = read_pdb(CHARMM36_PDB)
    from_name = read_pdb(blanked)

    assert from_name.elements == from_column.elements
    assert len(from_name.elements) == POPC_N_ATOMS
    assert from_name.head_index == from_column.head_index


def _probe_record(
    tmp_path,
    name: str,
    element: str = _BLANK_ELEMENT,
    anchor: str = "P",
) -> Path:
    """Write a two-atom PDB whose second record the caller controls.

    The first record is the anchor, written normally with its element column
    populated; the second is the probe, its name field (13-16) and element
    column (77-78) overwritten in place. Building both through
    :func:`write_pdb` rather than from an 80-column literal keeps the column
    layout in exactly one place.

    Args:
        tmp_path: pytest's per-test temporary directory.
        name: The probe's atom-name field, padded or truncated to 4 columns.
        element: The probe's element column, blank by default so that the
            reader has to infer.
        anchor: The first record's element. It is the phosphorus that carries
            the file past the "exactly one P" check -- unless the
            probe is itself a P, in which case the caller passes a ``"C"``
            anchor so that the file still holds exactly one.

    Returns:
        The path of the written file.
    """
    template = tmp_path / "_template.pdb"
    write_pdb(
        template,
        Lipid(
            positions=np.array([[0.0, 0.0, 0.0], [0.0, 0.0, 5.0]]),
            elements=(anchor, "C"),
            head_index=0,
        ),
    )
    head, probe = template.read_text(encoding="ascii").splitlines()[:2]
    probe = f"{probe[:12]}{name:<4.4s}{probe[16:76]}{element:>2s}"

    path = tmp_path / "probe.pdb"
    path.write_text("\n".join([head, probe, "END"]) + "\n", encoding="ascii")
    return path


@pytest.mark.parametrize(
    ("name", "expected"),
    [
        ("6C31", "C"),  # rotated 4-character name, one leading digit
        ("1H10", "H"),  # ditto, the case 17 fixture records are in
        ("P", "P"),  # bare symbol
        ("N", "N"),  # left-justified single letter
        ("o13", "O"),  # lower case is uppercased, never passed through
    ],
)
def test_element_inferred_from_the_atom_name(
    tmp_path, name: str, expected: str
) -> None:
    """Leading digits go; the first letter, uppercased, is the symbol."""
    # A P probe needs a non-P anchor, or the file would hold two phosphorus
    # atoms and be rejected before the inference could be read off.
    anchor = "C" if expected == "P" else "P"
    lipid = read_pdb(_probe_record(tmp_path, name, anchor=anchor))

    assert lipid.elements[1] == expected


def test_a_name_with_no_letter_raises(tmp_path) -> None:
    """No alphabetic character: refused, never defaulted to some element.

    A substituted default would surface only as a subtly wrong density.
    """
    path = _probe_record(tmp_path, "1234")

    with pytest.raises(ValueError, match="no element can be inferred"):
        read_pdb(path)


def test_a_populated_element_column_beats_the_atom_name(tmp_path) -> None:
    """The column is the preferred source; the name is only the fallback.

    The probe's name says carbon and its element column says nitrogen. The
    column wins, which is what makes the name inference a pure fallback
    rather than a parsing policy of its own.
    """
    lipid = read_pdb(_probe_record(tmp_path, "C31", element="N"))

    assert lipid.elements[1] == "N"
