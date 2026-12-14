"""Sanity checks for the ``Lipid`` structure, the PDB seam and the synthetic
lipid.

The lipid module (``lipid.py``) holds the in-memory structure and the PDB
reader; the minimal PDB writer (``tests/unit/pdb_fixtures.py``) and the
P-plus-two-tails synthetic geometry (``tests/unit/synthetic_lipid.py``) are
test helpers. The checks below cover the write-read round trip and the input
contract: the reader's contract-violation branches, and a blank element
column, which is inferred from the atom name rather than refused. The full
inference coverage lives in ``tests/unit/test_engine_read_pdb_inference.py``.

**Round-trip tolerance.** PDB coordinates are an 8-column ``%8.3f`` field, so
a write-then-read cycle is faithful only to half a unit in the last decimal
place, 5e-4 A. Positions are therefore compared with ``atol=1e-3`` and never
for exact equality -- the limit is the file format, not the code.
"""

from pathlib import Path

import numpy as np
import pytest

from polnet.sample.membranes.lipid import Lipid
from tests.unit.synthetic_lipid import make_synthetic_lipid
from polnet.sample.membranes.lipid import read_pdb
from tests.unit.pdb_fixtures import write_pdb

# The format floor is 5e-4 A; the tolerance is 1e-3 A, one ulp of the
# coordinate field.
ROUND_TRIP_ATOL_A = 1e-3

# The z-extent is exact by construction -- the last bead of each tail sits at
# z = n_tail_atoms * (body_length / n_tail_atoms) -- so the only slack needed
# is floating-point noise from that division.
Z_EXTENT_ATOL_A = 1e-9

# An atom counts as off the +z axis when its in-plane radius clears this.
OFF_AXIS_TOL_A = 1e-3


@pytest.fixture(scope="module")
def lipid() -> Lipid:
    """Return the synthetic lipid at its default geometry."""
    return make_synthetic_lipid()


# --- the synthetic geometry ----------------------------------------------


def test_phosphorus_sits_at_the_local_origin(lipid: Lipid) -> None:
    """The anchor is at (0, 0, 0), so placement can pin it to a point."""
    assert np.allclose(lipid.positions[lipid.head_index], 0.0, atol=1e-6)


def test_lipid_holds_exactly_one_phosphorus(lipid: Lipid) -> None:
    """The head contract: one P, and ``head_index`` points at it."""
    assert sum(element == "P" for element in lipid.elements) == 1
    assert lipid.elements[lipid.head_index] == "P"


def test_lipid_has_a_fork_off_the_axis(lipid: Lipid) -> None:
    """At least one atom lies off +z, so azimuthal rotation is observable.

    The whole reason for two tails: a collinear rod is
    axisymmetric, and rotating it about its own axis would change nothing
    that any later test could catch.
    """
    in_plane_radius = np.hypot(lipid.positions[:, 0], lipid.positions[:, 1])

    assert np.count_nonzero(in_plane_radius > OFF_AXIS_TOL_A) >= 1


def test_z_extent_matches_the_body_length() -> None:
    """The body spans the requested length along +z, head to tail end."""
    body_length = 19.0
    built = make_synthetic_lipid(body_length=body_length)

    extent = built.positions[:, 2].max() - built.positions[:, 2].min()

    assert extent == pytest.approx(body_length, abs=Z_EXTENT_ATOL_A)


# --- the PDB seam and the dogfooding round trip ---------------------------


def test_pdb_round_trip_preserves_the_lipid(lipid: Lipid, tmp_path) -> None:
    """Write the synthetic lipid, read it back, get the same lipid.

    Positions to within the format's ~1e-3 A, elements and the head index
    exactly.
    """
    path = tmp_path / "synthetic_lipid.pdb"

    write_pdb(path, lipid)
    reloaded = read_pdb(path)

    assert reloaded.elements == lipid.elements
    assert reloaded.head_index == lipid.head_index
    assert np.allclose(
        reloaded.positions, lipid.positions, atol=ROUND_TRIP_ATOL_A
    )


def test_reading_two_phosphorus_atoms_raises(tmp_path) -> None:
    """The reader enforces "exactly one P", the writer does not.

    Enforcement lives at the parse boundary, so a two-P file has to be built
    through the writer to be read back and rejected.
    """
    path = tmp_path / "two_phosphorus.pdb"
    two_heads = Lipid(
        positions=np.array([[0.0, 0.0, 0.0], [0.0, 0.0, 5.0]]),
        elements=("P", "P"),
        head_index=0,
    )
    write_pdb(path, two_heads)

    with pytest.raises(ValueError, match="exactly one phosphorus"):
        read_pdb(path)


# --- the reader's remaining contract branches ------------------------------


def _one_atom_record(tmp_path) -> str:
    """Return one well-formed ATOM record, written by the project's writer.

    Two of the branches below need a record that is valid everywhere except
    the single field under test. Producing it with :func:`write_pdb` rather
    than pasting an 80-column literal keeps the column layout in exactly one
    place: the test overwrites one slice and inherits every other field.
    """
    path = tmp_path / "_one_atom.pdb"
    write_pdb(
        path,
        Lipid(positions=np.zeros((1, 3)), elements=("P",), head_index=0),
    )

    return path.read_text(encoding="ascii").splitlines()[0]


def _write_records(path: Path, *records: str) -> None:
    """Write raw record lines verbatim, plus the terminating ``END``."""
    path.write_text("\n".join([*records, "END"]) + "\n", encoding="ascii")


def test_reading_zero_phosphorus_atoms_raises(tmp_path) -> None:
    """No P at all violates the head contract exactly as two do.

    Built through the writer, like the two-P case: ``head_index`` is nominal
    here -- ``Lipid`` does not require it to point at a phosphorus, and the
    written file carries no head index anyway.
    """
    path = tmp_path / "no_phosphorus.pdb"
    headless = Lipid(
        positions=np.array([[0.0, 0.0, 0.0], [0.0, 0.0, 5.0]]),
        elements=("C", "C"),
        head_index=0,
    )
    write_pdb(path, headless)

    with pytest.raises(ValueError, match=r"exactly one phosphorus.*found 0"):
        read_pdb(path)


def test_reading_a_file_with_no_atom_records_raises(tmp_path) -> None:
    """A file the parser skips end to end is an error, not an empty lipid."""
    path = tmp_path / "no_atoms.pdb"
    _write_records(
        path,
        "HEADER    NOTHING THIS PARSER READS",
        "REMARK   1 NO ATOM OR HETATM RECORD HERE",
    )

    with pytest.raises(ValueError, match="no ATOM or HETATM"):
        read_pdb(path)


def test_reading_a_blank_element_column_infers_from_the_atom_name(
    tmp_path,
) -> None:
    """Columns 77-78 blank: the reader falls back to the atom name.

    The input contract allows either a populated element column or
    inference from the name, so a blank column does not raise: the record
    written here is the writer's own phosphorus,
    whose name field is ``" P1 "``, and the element comes back as ``"P"``.
    """
    blanked = _one_atom_record(tmp_path)[:76] + "  "
    path = tmp_path / "blank_element.pdb"
    _write_records(path, blanked)

    lipid = read_pdb(path)

    assert lipid.elements == ("P",)
    assert lipid.head_index == 0


def test_reading_a_malformed_coordinate_raises(tmp_path) -> None:
    """Non-numeric text in the x field (columns 31-38) is rejected."""
    record = _one_atom_record(tmp_path)
    mangled = record[:30] + "     n/a" + record[38:]
    path = tmp_path / "bad_coordinate.pdb"
    _write_records(path, mangled)

    with pytest.raises(ValueError, match="malformed coordinate"):
        read_pdb(path)
