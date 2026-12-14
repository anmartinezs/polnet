"""The minimal PDB writer that builds the engine tests' fixtures.

The package only reads PDB files (``read_pdb`` and ``read_pdb_ensemble`` of
:mod:`polnet.sample.membranes.lipid`), so this writer is test
infrastructure. It always populates the element column, so a
write-then-read round trip never exercises name inference (the inference
tests write their probe records by hand).

Coordinates are in A on both sides, and a round trip is faithful only
to the ``%8.3f`` field, ~1e-3 A.
"""

import os
from pathlib import Path

from polnet.sample.membranes.lipid import Lipid

# A coordinate field is 8 columns of "%8.3f", which spans -999.999 to
# 9999.999 A. A value outside that widens the field and shifts every column to
# its right, so the writer rejects it rather than emit a corrupt record.
_COORD_WIDTH = 8

# Fixed residue identity for a single-lipid file. ``Lipid`` carries no residue
# metadata and nothing downstream reads these
# back, but a record needs them to be a well-formed PDB line.
_RESIDUE_NAME = "LIP"
_CHAIN_ID = "A"
_RESIDUE_SEQ = 1
_OCCUPANCY = 1.0
_TEMP_FACTOR = 0.0


def _atom_name(element: str, ordinal: int) -> str:
    """Return the 4-column atom-name field for one atom.

    Names are cosmetic here -- this writer always populates the element
    column, which is the reader's preferred source, so on a round trip the
    element never comes from the name -- but a record without one is not a
    usable PDB file in a molecular viewer. They are synthesised as the element
    symbol plus a per-element running number: ``P1``, ``C1``, ``C2``, ...

    Args:
        element: Element symbol, e.g. ``"C"``.
        ordinal: 1-based running number within that element.

    Returns:
        Exactly 4 characters, columns 13-16 of the record.
    """
    name = f"{element}{ordinal}"
    # PDB convention: a one-letter element's name starts in column 14, so the
    # field carries a leading space; a two-letter element's starts in 13. Past
    # 999 atoms of one element the name does not fit and is truncated, which
    # only ever duplicates a cosmetic label.
    if len(element) == 1 and len(name) <= 3:
        return f" {name:<3s}"
    return f"{name:<4.4s}"


def write_pdb(path: str | os.PathLike[str], lipid: Lipid) -> None:
    """Write a lipid as a minimal PDB file, one ATOM record per atom.

    The element symbol is written into the element column (77-78,
    right-justified) so that the reader never has to infer it from the atom
    name. Coordinates go out as ``%8.3f`` in A, hence the ~1e-3 A round-trip
    precision noted in the module docstring.

    Args:
        path: Destination ``.pdb`` file path. Its parent directory must exist.
        lipid: The lipid to write. Any number of phosphorus atoms is accepted;
            the "exactly one P" contract is the reader's to enforce.

    Raises:
        ValueError: If a coordinate does not fit the 8-column field, i.e. is
            outside ``[-999.999, 9999.999]`` A.
    """
    lines: list[str] = []
    counts: dict[str, int] = {}

    for serial, (position, element) in enumerate(
        zip(lipid.positions, lipid.elements), start=1
    ):
        counts[element] = counts.get(element, 0) + 1

        coordinates = ""
        for axis, value in zip("xyz", position):
            field = f"{value:{_COORD_WIDTH}.3f}"
            if len(field) > _COORD_WIDTH:
                raise ValueError(
                    f"atom {serial} ({element}): {axis} = {value:g} A does "
                    f"not fit the {_COORD_WIDTH}-column PDB coordinate field "
                    f"(-999.999 to 9999.999 A)"
                )
            coordinates += field

        lines.append(
            f"ATOM  {serial:5d} {_atom_name(element, counts[element])}"
            f" {_RESIDUE_NAME:>3s} {_CHAIN_ID}{_RESIDUE_SEQ:4d}    "
            f"{coordinates}"
            f"{_OCCUPANCY:6.2f}{_TEMP_FACTOR:6.2f}"
            f"          {element:>2s}"
        )

    lines.append("END")
    Path(path).write_text("\n".join(lines) + "\n", encoding="ascii")
