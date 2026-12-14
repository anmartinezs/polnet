"""The lipid molecule: structure, species constants, orientation, PDB reader.

Contents: the :class:`Lipid` container (atom positions, elements and
the index of the phosphorus anchor); the POPC species constants
(:data:`DEFAULT_OFFSET_A` and the pivotal depths); :func:`head_tail_axis`,
:func:`anchor` and :func:`heavy_mask`, derived from the atoms; and the
PDB readers :func:`read_pdb` (one model) and :func:`read_pdb_ensemble`
(one :class:`Lipid` per MODEL). This module imports nothing from the
rest of the package.

All lengths are in A.
"""

from dataclasses import dataclass
import os
import re
from pathlib import Path
from typing import TYPE_CHECKING

import numpy as np

if TYPE_CHECKING:  # annotations only
    from collections.abc import Sequence

# ======================================================================
# the in-memory Lipid structure
# ======================================================================
# One structure serves both the synthetic test lipid and a real lipid read
# from a PDB, so that orientation and placement handle the two by exactly
# the same code. It is a bare container: the head-tail axis and the
# orientation are **not** stored, they are derived from these fields.
# All lengths are in A.


@dataclass(frozen=True)
class Lipid:
    """A lipid as a set of atoms plus the index of its phosphorus anchor.

    The constructor copies ``positions`` into a float64 array, makes it
    **read-only** and coerces ``elements`` to a tuple of ``str``. A lipid is a
    template that the placement instantiates many times over, so an accidental
    in-place write fails loudly instead of corrupting every later placement,
    and the caller's own array stays writable. Whether the lipid holds
    *exactly one* phosphorus is not checked here: that is the readers' input
    contract (:func:`read_pdb`).

    Attributes:
        positions (np.ndarray): ``(M, 3)`` read-only float64 atom
            coordinates in A.
        elements (tuple[str, ...]): Element symbol of each of the ``M`` atoms,
            e.g. ``("P", "C")``.
        head_index (int): Index into ``positions`` of the phosphorus atom,
            the anchor the placement pins to the surface.

    Raises:
        ValueError: If ``positions`` is not ``(M, 3)``, if ``elements``
            does not hold one symbol per atom, or if ``head_index`` is out
            of range.
    """

    positions: np.ndarray
    elements: tuple[str, ...]
    head_index: int

    def __post_init__(self) -> None:
        """Normalise and validate the fields.

        Raises:
            ValueError: If ``positions`` is not ``(M, 3)``, if ``elements``
                does not hold one symbol per atom, or if ``head_index`` is out
                of range.
        """
        # A copy, not a view: the array is frozen below and the caller's own
        # array must stay writable.
        positions = np.array(self.positions, dtype=np.float64)
        if positions.ndim != 2 or positions.shape[1] != 3:
            raise ValueError(
                f"positions must be (M, 3), got shape {positions.shape}"
            )

        elements = tuple(str(element) for element in self.elements)
        if len(elements) != positions.shape[0]:
            raise ValueError(
                f"elements must hold one symbol per atom: got "
                f"{len(elements)} for {positions.shape[0]} atoms"
            )

        head_index = int(self.head_index)
        if not 0 <= head_index < positions.shape[0]:
            raise ValueError(
                f"head_index {head_index} out of range for "
                f"{positions.shape[0]} atoms"
            )

        positions.setflags(write=False)
        object.__setattr__(self, "positions", positions)
        object.__setattr__(self, "elements", elements)
        object.__setattr__(self, "head_index", head_index)


# ======================================================================
# species properties, as plain constants
# ======================================================================
# A phospholipid species fixes a handful of numbers that the rest of the
# pipeline reads but does not own: how far its phosphorus sits from the
# bilayer's mid-surface, how much area it occupies there, and so on. They
# live here because that is what they are -- properties of the molecule, not
# of the geometry engine that places it or of the field that describes the
# membrane's shape. This module imports nothing from the rest of the
# package, so any module can read them without an import cycle. Every
# number here cites its source. All lengths are in A.

# Mid-plane to phosphorus, in A, verified for POPC: the monolayer offset is
# half the phosphate-to-phosphate distance D_PP = 39.1 +/- 0.8 A (Kucerka,
# Nieh & Katsaras 2011), i.e. 19.55 A. It travels as a tunable default
# argument, not as a constant baked into the geometry, because it is a
# property of the species: another lipid sets it differently. It need not
# coincide with the synthetic test lipid's body length (19.0 A):
# one describes a molecule, this one describes a membrane. What closes
# the bilayer is the tails meeting at the mid-plane, i.e. offset ~ the
# lipid's axial reach, which for the canonical POPC conformer is 19.66 A.
#: Default monolayer offset, mid-plane to phosphorus, in A (POPC).
DEFAULT_OFFSET_A = 19.55

# --- The pivotal (neutral) plane ------------------------------------------
# Mean distance along the head -> tail axis from the phosphorus to the
# glycerol backbone carbons C1, C2, C3 of the CHARMM36 POPC, in A.
# **Measured from this project's own committed ensemble**
# (``data/templates/membranes/popc_charmm36_ensemble.pdb``, 200 conformers x
# 134 atoms),
# not taken from the literature: 2.619 +/- 0.728 A (sd over conformers, range
# -0.586 to 3.714). The projection is onto the axis
# :func:`~polnet.sample.membranes.lipid.head_tail_axis` returns, which is the
# axis placement aligns onto the surface normal, so the number is the depth the
# glycerol really acquires once the lipid is placed. Per-atom means are C1
# 1.723, C2 2.736, C3 3.396 A.
P_TO_GLYCEROL_A = 2.619

# The same measurement for the two ester carbonyl carbons C21 (sn-2) and C31
# (sn-1): 4.417 +/- 0.804 A. Reported beside the glycerol figure because the
# pivotal plane of a PC bilayer is quoted in the literature as lying "at the
# glycerol backbone", a region that spans both, and the two ends of that
# region bracket the experimental value. This is the end of the bracket
# the project **adopts** -- see ``PIVOTAL_DEPTH_A`` below.
P_TO_CARBONYL_A = 4.417

# --- The two ends of the bracket, as depths -------------------------------
# Depth of the pivotal (neutral) plane below the bilayer mid-surface is
# ``DEFAULT_OFFSET_A - d(P -> group)``; both ends of the bracket are named
# here so the adopted value below is a choice between two visible numbers
# rather than one inlined subtraction.

# Glycerol-backbone end: 16.931 A. **Not the adopted value**: it lies
# 1.9 A outside the 12-15 A band the literature quotes for PC.
#: Pivotal depth at the glycerol-backbone end, in A (not the adopted one).
PIVOTAL_DEPTH_GLYCEROL_A = DEFAULT_OFFSET_A - P_TO_GLYCEROL_A

# Carbonyl/ester end: 15.133 A. The adopted depth; see ``PIVOTAL_DEPTH_A``.
#: Pivotal depth at the carbonyl/ester end, in A (the adopted one).
PIVOTAL_DEPTH_CARBONYL_A = DEFAULT_OFFSET_A - P_TO_CARBONYL_A

# **The adopted pivotal depth**, in A: the surface at which the area per lipid
# of a monolayer is invariant under bending, and therefore the surface at
# which a real membrane sets its leaflet number asymmetry.
#
# It is the **carbonyl** end of the bracket, on a structural argument and not
# on how the density comes out. The pivotal (neutral) plane is an *elastic*
# surface: it is determined experimentally by bending-modulus and
# area-compressibility fits (Kozlov, Rand), not from atom positions, and those
# fits place it close to the glycerol backbone but **slightly within the
# hydrocarbon region** -- which is the carbonyl / ester zone, a touch deeper
# than the glycerol carbons. The carbonyl-based depth is therefore the more
# faithful estimate of what the pivotal plane physically is. That it also
# lands inside the 12-15 A literature band, and leaves the smaller residual
# leaflet asymmetry when the two depths are compared (1.04-1.09 against
# 1.08-1.20 for the glycerol depth), is corroboration and not the reason.
#
# Measured and derived on the committed ensemble; the default sampling
# depth of the lipid path (``MB_LIPID_DEPTH_A``).
# ``PIVOTAL_DEPTH_GLYCEROL_A`` above keeps the bracket visible in the
# code; it is **not** the adopted value.
#: The adopted pivotal depth in A, measured from the mid-plane.
PIVOTAL_DEPTH_A = PIVOTAL_DEPTH_CARBONYL_A


# ======================================================================
# orientation: the head-tail axis and the phosphorus anchor
# ======================================================================
# Neither quantity is stored on :class:`Lipid`. Both are derived here from
# the atoms, so the synthetic test lipid and a real phospholipid read from a
# PDB are oriented by exactly the same code -- the whole reason the
# structure stays a bare container. This section answers only *where the
# lipid points* and *which point pins it to the surface*; the azimuthal
# spin and the placement are in ``placement``. Positions in A; the
# axis is dimensionless.

# A bare ``Lipid`` carries no bond topology, so
# "the tail ends" has to be operationalised geometrically: the non-head atoms
# at least 0.9 of the largest distance from the P (the "decile rule" of
# :func:`head_tail_axis`). On the synthetic lipid this picks
# the last bead of each of the two tails -- (+/-2, 0, 19), at 19.11 A -- and
# nothing else, the next bead in being 14.39 A out, below the 17.19 A cut.
# Those numbers describe the **synthetic** geometry only; what the rule selects
# on a real phospholipid is conformer-dependent and is discussed in
# :func:`head_tail_axis`.
#: Fraction of the largest P distance from which an atom is a tail end.
TAIL_END_FRACTION = 0.9

# Below this the head -> tail vector has no direction left to normalise: the
# tail ends have collapsed onto the P. In A, like everything it compares
# against.
_MIN_AXIS_NORM_A = 1e-9


def head_tail_axis(lipid: Lipid) -> np.ndarray:
    """Return the unit vector from the phosphorus head toward the tail ends.

    The axis is ``centroid(tail ends) - P``, normalised. The tail ends are the
    non-head atoms whose distance to the P is at least
    :data:`TAIL_END_FRACTION` of the largest such distance (the decile rule).
    On the canonical POPC the rule sits **2.26 degrees** from the chemical
    head -> tail axis, against **10.93 degrees** for a PCA of the atom cloud,
    which is poorly conditioned on the contrast conformer
    (lambda1/lambda2 = 1.73). A bent chain's true terminus can fall below the
    cut and be dropped (``C218`` does on the CHARMM36 POPC), so the axis is
    the centroid of the extremes selected, not of the two chemical chain
    ends. The angular errors of both methods, ~2-11 degrees, foreshorten the
    axial reach by cos(theta), 0.01 to 0.35 A against a 10 A voxel.

    Args:
        lipid (Lipid): The lipid to orient. Only ``positions`` and
            ``head_index`` are read; the lipid is not modified.

    Returns:
        np.ndarray: ``(3,)`` float64 unit vector, head -> tails, in a
        fresh array.

    Raises:
        ValueError: If the lipid holds no atom besides the head, or if its
            tail ends coincide with the phosphorus, which leaves the
            head -> tail vector with no direction.
    """
    positions = lipid.positions
    head = positions[lipid.head_index]
    body = np.delete(positions, lipid.head_index, axis=0)
    if body.shape[0] == 0:
        raise ValueError(
            "cannot compute a head-tail axis: the lipid holds no atom "
            "besides its head"
        )

    distances = np.linalg.norm(body - head, axis=1)
    # The decile rule, and deliberately not a PCA of the atom cloud with
    # the sign fixed by the P: a near-degenerate principal direction can
    # swing substantially under a small coordinate change, and the rule
    # is the more hydrogen-stable of the two. Neither method's error is
    # material to the density signature; robustness decides between them.
    tail_ends = body[distances >= TAIL_END_FRACTION * distances.max()]

    axis = tail_ends.mean(axis=0) - head
    norm = float(np.linalg.norm(axis))
    if norm < _MIN_AXIS_NORM_A:
        raise ValueError(
            f"cannot compute a head-tail axis: the tail ends coincide with "
            f"the phosphorus (|axis| = {norm:.3e} A, below the "
            f"{_MIN_AXIS_NORM_A:.0e} A floor)"
        )

    return axis / norm


def anchor(lipid: Lipid) -> np.ndarray:
    """Return the anchor point: a copy of the phosphorus position.

    The point the placement pins to the sampled insertion point on
    the surface.

    Args:
        lipid (Lipid): The lipid whose anchor is wanted.

    Returns:
        np.ndarray: ``(3,)`` float64 position in A, in a fresh, writable array
        that shares no memory with the lipid.
    """
    # A detached copy: ``positions`` is frozen read-only, and a view into
    # it would hand the caller an array it cannot write to.
    return lipid.positions[lipid.head_index].copy()


def heavy_mask(elements: "Sequence[str]") -> np.ndarray:
    """Which atoms are not hydrogens.

    The atoms the template registry keeps and the render poses (it drops the
    hydrogens): what the packing and the band envelope measure on.

    Args:
        elements (Sequence[str]): The element symbols, one per
            atom (``Lipid.elements``).

    Returns:
        np.ndarray: ``(M,)`` bool, True for the non-hydrogen atoms.
    """
    return np.array([element != "H" for element in elements], dtype=bool)


# ======================================================================
# a minimal in-house PDB reader
# ======================================================================
# No external PDB library: the project owns this seam so that the synthetic
# test lipid and a real phospholipid traverse literally the same code path,
# and so that the input contract (exactly one phosphorus, an element per
# atom) is exercised rather than merely declared.
#
# Only what the placement needs is handled: ATOM/HETATM records, the three
# coordinate fields, the element column and -- when that column is blank --
# the atom name it is inferred from. Everything else in a PDB file --
# headers, connectivity, anisotropic B-factors -- is ignored. ``read_pdb``
# reads a single model (a MODEL/ENDMDL structure is not special-cased, so on a
# multi-MODEL file it sees every model's atoms at once and almost always fails
# the exactly-one-phosphorus check); ``read_pdb_ensemble`` is the multi-MODEL
# counterpart, returning one :class:`Lipid` per MODEL. Coordinates are in
# A, as the PDB standard stores them, so this boundary is crossed without a
# length conversion.
#
# **Precision.** Coordinates occupy an 8-column ``%8.3f`` field, so a
# write-then-read round trip is faithful only to ~1e-3 A. Compare positions
# with ``np.allclose(..., atol=1e-3)``, never for exact equality. The matching
# writer, used only to build test fixtures, lives with the tests
# (``tests/unit/pdb_fixtures.py``).

# The PDB v3.3 ATOM/HETATM record is 80 fixed-width columns. Only the fields
# below are read; they are given as 0-based Python slices, with the 1-based
# column numbers of the standard in the comments.
_COL_RECORD = slice(0, 6)  # columns 1-6, record name
_COL_NAME = slice(12, 16)  # columns 13-16, atom name
_COL_X = slice(30, 38)  # columns 31-38
_COL_Y = slice(38, 46)  # columns 39-46
_COL_Z = slice(46, 54)  # columns 47-54
_COL_ELEMENT = slice(76, 78)  # columns 77-78, right-justified symbol

_RECORD_NAMES = frozenset({"ATOM", "HETATM"})

# MODEL/ENDMDL bracket one conformer's ATOM/HETATM records in a multi-MODEL
# file (``read_pdb_ensemble``). Matched on the same six-column record-name
# slice as ATOM/HETATM/TER, so a short line (e.g. ``"TER"``) slices safely.
_MODEL_RECORD = "MODEL"
_ENDMDL_RECORD = "ENDMDL"

# Element inference from the atom name, the fallback used only when the
# element column is blank. Leading digits are stripped first: a 4-character
# name leaves no room for the PDB's leading element column, so writers
# rotate it -- Slipids POPC carries ``1H10`` and ``0C21``. The first
# alphabetic character that survives is the symbol. The stdlib-only
# extraction script that built the ensemble (``PROVENANCE.md`` beside it)
# carries the same rule. The rule is defined for **single-letter** elements
# only: ``CL`` would infer ``C``, which is why anything beyond H/C/N/O/P must
# carry a populated element column.
_ELEMENT_FROM_NAME = re.compile(r"^\d*([A-Za-z])")


def _parse_atom_records(
    lines: list[str],
    path: str | os.PathLike[str],
    model: int | None = None,
) -> Lipid:
    """Parse one model's worth of ATOM/HETATM lines into a :class:`Lipid`.

    This is the shared core of :func:`read_pdb` and :func:`read_pdb_ensemble`:
    coordinate parsing, the element-column-or-name-inference rule, and the
    exactly-one-phosphorus check all happen here exactly once, so the two
    entry points enforce the same
    contract on every model, single or ensemble.

    Args:
        lines (list[str]): The candidate record lines for one model -- the
            whole file's lines for a single-model read, or the lines between
            one MODEL/ENDMDL pair for an ensemble member. Non-ATOM/HETATM lines
            are skipped, so the caller need not pre-filter.
        path (str | os.PathLike[str]): Source file path, used only to label
            error messages.
        model (int | None): 1-based MODEL number, for an ensemble member;
            ``None`` for a single-model file. Included in error messages when
            given, in the style of the plain ``path: line N: ...`` messages
            below.

    Returns:
        Lipid: The lipid, with atoms in line order and ``head_index`` at
        the phosphorus.

    Raises:
        ValueError: If a record has malformed coordinates, or an element
            column that is empty and an atom name no element can be inferred
            from, if no ATOM/HETATM record is found, or if the model does not
            hold exactly one phosphorus atom.
    """
    label = f"{path}" if model is None else f"{path}: model {model}"

    positions: list[list[float]] = []
    elements: list[str] = []

    for number, line in enumerate(lines, start=1):
        if line[_COL_RECORD].strip() not in _RECORD_NAMES:
            continue

        try:
            position = [
                float(line[column]) for column in (_COL_X, _COL_Y, _COL_Z)
            ]
        except ValueError as error:
            raise ValueError(
                f"{label}: line {number}: malformed coordinate columns "
                f"(31-54): {error}"
            ) from error

        element = line[_COL_ELEMENT].strip()
        if not element:
            # The name fallback. The column stays the preferred source; only
            # a blank one reaches here.
            name = line[_COL_NAME].strip()
            match = _ELEMENT_FROM_NAME.match(name)
            if match is None:
                raise ValueError(
                    f"{label}: line {number}: empty element column (77-78) "
                    f"and no element can be inferred from the atom name "
                    f"(13-16) {name!r}"
                )
            element = match.group(1).upper()

        positions.append(position)
        elements.append(element)

    if not positions:
        raise ValueError(f"{label}: no ATOM or HETATM records found")

    phosphorus = [i for i, element in enumerate(elements) if element == "P"]
    if len(phosphorus) != 1:
        raise ValueError(
            f"{label}: expected exactly one phosphorus atom, found "
            f"{len(phosphorus)}"
        )

    return Lipid(
        positions=np.asarray(positions, dtype=np.float64),
        elements=tuple(elements),
        head_index=phosphorus[0],
    )


def read_pdb(path: str | os.PathLike[str]) -> Lipid:
    """Read a single-model PDB file into a :class:`Lipid`.

    Coordinates are taken as A (the PDB standard guarantees it), every
    atom must yield an element symbol, and the file must hold **exactly one**
    phosphorus atom, which becomes ``head_index``. The element column (77-78)
    is used whenever it is populated. Only when it is blank is the element
    inferred from the atom name (13-16): the leading digits are stripped
    (Slipids POPC writes ``1H10`` for a hydrogen) and the first alphabetic
    character, uppercased, is the symbol. That inference is defined for
    **single-letter** elements only (``CL`` would infer ``C``), so an input
    carrying any element beyond H/C/N/O/P must populate the element column.

    Every ATOM/HETATM line of the file is taken as one model, so a multi-MODEL
    file almost always fails the phosphorus check (each further model
    contributes another P). Use :func:`read_pdb_ensemble` for those.

    Args:
        path (str | os.PathLike[str]): Path to the ``.pdb`` file.

    Returns:
        Lipid: The lipid, with atoms in file order and ``head_index``
        at the phosphorus.

    Raises:
        ValueError: If a record has malformed coordinates, or an element
            column that is empty and an atom name no element can be inferred
            from, if the file holds no ATOM/HETATM record, or if it does not
            hold exactly one phosphorus atom.
    """
    # PDB is an ASCII fixed-column format. Decoding as ASCII with replacement
    # keeps one character per byte, so a stray byte in a record this parser
    # ignores cannot shift the columns of the records it does read.
    text = Path(path).read_text(encoding="ascii", errors="replace")
    return _parse_atom_records(text.splitlines(), path)


def read_pdb_ensemble(
    path: str | os.PathLike[str],
) -> tuple[Lipid, ...]:
    """Read a multi-MODEL PDB into one :class:`Lipid` per MODEL.

    A conformer ensemble is a single PDB file with one MODEL/ENDMDL block per
    conformer (``data/templates/membranes/popc_charmm36_ensemble.pdb``). Every
    model must satisfy the input contract of :func:`read_pdb` on its own
    (exactly one P, an element per atom). A file with **no** MODEL record is
    read as a single model.

    Args:
        path (str | os.PathLike[str]): Path to the ``.pdb`` file.

    Returns:
        tuple[Lipid, ...]: One lipid per MODEL, in file order. For a file with
        no MODEL record, a 1-tuple equal to what :func:`read_pdb` returns.

    Raises:
        ValueError: As :func:`read_pdb`, for the first model that fails to
            parse, naming the file and the 1-based model number (or for the
            whole file, when it has no MODEL record).
    """
    text = Path(path).read_text(encoding="ascii", errors="replace")
    lines = text.splitlines()

    models: list[list[str]] = []
    current: list[str] | None = None
    for line in lines:
        record = line[_COL_RECORD].strip()
        if record == _MODEL_RECORD:
            current = []
        elif record == _ENDMDL_RECORD:
            if current is not None:
                models.append(current)
                current = None
        elif current is not None:
            current.append(line)

    if not models:
        return (_parse_atom_records(lines, path),)

    return tuple(
        _parse_atom_records(model_lines, path, model=number)
        for number, model_lines in enumerate(models, start=1)
    )
