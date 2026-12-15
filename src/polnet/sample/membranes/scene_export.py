"""Scene export: one CSV row per lipid plus a JSON sidecar.

:func:`write_scene` writes a placement as a CSV -- per lipid the
phosphorus position, a unit quaternion and the 1-based MODEL number of
its conformer -- and a JSON sidecar that states the units, the
quaternion convention (scalar-first by default, an active rotation),
the ensemble file and the reconstruction formula, so that the pair and
the ensemble PDB rebuild every lipid. The pipeline does not call it
(its scene is the motif table, ``motifs/table.py``); the round trip is
pinned by ``tests/unit/test_engine_scene_export.py``.

Write-only: nothing here reads a file, and the placement records are
read by attribute (``anchor``, ``rotation``, ``conformer_index``), so
the module imports nothing from the package at run time.

All lengths are in A.
"""

from __future__ import annotations

import json
import os
from collections.abc import Sequence
from pathlib import Path
from typing import TYPE_CHECKING, Any

import numpy as np
from scipy.spatial.transform import Rotation

if TYPE_CHECKING:  # pragma: no cover - annotations only, never at run time
    from .placement import BilayerPlacement, PlacedLipid

# Bumped when the CSV columns, the sidecar's fields or the reconstruction
# formula change in a way a consumer would have to notice.
SCENE_FORMAT_VERSION = 1

#: The CSV columns, in order; ``ref`` is the only integer.
SCENE_COLUMNS = ("X", "Y", "Z", "q1", "q2", "q3", "q4", "ref")

#: ``q1..q4 = [x, y, z, w]``, scipy's own order (``Rotation.as_quat()``).
SCALAR_LAST = "xyzw"

#: ``q1..q4 = [w, x, y, z]``, the scalar component first.
SCALAR_FIRST = "wxyz"

#: What :func:`write_scene` uses unless told otherwise. Scalar-first, because
#: that is polnet's convention (the motif table's ``q1..q4``).
#: It costs a consumer on scipy one reordering -- ``Rotation.from_quat`` wants
#: scalar-last -- which the sidecar's ``to_matrix`` field spells out; matching
#: the consumer matters more than matching the library. :data:`SCALAR_LAST`
#: stays available and tested.
DEFAULT_QUATERNION_CONVENTION = SCALAR_FIRST

_CONVENTION_LABELS = {
    SCALAR_LAST: "scalar-last [x, y, z, w]",
    SCALAR_FIRST: "scalar-first [w, x, y, z]",
}

_CONVENTION_COMPONENTS = {
    SCALAR_LAST: ("x", "y", "z", "w"),
    SCALAR_FIRST: ("w", "x", "y", "z"),
}

#: The identity a consumer must apply, verbatim from
#: :class:`~polnet.sample.membranes.placement.PlacedLipid`'s own contract.
RECONSTRUCTION_FORMULA = (
    "placed_positions = anchor + (template_positions - template_P) @ R.T"
)

_COMMENT = "#"


def _records(
    placement: BilayerPlacement | Sequence[PlacedLipid],
) -> list[PlacedLipid]:
    """Flatten the accepted inputs into one list of placed lipids.

    A :class:`~polnet.sample.membranes.placement.BilayerPlacement` is
    recognised by carrying both leaflets, and is flattened outer-then-inner --
    the order the Z sort then discards, and which therefore only decides how
    ties in Z are broken. Anything else is taken as an already-flattened
    sequence of records, which is what makes a single leaflet, a slice of one,
    or a list assembled by hand equally valid input.

    Duck-typed on purpose: this module carries no runtime domain import
    (module docstring).
    """
    outer = getattr(placement, "outer", None)
    inner = getattr(placement, "inner", None)
    if outer is not None and inner is not None:
        return [*outer, *inner]
    return list(placement)


def _quaternions(rotations: np.ndarray, convention: str) -> np.ndarray:
    """Convert a stack of rotation matrices to unit quaternions.

    ``canonical=True`` fixes the sign of the scalar component to be
    non-negative. ``q`` and ``-q`` are the same rotation, so this changes no
    geometry; it makes the written bytes a function of the rotation alone,
    which is what lets the scene file be compared byte for byte across runs.

    Args:
        rotations (np.ndarray): ``(N, 3, 3)`` rotation matrices.
        convention (str): :data:`SCALAR_LAST` or :data:`SCALAR_FIRST`.

    Returns:
        np.ndarray: ``(N, 4)`` unit quaternions in the requested component
        order.
    """
    quaternions = Rotation.from_matrix(rotations).as_quat(canonical=True)
    quaternions = np.atleast_2d(quaternions).reshape(-1, 4)
    if convention == SCALAR_FIRST:
        # [x, y, z, w] -> [w, x, y, z].
        return np.roll(quaternions, 1, axis=1)
    return quaternions


def _number(value: float) -> str:
    """Format a float at shortest round-trip precision.

    ``repr`` of a Python float is the shortest decimal string that parses back
    to the *same* float64, so the CSV loses nothing at all and the round-trip
    tolerance is floating-point noise rather than a formatting budget. The
    ``float()`` call is not decoration: ``repr`` of a ``np.float64`` renders as
    ``np.float64(1.5)`` under NumPy 2, which no CSV reader would accept.
    """
    return repr(float(value))


def _header_lines(
    aux_name: str,
    ensemble_path: str,
    convention: str,
    n_rows: int,
) -> list[str]:
    """Build the ``#`` comment block that opens the CSV.

    Deliberately redundant with the sidecar: the sidecar is the normative
    description, but a person who opens the CSV in an editor should not be able
    to misread the columns, and that person is the likeliest first consumer.
    """
    return [
        f"{_COMMENT} polnet lipid scene v{SCENE_FORMAT_VERSION} "
        f"({n_rows} lipids)",
        f"{_COMMENT} units: angstrom. X,Y,Z = the lipid's phosphorus position "
        f"(the anchor). Rows sorted by ascending Z.",
        f"{_COMMENT} q1..q4 = unit quaternion, "
        f"{_CONVENTION_LABELS[convention]}, active rotation of the conformer "
        "about its phosphorus, canonical (w >= 0).",
        f"{_COMMENT} ref = 1-based MODEL number in {ensemble_path} "
        f"(ref = conformer_index + 1).",
        f"{_COMMENT} rebuild: {RECONSTRUCTION_FORMULA}, "
        f"R = the matrix of q1..q4, template_P = that MODEL's phosphorus.",
        f"{_COMMENT} full description: {aux_name}. Readers must skip "
        f"'{_COMMENT}' lines (e.g. pandas.read_csv(..., "
        f"comment='{_COMMENT}')).",
    ]


def _aux_document(
    csv_name: str,
    ensemble_path: str,
    convention: str,
    n_conformers: int | None,
    refs: np.ndarray,
    placement: BilayerPlacement | Sequence[PlacedLipid],
) -> dict[str, Any]:
    """Build the sidecar: everything the CSV's eight columns do not say.

    Args:
        csv_name (str): File name of the CSV this describes.
        ensemble_path (str): Path to the ensemble PDB, as the caller spelled
            it.
        convention (str): The quaternion convention actually written.
        n_conformers (int | None): The ensemble's size when the caller declared
            it, else ``None`` -- in which case the largest ``ref`` in the scene
            is recorded instead and flagged as observed, never as declared.
        refs (np.ndarray): The ``ref`` column, for the range actually used.
        placement (BilayerPlacement | Sequence[PlacedLipid]): The input, read
            for the bilayer metadata when it is one.

    Returns:
        dict[str, Any]: The sidecar as a JSON-serialisable mapping.
    """
    components = _CONVENTION_COMPONENTS[convention]
    declared = n_conformers is not None
    if declared:
        ensemble_size: int | None = int(n_conformers)
    else:
        ensemble_size = int(refs.max()) if refs.size else None

    document: dict[str, Any] = {
        "format": "polnet-lipid-scene",
        "version": SCENE_FORMAT_VERSION,
        "provisional": True,
        "provisional_note": (
            "The CSV column set, the quaternion convention and the two-file "
            "layout of this export are provisional and may change with "
            "'version'; polnet's own scene record is the motif table. This "
            "sidecar is the normative description of what was actually "
            "written."
        ),
        "units": {
            "length": "angstrom",
            "rotation": "unit quaternion, dimensionless",
        },
        "csv": {
            "file": csv_name,
            "columns": list(SCENE_COLUMNS),
            "comment_prefix": _COMMENT,
            "row_order": "ascending Z of the anchor",
            "n_rows": int(refs.size),
            "numeric_format": (
                "shortest round-trip decimal of the IEEE-754 float64 "
                "(Python repr); float() recovers the written value exactly. "
                "'ref' is a decimal integer."
            ),
        },
        "anchor": {
            "columns": ["X", "Y", "Z"],
            "meaning": (
                "scene position in angstrom of this lipid's phosphorus atom, "
                "which is the point the conformer was rotated about and "
                "pinned to its leaflet"
            ),
        },
        "quaternion": {
            "columns": ["q1", "q2", "q3", "q4"],
            "convention": _CONVENTION_LABELS[convention],
            "component_order": list(components),
            "norm": "unit",
            "canonical": (
                "the sign is chosen so that the scalar component w >= 0; q "
                "and -q encode the same rotation"
            ),
            "sense": (
                "active rotation: it takes conformer coordinates into scene "
                "coordinates, and must be applied as given, not inverted or "
                "transposed"
            ),
            "to_matrix": (
                "R = scipy.spatial.transform.Rotation.from_quat("
                + (
                    "[q1, q2, q3, q4]"
                    if convention == SCALAR_LAST
                    else "[q2, q3, q4, q1]"
                )
                + ").as_matrix() -- scipy's from_quat expects scalar-last "
                "[x, y, z, w]"
            ),
        },
        "ensemble": {
            "path": ensemble_path,
            "n_conformers": ensemble_size,
            "n_conformers_source": "declared" if declared else "observed",
            "ref_mapping": (
                "ref = MODEL = conformer_index + 1: the 1-based MODEL number "
                "of the conformer in the ensemble PDB, so ref points directly "
                "at a MODEL/ENDMDL block of that file"
            ),
            "ref_min": int(refs.min()) if refs.size else None,
            "ref_max": int(refs.max()) if refs.size else None,
            "template": (
                "that MODEL's ATOM/HETATM records, in file order and "
                "unmodified; atom order and element symbols come from the PDB"
            ),
            "template_P": (
                "the single phosphorus atom of that MODEL, which is the "
                "origin of the rotation"
            ),
        },
        "reconstruction": {
            "formula": RECONSTRUCTION_FORMULA,
            "per_atom": "placed_i = anchor + R @ (template_i - template_P)",
            "steps": [
                "read the row's ref and load MODEL ref of the ensemble PDB as "
                "'template' (an (M, 3) array in angstrom, plus its elements)",
                "take template_P = the position of that MODEL's "
                "phosphorus atom",
                "build R from q1..q4 per this file's 'quaternion' block",
                "placed = anchor + (template - template_P) @ R.T, with anchor "
                "= the row's (X, Y, Z)",
            ],
            "note": (
                "the phosphorus of the reconstructed lipid lands exactly on "
                "the anchor, since template_P - template_P = 0"
            ),
        },
    }

    offset = getattr(placement, "offset", None)
    outer = getattr(placement, "outer", None)
    inner = getattr(placement, "inner", None)
    if offset is not None and outer is not None and inner is not None:
        # Which surface the counts were sampled on. Additive: the anchor is
        # still the phosphorus and the reconstruction formula is unchanged --
        # every P sits at ``|d| = offset`` either way -- so this changes no
        # geometry a consumer reads. It is here because a pivotal scene and a
        # phosphate scene of the same membrane differ in their leaflet counts
        # and in nothing else visible, and a reader has no other way to tell
        # them apart. Derived from the record alone, as everything in this
        # module is (module docstring).
        depth = getattr(placement, "sampling_depth_a", None)
        document["bilayer"] = {
            "offset_a": float(offset),
            "sampling_depth_a": None if depth is None else float(depth),
            "sampling_plane": (
                "phosphate (d = +/-offset)"
                if depth is None
                else f"pivotal (carbonyl, d = +/-{float(depth):.2f} A)"
            ),
            "area_per_lipid_a2_target": float(
                getattr(placement, "area_per_lipid_a2", float("nan"))
            ),
            "n_outer": len(outer),
            "n_inner": len(inner),
            "outer_mesh_area_a2": float(
                getattr(placement, "outer_mesh_area_a2", float("nan"))
            ),
            "inner_mesh_area_a2": float(
                getattr(placement, "inner_mesh_area_a2", float("nan"))
            ),
            "leaflet_label": (
                "not a CSV column: the eight columns carry no leaflet field, "
                "and the Z sort interleaves the two leaflets, so leaflet "
                "membership is not recoverable from the CSV. The counts above "
                "are totals, not a row partition."
            ),
        }

    return document


def write_scene(
    path: str | os.PathLike[str],
    placement: BilayerPlacement | Sequence[PlacedLipid],
    *,
    ensemble_path: str | os.PathLike[str],
    n_conformers: int | None = None,
    aux_path: str | os.PathLike[str] | None = None,
    quaternion_convention: str = DEFAULT_QUATERNION_CONVENTION,
) -> tuple[Path, Path]:
    """Write a placement as a scene: a CSV of lipids plus a JSON sidecar.

    The CSV holds one row per placed lipid, ``X, Y, Z, q1, q2, q3, q4, ref``,
    sorted by ascending Z and preceded by a ``#`` comment block: the
    phosphorus position in A, a unit quaternion (canonical, ``w >= 0``) and
    the 1-based MODEL number of the conformer. The floats are written at
    shortest round-trip precision, so a consumer rebuilds the placement's own
    coordinates to floating-point noise, not to a formatting tolerance. The
    sidecar states what the eight columns do not: the units, the quaternion's
    component order and sense, what it rotates about, the ensemble file and
    the reconstruction formula.

    The scene is a *rigid motion per lipid*, not a copy of the atoms: the atom
    coordinates follow from the ensemble PDB, which therefore belongs with
    the scene: without it the lipids cannot be rebuilt.

    Args:
        path (str | os.PathLike[str]): Destination ``.csv`` path. Its parent
            directory must exist.
        placement (BilayerPlacement | Sequence[PlacedLipid]): A
            :class:`~polnet.sample.membranes.placement.BilayerPlacement`,
            whose two leaflets are written together, or any sequence of
            :class:`~polnet.sample.membranes.placement.PlacedLipid`: one
            leaflet, a slice of one, or a hand-built list.
        ensemble_path (str | os.PathLike[str]): Path to the ensemble PDB the
            ``ref`` column indexes, recorded in the sidecar as given.
        n_conformers (int | None): The ensemble's conformer count, recorded
            as *declared*. When ``None``, the sidecar records the largest
            ``ref`` present and marks it *observed*, which is a lower
            bound: a conformer that no lipid happened to draw is invisible
            to the scene.
        aux_path (str | os.PathLike[str] | None): Destination of the sidecar;
            ``path`` with its suffix replaced by ``.json`` when ``None``.
        quaternion_convention (str): :data:`SCALAR_FIRST` (``"wxyz"``, the
            default and polnet's order) or :data:`SCALAR_LAST` (``"xyzw"``,
            scipy's), written into both the CSV header and the sidecar. The
            rotation's *sense* is active either way: it is the rotation the
            placement applied (``xyz = R . a + t``), so a passive consumer
            needs its inverse.

    Returns:
        tuple[Path, Path]: ``(csv_path, aux_path)`` as written; the sidecar's
        path may have been derived rather than passed.

    Raises:
        ValueError: If ``quaternion_convention`` is not one of the two
            documented values, or if a record's ``rotation`` is not ``(3, 3)``
            or its ``anchor`` not ``(3,)``.
    """
    if quaternion_convention not in _CONVENTION_LABELS:
        raise ValueError(
            f"quaternion_convention must be one of "
            f"{sorted(_CONVENTION_LABELS)}, got {quaternion_convention!r}"
        )

    csv_path = Path(os.fspath(path))
    sidecar_path = (
        csv_path.with_suffix(".json")
        if aux_path is None
        else Path(os.fspath(aux_path))
    )

    records = _records(placement)
    anchors = np.array(
        [
            np.asarray(record.anchor, dtype=np.float64).reshape(3)
            for record in records
        ],
        dtype=np.float64,
    ).reshape(-1, 3)
    rotations = np.array(
        [
            np.asarray(record.rotation, dtype=np.float64).reshape(3, 3)
            for record in records
        ],
        dtype=np.float64,
    ).reshape(-1, 3, 3)
    refs = np.array(
        [int(record.conformer_index) + 1 for record in records], dtype=np.int64
    )

    # Stable, so that the file is a function of the placement and not of the
    # sort's tie-breaking: lipids at equal Z keep their outer-then-inner order.
    order = np.argsort(anchors[:, 2], kind="stable")
    anchors = anchors[order]
    rotations = rotations[order]
    refs = refs[order]

    quaternions = _quaternions(rotations, quaternion_convention)

    ensemble_name = os.fspath(ensemble_path)
    lines = _header_lines(
        sidecar_path.name, ensemble_name, quaternion_convention, int(refs.size)
    )
    lines.append(",".join(SCENE_COLUMNS))
    lines.extend(
        ",".join(
            (
                _number(anchor[0]),
                _number(anchor[1]),
                _number(anchor[2]),
                _number(quaternion[0]),
                _number(quaternion[1]),
                _number(quaternion[2]),
                _number(quaternion[3]),
                str(int(ref)),
            )
        )
        for anchor, quaternion, ref in zip(
            anchors, quaternions, refs, strict=True
        )
    )

    csv_path.write_text("\n".join(lines) + "\n", encoding="ascii")

    document = _aux_document(
        csv_path.name,
        ensemble_name,
        quaternion_convention,
        n_conformers,
        refs,
        placement,
    )
    sidecar_path.write_text(
        json.dumps(document, indent=2, sort_keys=False) + "\n",
        encoding="utf-8",
    )

    return csv_path, sidecar_path
