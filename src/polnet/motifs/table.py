"""Motif table: Parquet I/O for placed rigid-body ground truth.

:func:`write_parquet` and :func:`read_parquet` store and read back the
in-memory :data:`MOTIF_DTYPE` array and its ``label_registry``;
:func:`write_text_export` writes the tab-separated, human-readable export.

One row per placed rigid body, ten columns: ``label``, ``polymer``,
``monomer`` (int32), ``x``, ``y``, ``z`` (float32, in A, the
template's local origin in the VOI frame) and ``q1``..``q4`` (float32,
unit quaternion ``(w, x, y, z)``, active: rotate the template in its
local frame, then translate to ``(x, y, z)``). Rows are sorted by
``(z, y, x)``; the instance id in the instance volume is the row index
plus one. The schema metadata carries the schema version
(:data:`SCHEMA_VERSION_KEY`) and, under :data:`METADATA_KEY`, the
``label_registry``: one JSON entry per entity (``label``, ``type``,
``code``, ``kind``). A :data:`KIND_RIGID` entry names its ``template``;
a :data:`KIND_LIPID` entry (an atomistic lipid membrane whose rows are
its lipids) carries ``templates`` (one registry code per conformer,
indexed by ``monomer - 1``), ``band`` and a ``lipid`` provenance block,
and its rows hold the leaflet in ``polymer`` (``0`` outer, ``1``
inner), the 1-based conformer in ``monomer``, the phosphorus position
in ``(x, y, z)`` and the conformer's rotation about it in the quaternion.
"""

import json
from pathlib import Path
from typing import TYPE_CHECKING

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq

if TYPE_CHECKING:
    import os

MOTIF_DTYPE = np.dtype(
    [
        ("label", np.int32),  # entity id, key into label_registry
        ("polymer", np.int32),  # instance within the entity
        ("monomer", np.int32),  # index along the polymer
        ("x", np.float64),  # position in A, VOI frame
        ("y", np.float64),
        ("z", np.float64),
        ("q1", np.float64),  # unit quaternion (w, x, y, z): active
        ("q2", np.float64),  # rotation applied to the template in
        ("q3", np.float64),  # its local frame, then translated to
        ("q4", np.float64),  # (x, y, z)
    ]
)

SCHEMA_VERSION = "3.2"
SCHEMA_VERSION_KEY = b"polnet.schema_version"
ROW_GROUP_SIZE = 262144
METADATA_KEY = b"polnet.label_registry"

#: ``label_registry`` entry kinds.
KIND_RIGID = "rigid"
KIND_LIPID = "lipid"

_COLUMNS = (
    "label",
    "polymer",
    "monomer",
    "x",
    "y",
    "z",
    "q1",
    "q2",
    "q3",
    "q4",
)


def write_parquet(
    path: "str | os.PathLike",
    motifs: np.ndarray,
    label_registry: list[dict],
) -> None:
    """Write a motif array to a Parquet file.

    Rows are stored sorted by ``z``, then ``y``, then ``x`` (full ties keep
    the input order); ``motifs`` itself is not modified. The three integer
    columns keep their int32 type; positions and quaternion components are
    stored as float32, with no fixed-point encoding. The schema metadata
    carries :data:`SCHEMA_VERSION` under :data:`SCHEMA_VERSION_KEY` and
    ``label_registry`` as JSON under :data:`METADATA_KEY`; this is the
    registry's only storage, not a copy of one kept elsewhere. The file
    has row groups of :data:`ROW_GROUP_SIZE` rows, zstd compression,
    dictionary encoding off and byte-stream-split encoding on.

    Args:
        path (str | os.PathLike): Output ``.parquet`` path; an existing
            file is replaced.
        motifs (np.ndarray): ``(N,)`` structured array, of the dtype
            :data:`MOTIF_DTYPE`, one element per row.
        label_registry (list[dict]): One plain dict per entity, stored as
            JSON (a tuple comes back as a list).

    Raises:
        TypeError: If ``label_registry`` is not JSON serialisable (a NumPy
            scalar in an entry, for instance); no file is written then.
    """
    order = np.lexsort((motifs["x"], motifs["y"], motifs["z"]))
    sorted_motifs = motifs[order]

    arrays = [
        pa.array(sorted_motifs["label"]),
        pa.array(sorted_motifs["polymer"]),
        pa.array(sorted_motifs["monomer"]),
        pa.array(sorted_motifs["x"].astype(np.float32)),
        pa.array(sorted_motifs["y"].astype(np.float32)),
        pa.array(sorted_motifs["z"].astype(np.float32)),
        pa.array(sorted_motifs["q1"].astype(np.float32)),
        pa.array(sorted_motifs["q2"].astype(np.float32)),
        pa.array(sorted_motifs["q3"].astype(np.float32)),
        pa.array(sorted_motifs["q4"].astype(np.float32)),
    ]
    table = pa.Table.from_arrays(arrays, names=list(_COLUMNS))
    table = table.replace_schema_metadata(
        {
            SCHEMA_VERSION_KEY: SCHEMA_VERSION.encode(),
            METADATA_KEY: json.dumps(label_registry).encode(),
        }
    )
    pq.write_table(
        table,
        Path(path),
        row_group_size=ROW_GROUP_SIZE,
        compression="zstd",
        use_dictionary=False,
        use_byte_stream_split=True,
    )


def read_parquet(
    path: "str | os.PathLike",
) -> tuple[np.ndarray, list[dict]]:
    """Read a motif Parquet file back into an array plus its registry.

    A file whose schema version is not :data:`SCHEMA_VERSION` is refused;
    such a file is regenerated with ``polnet simulate``, not converted.

    Args:
        path (str | os.PathLike): Input ``.parquet`` path.

    Returns:
        tuple[np.ndarray, list[dict]]: ``(motifs, label_registry)``.
        ``motifs`` is the ``(N,)`` array of dtype :data:`MOTIF_DTYPE` in
        the stored row order, its float64 fields holding the stored
        float32 values; ``label_registry`` is the JSON-decoded schema
        metadata.

    Raises:
        FileNotFoundError: If ``path`` does not exist.
        ValueError: If the schema metadata's :data:`SCHEMA_VERSION_KEY` is
            absent or does not equal :data:`SCHEMA_VERSION`, or if the
            schema metadata has no :data:`METADATA_KEY`.
    """
    table = pq.read_table(Path(path))
    metadata = table.schema.metadata or {}
    raw_version = metadata.get(SCHEMA_VERSION_KEY)
    version = raw_version.decode() if raw_version is not None else None
    if version != SCHEMA_VERSION:
        raise ValueError(
            f"{path}: motif table schema "
            f"{version!r} is not {SCHEMA_VERSION!r}; "
            "regenerate it with `polnet simulate`"
        )
    if METADATA_KEY not in metadata:
        raise ValueError(
            f"{path}: the motif table has no label registry (schema "
            f"metadata key {METADATA_KEY.decode()!r}); "
            "regenerate it with `polnet simulate`"
        )
    label_registry = json.loads(metadata[METADATA_KEY])

    motifs = np.empty(table.num_rows, dtype=MOTIF_DTYPE)
    for name in _COLUMNS:
        motifs[name] = table.column(name).to_numpy(zero_copy_only=False)

    return motifs, label_registry


def write_text_export(
    path: "str | os.PathLike",
    motifs: np.ndarray,
    label_registry: list[dict],
) -> None:
    """Write the tab-separated, human-readable motif export.

    One header line, then one line per row sorted by ``(label, polymer,
    monomer)``, with the columns ``type``, ``label``, ``code``,
    ``polymer``, ``monomer``, ``x``, ``y``, ``z``, ``q1``..``q4``.
    ``type`` and ``code`` are joined from the label registry; floats are
    written with 8 significant digits (``%.8g``).

    Args:
        path (str | os.PathLike): Output ``.csv`` path; an existing file
            is replaced.
        motifs (np.ndarray): ``(N,)`` structured array of dtype
            :data:`MOTIF_DTYPE`; not modified.
        label_registry (list[dict]): One dict per entity with at least the
            keys ``label`` (int), ``type`` (str) and ``code`` (str).

    Raises:
        KeyError: If a row's ``label`` is not in the registry (the lines
            written before that row stay in the file), if a registry entry
            has no ``label``, or if the entry of a row has no ``type`` or
            no ``code``.
    """
    lookup = {entry["label"]: entry for entry in label_registry}
    order = np.lexsort((motifs["monomer"], motifs["polymer"], motifs["label"]))
    sorted_motifs = motifs[order]

    header = "type\tlabel\tcode\tpolymer\tmonomer\tx\ty\tz\tq1\tq2\tq3\tq4"
    with open(Path(path), "w", newline="", encoding="utf-8") as fh:
        fh.write(header + "\n")
        for row in sorted_motifs:
            label = int(row["label"])
            if label not in lookup:
                raise KeyError(label)
            entry = lookup[label]
            values = [
                entry["type"],
                str(label),
                entry["code"],
                str(int(row["polymer"])),
                str(int(row["monomer"])),
                f"{row['x']:.8g}",
                f"{row['y']:.8g}",
                f"{row['z']:.8g}",
                f"{row['q1']:.8g}",
                f"{row['q2']:.8g}",
                f"{row['q3']:.8g}",
                f"{row['q4']:.8g}",
            ]
            fh.write("\t".join(values) + "\n")
