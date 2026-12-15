"""Unit tests for ``polnet.motifs.table``."""

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
import pytest

from polnet.motifs.table import (
    METADATA_KEY,
    MOTIF_DTYPE,
    SCHEMA_VERSION,
    SCHEMA_VERSION_KEY,
    _COLUMNS,
    read_parquet,
    write_parquet,
    write_text_export,
)

_LABEL_REGISTRY = [
    {"label": 1, "type": "filament", "code": "mt", "kind": "rigid"},
    {"label": 2, "type": "cprotein", "code": "pdb_1bxn", "kind": "rigid"},
    {"label": 3, "type": "mbprotein", "code": "pdb_2xyz", "kind": "rigid"},
]


def _random_motifs(n, seed=0):
    # monomer is unique within each (label, polymer) group, as it is
    # in production (the index add_monomer assigned along a
    # polymer), so (label, polymer, monomer) is a row identity that
    # sorting can match unambiguously.
    rng = np.random.default_rng(seed)
    motifs = np.empty(n, dtype=MOTIF_DTYPE)
    label = rng.integers(1, 4, size=n)
    polymer = rng.integers(0, 5, size=n)
    monomer = np.empty(n, dtype=np.int32)
    counters = {}
    for i in range(n):
        key = (label[i], polymer[i])
        monomer[i] = counters.get(key, 0)
        counters[key] = monomer[i] + 1

    motifs["label"] = label
    motifs["polymer"] = polymer
    motifs["monomer"] = monomer
    motifs["x"] = rng.uniform(0, 3000, size=n)
    motifs["y"] = rng.uniform(0, 3000, size=n)
    motifs["z"] = rng.uniform(0, 3000, size=n)

    q = rng.normal(size=(n, 4))
    q /= np.linalg.norm(q, axis=1, keepdims=True)
    motifs["q1"], motifs["q2"], motifs["q3"], motifs["q4"] = q.T
    return motifs


def _sort_key(motifs):
    return np.lexsort((motifs["monomer"], motifs["polymer"], motifs["label"]))


def test_round_trip(tmp_path):
    motifs = _random_motifs(5000)
    path = tmp_path / "motifs.parquet"
    write_parquet(path, motifs, _LABEL_REGISTRY)
    read_motifs, read_registry = read_parquet(path)

    assert read_registry == _LABEL_REGISTRY

    written = motifs[_sort_key(motifs)]
    got = read_motifs[_sort_key(read_motifs)]

    for name in ("label", "polymer", "monomer"):
        np.testing.assert_array_equal(got[name], written[name])
    for name in ("x", "y", "z"):
        np.testing.assert_allclose(got[name], written[name], atol=1e-3)
    for name in ("q1", "q2", "q3", "q4"):
        np.testing.assert_allclose(got[name], written[name], atol=1e-7)


def test_sorted_by_z_and_metadata_present(tmp_path):
    motifs = _random_motifs(500, seed=1)
    path = tmp_path / "motifs.parquet"
    write_parquet(path, motifs, _LABEL_REGISTRY)

    table = pq.read_table(path)
    z = table.column("z").to_numpy()
    assert np.all(np.diff(z) >= 0)
    assert METADATA_KEY in table.schema.metadata
    assert table.schema.metadata[SCHEMA_VERSION_KEY] == b"3.2"


def test_row_group_size(tmp_path):
    motifs = _random_motifs(300000, seed=2)
    path = tmp_path / "motifs.parquet"
    write_parquet(path, motifs, _LABEL_REGISTRY)

    assert pq.ParquetFile(path).num_row_groups == 2


def test_missing_schema_version_raises(tmp_path):
    motifs = _random_motifs(10, seed=3)
    path = tmp_path / "motifs.parquet"
    arrays = [pa.array(motifs[name]) for name in _COLUMNS]
    table = pa.Table.from_arrays(arrays, names=list(_COLUMNS))
    pq.write_table(table, path)

    with pytest.raises(ValueError, match="schema"):
        read_parquet(path)


def test_missing_label_registry_raises(tmp_path):
    """A file of the right schema version with no registry is refused."""
    motifs = _random_motifs(10, seed=3)
    path = tmp_path / "motifs.parquet"
    arrays = [pa.array(motifs[name]) for name in _COLUMNS]
    table = pa.Table.from_arrays(arrays, names=list(_COLUMNS))
    table = table.replace_schema_metadata(
        {SCHEMA_VERSION_KEY: SCHEMA_VERSION.encode()}
    )
    pq.write_table(table, path)

    with pytest.raises(ValueError, match="has no label registry"):
        read_parquet(path)


def test_no_dictionary_encoding(tmp_path):
    motifs = _random_motifs(500, seed=6)
    path = tmp_path / "motifs.parquet"
    write_parquet(path, motifs, _LABEL_REGISTRY)

    metadata = pq.ParquetFile(path).metadata
    encodings = metadata.row_group(0).column(3).encodings
    assert "RLE_DICTIONARY" not in encodings


def test_empty_table_round_trip(tmp_path):
    motifs = np.empty(0, dtype=MOTIF_DTYPE)
    path = tmp_path / "motifs.parquet"
    write_parquet(path, motifs, _LABEL_REGISTRY)
    read_motifs, read_registry = read_parquet(path)

    assert len(read_motifs) == 0
    assert read_registry == _LABEL_REGISTRY


def test_text_export(tmp_path):
    motifs = _random_motifs(20, seed=4)
    path = tmp_path / "motifs.csv"
    write_text_export(path, motifs, _LABEL_REGISTRY)

    lines = path.read_text(encoding="utf-8").splitlines()
    header = "type\tlabel\tcode\tpolymer\tmonomer\tx\ty\tz\tq1\tq2\tq3\tq4"
    assert lines[0] == header
    assert len(lines) == len(motifs) + 1

    lookup = {e["label"]: e for e in _LABEL_REGISTRY}
    rows = [line.split("\t") for line in lines[1:]]

    keys = [(int(r[1]), int(r[3]), int(r[4])) for r in rows]
    assert keys == sorted(keys)

    for row in rows:
        entry = lookup[int(row[1])]
        assert row[0] == entry["type"]
        assert row[2] == entry["code"]


def test_text_export_missing_label_raises(tmp_path):
    motifs = _random_motifs(5, seed=5)
    path = tmp_path / "motifs.csv"
    with pytest.raises(KeyError):
        write_text_export(path, motifs, [])
