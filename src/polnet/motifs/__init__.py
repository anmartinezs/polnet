"""Motif table and sidecar I/O for placed rigid-body ground truth.

Re-exports the Parquet table I/O and the sidecar JSON I/O.
"""

from .sidecar import read_sidecar, write_sidecar
from .table import (
    METADATA_KEY,
    MOTIF_DTYPE,
    ROW_GROUP_SIZE,
    SCHEMA_VERSION,
    SCHEMA_VERSION_KEY,
    read_parquet,
    write_parquet,
    write_text_export,
)

__all__ = [
    "MOTIF_DTYPE",
    "ROW_GROUP_SIZE",
    "METADATA_KEY",
    "write_parquet",
    "read_parquet",
    "write_text_export",
    "SCHEMA_VERSION_KEY",
    "SCHEMA_VERSION",
    "write_sidecar",
    "read_sidecar",
]
