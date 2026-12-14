"""JSON I/O for the sample sidecar and the render record.

Thin I/O only: :func:`write_sidecar` and :func:`read_sidecar` do not
build either file's contents, which is the tomogram and render
steps' job.
"""

import json
from pathlib import Path
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    import os


def write_sidecar(path: "str | os.PathLike", sidecar: dict) -> None:
    """Write a sidecar dict to a JSON file.

    The file, which replaces an existing one, is written with an
    indentation of 2, the keys in the dict's own order (not sorted) and a
    final newline.

    Args:
        path (str | os.PathLike): Output ``.json`` path.
        sidecar (dict): The contents, serialised with ``json.dump`` (a
            tuple is written as a list).

    Raises:
        TypeError: If a value is not JSON serialisable (a NumPy array or an
            ``np.float32``, for instance); the file is then left cut off
            at that value.
    """
    with open(Path(path), "w", encoding="utf-8") as fh:
        json.dump(sidecar, fh, indent=2, sort_keys=False)
        fh.write("\n")


def read_sidecar(path: "str | os.PathLike") -> dict:
    """Read a sidecar or render-record JSON file.

    Args:
        path (str | os.PathLike): Input ``.json`` path.

    Returns:
        dict: The decoded JSON document (not checked to be an object).

    Raises:
        FileNotFoundError: If ``path`` does not exist.
        json.JSONDecodeError: If the file is not valid JSON.
    """
    with open(Path(path), "r", encoding="utf-8") as fh:
        return json.load(fh)
