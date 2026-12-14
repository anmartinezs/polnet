"""Cytosolic protein configuration file loader.

Defines :class:`PnFile`, which parses ``.pns`` key-value
configuration files and exposes monomer identity, density, and
placement parameters to the cytosolic protein network generator.
"""

import ast
from pathlib import Path


class PnFile:
    """Parser of ``.pns`` cytosolic protein configuration files.

    Holds the ``KEY = value`` pairs of the files loaded so far. An instance
    starts empty and :meth:`load` adds to it, so a second file loaded on
    the same instance keeps the keys it does not set.
    """

    def __init__(self) -> None:
        self.__params: dict = {}

    @property
    def type(self) -> str | None:
        """The ``MMER_ID`` value loaded, or ``None`` if no file set it."""
        return self.__params.get("MMER_ID", None)

    def load(self, in_file: Path) -> dict:
        """Load the parameters of a ``.pns`` file.

        Blank lines, lines that start with ``#`` and lines without ``=``
        are skipped, and a line is cut at its first ``#``, also inside a
        quoted value. What is left is split at its first ``=`` into a key
        and a value, both stripped. The value is read with
        ``ast.literal_eval``; when that raises ``ValueError`` or
        ``SyntaxError`` (a bare word such as a template code, an empty
        value) the string is kept. A repeated key keeps its last value.

        Args:
            in_file (Path): Path of the file; its suffix must be ``.pns``,
                in lower case.

        Returns:
            dict: A shallow copy of the pairs the instance holds, those of
            ``in_file`` over those of earlier loads.

        Raises:
            ValueError: If the suffix of ``in_file`` is not ``.pns``.
            FileNotFoundError: If ``in_file`` does not exist.
        """
        if not in_file.suffix == ".pns":
            raise ValueError(
                f"{in_file} does not have the .pns extension; the "
                "files listed under 'pns' of the 'sample' section "
                "must have it."
            )
        if not in_file.exists():
            raise FileNotFoundError(f"Protein file {in_file} does not exist.")
        with open(in_file, "r", encoding="utf-8") as f:
            for line in f:
                line = line.strip()
                if not line or line.startswith("#"):
                    continue
                if "#" in line:
                    line = line.split("#")[0].strip()
                if "=" in line:
                    key, value = [part.strip() for part in line.split("=", 1)]
                    try:
                        self.__params[key] = ast.literal_eval(value)
                    except (ValueError, SyntaxError):
                        self.__params[key] = value
        return self.__params.copy()
