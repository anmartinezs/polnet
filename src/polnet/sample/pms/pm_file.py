"""Membrane-bound protein configuration file loader.

Defines :class:`PmFile`, which parses ``.pms`` key-value
configuration files and exposes monomer identity, density, and
placement parameters to the membrane-bound protein generator.
"""

import ast
from pathlib import Path


class PmFile:
    """Parser for ``.pms`` membrane-bound protein config files.

    Reads the ``key = value`` lines of a text file, comments left out, and
    holds them for the membrane protein generator. It starts empty and
    :meth:`load` fills it; the keys of successive loads accumulate.
    """

    def __init__(self) -> None:
        self.__params: dict = {}

    @property
    def type(self) -> str | None:
        """The ``MMER_ID`` of what was loaded, or ``None`` without that key."""
        return self.__params.get("MMER_ID", None)

    def load(self, in_file: Path) -> dict:
        """Load the parameters of a ``.pms`` file.

        Blank lines, lines that start with ``#`` and lines without ``=`` are
        skipped, and what follows a ``#`` in a line is dropped. A line is
        split at its first ``=``; the value goes through
        ``ast.literal_eval`` and stays a string when that fails.

        Args:
            in_file (Path): Path to the ``.pms`` configuration file.

        Returns:
            dict: A shallow copy of the keys parsed so far, those of earlier
            loads on this instance included.

        Raises:
            ValueError: If ``in_file`` does not have the ``.pms`` extension.
            FileNotFoundError: If ``in_file`` has it and does not exist.
        """
        if not in_file.suffix == ".pms":
            raise ValueError(
                f"{in_file} does not have the .pms extension; the "
                "files listed under 'pms' of the 'sample' section "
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
