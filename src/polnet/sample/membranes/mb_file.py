"""Membrane configuration file loader.

Defines :class:`MbFile`, which parses ``.mbs`` key-value
configuration files and exposes membrane type and geometry
parameters to the factory and generator pipeline.
"""

import ast
from pathlib import Path


class MbFile:
    """Parser of ``.mbs`` membrane configuration files.

    Holds the ``KEY = value`` pairs that :meth:`load` reads. The
    constructor takes no argument and starts with no key; the keys of
    successive :meth:`load` calls on one object accumulate.
    """

    def __init__(self) -> None:
        self.__params: dict = {}

    @property
    def type(self) -> str | None:
        """The ``MB_TYPE`` value of the loaded keys, ``None`` when absent."""
        return self.__params.get("MB_TYPE", None)

    def load(self, in_file: Path) -> dict:
        """Read the ``KEY = value`` lines of an ``.mbs`` file.

        Each line is stripped. Blank lines, lines that start with ``#`` and
        lines without ``=`` are skipped, and a line is cut at its first
        ``#`` (also one inside a quoted value). The rest is split at its
        first ``=`` into a key and a value, both stripped. The value is
        parsed with ``ast.literal_eval`` and kept as the string when that
        raises ``ValueError`` or ``SyntaxError`` (``MB_TYPE = sphere``
        gives ``"sphere"``). A key met again takes the later value, and
        the keys of earlier calls on this object are kept.

        Args:
            in_file (Path): The ``.mbs`` file, read as UTF-8. It must be a
                ``Path``: its ``suffix`` is read, which a ``str`` lacks.

        Returns:
            dict: A shallow copy of every key this object has loaded so
            far, this file's included.

        Raises:
            ValueError: If the suffix of ``in_file`` is not ``.mbs``
                (case-sensitive; checked before the file's existence).
            FileNotFoundError: If ``in_file`` does not exist.
        """
        if not in_file.suffix == ".mbs":
            raise ValueError(
                f"{in_file} does not have the .mbs extension; the "
                "files listed under 'membranes' of the 'sample' section "
                "must have it."
            )
        if not in_file.exists():
            raise FileNotFoundError(f"Membrane file {in_file} does not exist.")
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
