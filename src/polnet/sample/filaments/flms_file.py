"""Loader of ``.flms`` filament configuration files.

Defines :class:`FlmsFile`, which parses the key-value lines of a
``.flms`` file into a dict for the filament factory, and
:attr:`FlmsFile.type`, the filament type it declares.
"""

import ast
from pathlib import Path
from typing import Any

_OPEN_BRACKETS = "([{"
_CLOSE_BRACKETS = ")]}"


def _bracket_balance(value: str) -> int:
    """Count opening brackets minus closing brackets in value.

    A plain character count, not a syntax check: it tells
    :meth:`FlmsFile.load` whether a value is an unfinished ``(``,
    ``[`` or ``{`` literal that continues on the next lines.

    Args:
        value (str): Text to scan.

    Returns:
        int: Count of ``(``, ``[``, ``{`` minus count of ``)``, ``]``, ``}`` in
        value.
    """
    opens = sum(value.count(c) for c in _OPEN_BRACKETS)
    closes = sum(value.count(c) for c in _CLOSE_BRACKETS)
    return opens - closes


def _clean_line(line: str) -> str | None:
    """Strip a raw line and drop its comment, if any.

    Args:
        line (str): Raw line read from a ``.flms`` file.

    Returns:
        str | None: The stripped, comment-free line, or None if the line is
        empty or comment-only and should be skipped entirely.
    """
    line = line.strip()
    if not line or line.startswith("#"):
        return None
    if "#" in line:
        line = line.split("#")[0].strip()
    return line


class FlmsFile:
    """Parser for ``.flms`` helix filament configuration files.

    Reads key-value pairs from a text file (ignoring comments)
    and stores them internally for retrieval by the filament
    factory.

    Attributes:
        __params (dict): Parsed key-value configuration.
    """

    def __init__(self) -> None:
        """Initialise an empty filament configuration."""
        self.__params: dict[str, Any] = {}

    @property
    def type(self) -> str | None:
        """Filament type (``FLMS_TYPE``), or None if not loaded."""
        return self.__params.get("FLMS_TYPE", None)

    def load(self, in_file: Path) -> dict[str, Any]:
        """Load helix filament parameters from a ``.flms`` file.

        Each ``key = value`` line is parsed with ``ast.literal_eval``,
        and kept as the raw string when that fails. Lines without
        ``=``, empty lines and comments are skipped. A value that
        fails to parse and has more opening than closing brackets
        continues on the following lines: each is stripped of
        whitespace and comment, skipped if empty, and joined to the
        value with one space until the brackets balance; the result is
        then parsed the same way. A
        value that never balances before the end of the file is kept
        as the raw joined string.

        Args:
            in_file (Path): Path to the ``.flms`` configuration
                file.

        Returns:
            dict[str, Any]: Shallow copy of the parsed parameter dictionary.

        Raises:
            ValueError: If in_file does not have a ``.flms``
                extension.
            FileNotFoundError: If in_file does not exist.
        """
        if not in_file.suffix == ".flms":
            raise ValueError(
                f"{in_file} does not have the .flms extension; the "
                "files listed under 'filaments' of the 'sample' section "
                "must have it."
            )
        if not in_file.exists():
            raise FileNotFoundError(f"Flms file {in_file} does not exist.")
        with open(in_file, "r", encoding="utf-8") as f:
            lines = iter(f)
            for raw_line in lines:
                line = _clean_line(raw_line)
                if line is None or "=" not in line:
                    continue
                key, value = [part.strip() for part in line.split("=", 1)]
                try:
                    self.__params[key] = ast.literal_eval(value)
                    continue
                except (ValueError, SyntaxError):
                    pass
                while _bracket_balance(value) > 0:
                    try:
                        next_raw = next(lines)
                    except StopIteration:
                        break
                    next_line = _clean_line(next_raw)
                    if next_line is None:
                        continue
                    value = f"{value} {next_line}"
                try:
                    self.__params[key] = ast.literal_eval(value)
                except (ValueError, SyntaxError):
                    self.__params[key] = value
        return self.__params.copy()
