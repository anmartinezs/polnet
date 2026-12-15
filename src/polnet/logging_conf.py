"""Centralised logging configuration for the PolNet package.

Provides :func:`setup_logger` and the package-wide ``_LOGGER``
singleton. Call :func:`setup_logger` once at application start-up
to attach a rotating file handler and a console handler.
"""

import logging
from logging.handlers import RotatingFileHandler
from pathlib import Path

_LOGGER = logging.getLogger("polnet")


def setup_logger(
    log_folder: Path,
    console_level: int = logging.WARNING,
    file_level: int = logging.DEBUG,
) -> None:
    """Attach a console and a rotating file handler to the package logger.

    The handlers the ``polnet`` logger already has are removed first
    (without closing them), so a second call replaces them. The logger's
    level becomes the lower of the two levels and it stops propagating to
    the root logger.

    Args:
        log_folder (Path): Directory of the log file ``polnet.log``,
            created with its parents when missing. The file rotates at
            5 000 000 bytes and five backups are kept.
        console_level (int): Minimum ``logging`` level of the console
            handler, which writes to stderr.
        file_level (int): Minimum ``logging`` level of the file handler.
    """
    if _LOGGER.hasHandlers():
        _LOGGER.handlers.clear()

    log_folder.mkdir(parents=True, exist_ok=True)
    log_file = log_folder / "polnet.log"

    # The logger's level must be the lowest of the two handlers' levels
    _LOGGER.setLevel(min(console_level, file_level))

    # --- Console Handler ---
    console_handler = logging.StreamHandler()
    console_handler.setLevel(console_level)
    console_format = logging.Formatter(
        "[%(asctime)s] %(levelname)s: %(message)s",
        datefmt="%H:%M:%S",
    )
    console_handler.setFormatter(console_format)

    # --- File Handler (rotating, always verbose) ---
    file_handler = RotatingFileHandler(
        log_file, maxBytes=5_000_000, backupCount=5
    )
    file_handler.setLevel(file_level)
    file_format = logging.Formatter(
        "%(asctime)s,%(msecs)03d | %(levelname)-8s | %(name)s | "
        "%(module)s:%(lineno)d | %(message)s",
        datefmt="%Y-%m-%d %H:%M:%S",
    )
    file_handler.setFormatter(file_format)

    _LOGGER.addHandler(console_handler)
    _LOGGER.addHandler(file_handler)
    _LOGGER.propagate = False
