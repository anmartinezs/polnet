"""PolNet: synthetic cryo-ET tomogram generation toolkit.

Top-level package exposing the primary public API for generating
synthetic cryo-electron tomograms, including membranes, filaments,
and macro-molecular complexes.
"""

import logging
from importlib.metadata import version, PackageNotFoundError

from . import tem

try:
    __version__ = version("polnet")
except PackageNotFoundError:
    __version__ = "unknown"

# ``__version__`` is set before these imports: ``tomogram`` and
# ``render.engine`` (imported by ``pipeline``) read it from this package
# when they are imported.
# pylint: disable=wrong-import-position
from .logging_conf import (
    _LOGGER as logger,
    setup_logger,
)
from .pipeline import gen_tomos, render_tomos
from .sample import (
    MbFile,
    SyntheticSample,
)
from .tomogram import SynthTomo

# pylint: enable=wrong-import-position

logging.getLogger("polnet").addHandler(logging.NullHandler())

__all__ = [
    "__version__",
    "SyntheticSample",
    "MbFile",
    "SynthTomo",
    "gen_tomos",
    "render_tomos",
    "setup_logger",
    "logger",
]
