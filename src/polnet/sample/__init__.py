"""Sample sub-package: synthetic biological structures.

Builds the content of one tomogram: membranes, filaments and proteins
placed in a volume of interest (VOI). It takes the shape and the voxel
size of the VOI, the keys of the parsed ``.mbs``, ``.flms``, ``.pns``
and ``.pms`` files and a template registry, and gives back a
:class:`~polnet.sample.sample.SyntheticSample` that holds the free VOI,
the merged surfaces, the motif table and the label registry.

This module re-exports that class and the four file loaders, for the
top-level :mod:`polnet` package:
:class:`~polnet.sample.membranes.mb_file.MbFile`,
:class:`~polnet.sample.filaments.flms_file.FlmsFile`,
:class:`~polnet.sample.pns.pn_file.PnFile` and
:class:`~polnet.sample.pms.pm_file.PmFile`.
"""

from .filaments import FlmsFile
from .membranes import MbFile
from .pms import PmFile
from .pns import PnFile
from .sample import SyntheticSample

__all__ = ["SyntheticSample", "MbFile", "FlmsFile", "PnFile", "PmFile"]
