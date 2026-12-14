"""Membranes sub-package: lipid bilayer generators.

Turns an ``.mbs`` configuration file into membrane draws. It takes the
keys of a parsed ``.mbs`` file, and the shape and the voxel size of the
VOI. It gives back one draw per membrane: the bilayer thickness, the
shape field on the VOI grid and the geometry record, with the mask and
the surface on a full draw.

* :class:`~polnet.sample.membranes.mb_file.MbFile` is the ``.mbs``
  loader.
* :class:`~polnet.sample.membranes.mb_factory.MbFactory` builds, from
  the keys, the generator registered under their ``MB_TYPE``.
* :class:`~polnet.sample.membranes.mb.MbGen` is the abstract generator
  and :class:`~polnet.sample.membranes.mb.Mb` the holder of one draw.
* :class:`~polnet.sample.membranes.mb.MbSetResult` is what
  :meth:`~polnet.sample.membranes.mb.MbGen.generate_set` returns for
  the membranes it inserts in a VOI.

Importing this module also imports the concrete generators (sphere,
ellipsoid, toroid, and curvatubes when its module can be imported),
which registers them in the factory.
"""

from .mb import (
    Mb,
    MbError,
    MbGen,
    MbSetResult,
)
from .mb_factory import MbFactory
from .mb_file import MbFile

# Needed for the dynamic registration of the generators in the factory
from .mb_ellipsoid import EllipGen
from .mb_sphere import SphGen
from .mb_toroid import TorGen

try:
    from .mb_curvatubes import CurvatubesGen  # requires external/cvtub
except ImportError:
    CurvatubesGen = None  # type: ignore[assignment,misc]

__all__ = ["Mb", "MbGen", "MbSetResult", "MbFactory", "MbFile"]
