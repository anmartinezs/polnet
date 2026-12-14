"""Membrane-bound proteins sub-package (pms).

Turns a ``.pms`` configuration file into the pieces the sample generator
needs to place proteins on a membrane. It takes the keys of a parsed
``.pms`` file, a template registry and the voxel size, and gives back
the monomer model with its placement parameters. A network class then
takes the VOI, the monomer surface and the membrane, and grows chains
of monomers on that membrane up to a target occupancy.

* :class:`~polnet.sample.pms.pm_file.PmFile` is the ``.pms`` loader.
* :class:`~polnet.sample.pms.pm.PmGen` is the monomer model and its
  placement parameters.
* ``PmSAWLCPolyNet`` is the name this module gives to
  :class:`~polnet.sample.pms.pm_network.NetSAWLCPoly`, the network that
  places the monomers on the vertices of a surface mesh.

The sample generator places the proteins with
:class:`~polnet.sample.pms.pm_field.NetSAWLCPolyField`, which frames
them by the distance field of an atomistic lipid membrane.
"""

from .pm import PmGen
from .pm_file import PmFile
from .pm_network import NetSAWLCPoly as PmSAWLCPolyNet

__all__ = [
    "PmFile",
    "PmGen",
    "PmSAWLCPolyNet",
]
