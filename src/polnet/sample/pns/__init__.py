"""Cytosolic proteins sub-package (pns).

Turns a ``.pns`` configuration file into the pieces the sample generator
needs to place proteins in the free volume. It takes the keys of a
parsed ``.pns`` file, a template registry and the voxel size, and gives
back the monomer model with its placement parameters. The network then
takes the VOI and the monomer surface, and grows self-avoiding chains
of monomers in the free voxels up to a target occupancy; every placed
monomer is carved out of the VOI.

* :class:`~polnet.sample.pns.pn_file.PnFile` is the ``.pns`` loader.
* :class:`~polnet.sample.pns.pn.PnGen` is the monomer model and its
  placement parameters.
* ``PnSAWLCNet`` is the name this module gives to
  :class:`~polnet.sample.pns.pn_network.NetSAWLC`, the network.
"""

from .pn import PnGen
from .pn_file import PnFile
from .pn_network import NetSAWLC as PnSAWLCNet

__all__ = ["PnFile", "PnGen", "PnSAWLCNet"]
