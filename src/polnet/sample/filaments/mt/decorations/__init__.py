"""Microtubule decorations: occupancy, site geometry and placement.

The subpackage splits the decoration of a microtubule in four steps:
the records that parametrise it (:mod:`.spec`), the draw of which
sites are occupied (:mod:`.occupancy`), the geometry of the eligible
sites (:mod:`.sites`) and the placement of the monomers on the host
polymer (:mod:`.decorate`, the only module that needs VTK). It takes
species specs and a host polymer and gives placed monomers.
"""

from .decorate import decorate_polymer, place_lumen
from .occupancy import lumen_positions, occupancy_along_pf, site_weights
from .sites import dimer_sites, lumen_sites
from .spec import DecorationSpec, LumenSpec

__all__ = [
    "DecorationSpec",
    "LumenSpec",
    "site_weights",
    "occupancy_along_pf",
    "lumen_positions",
    "dimer_sites",
    "lumen_sites",
    "decorate_polymer",
    "place_lumen",
]
