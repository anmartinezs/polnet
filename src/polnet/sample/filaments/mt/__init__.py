"""Microtubule (MT) subpackage: lattice geometry, sampling and network.

Groups what is needed to build microtubules in a tomogram and re-exports
its public API:

* the tubulin dimer unit and the surface-lattice geometry
* the lattice disorder (jitter), holes and decorations
* the whole-lattice polymer and the per-MT sampling rules
* the occupancy-driven network
* the ``.flms`` builder, which turns a configuration into the units, the
  parameter generator and the network class
"""

from .decorations import (
    DecorationSpec,
    LumenSpec,
    decorate_polymer,
    dimer_sites,
    lumen_positions,
    lumen_sites,
    occupancy_along_pf,
    place_lumen,
    site_weights,
)
from .defects import HoleSpec, draw_holes, hole_mask
from .dimer import MTDimer
from .disorder import Jitter, apply_jitter, draw_jitter
from .factory import (
    create_mt,
    load_decoration_unit,
    load_dimer,
    reject_legacy_mt_schema,
)
from .lattice import (
    MTBend,
    MTLatticeParams,
    PFCurl,
    PFPath,
    apply_mt_bend,
    mt_transforms,
)
from .network import NetMT
from .polymer import MTPolymer
from .sampling import (
    MTSamplingSpec,
    sample_mt_build,
    start_for,
    supertwist_for,
)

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
    "MTDimer",
    "MTLatticeParams",
    "PFCurl",
    "MTBend",
    "PFPath",
    "apply_mt_bend",
    "mt_transforms",
    "Jitter",
    "draw_jitter",
    "apply_jitter",
    "HoleSpec",
    "draw_holes",
    "hole_mask",
    "MTPolymer",
    "MTSamplingSpec",
    "sample_mt_build",
    "start_for",
    "supertwist_for",
    "NetMT",
    "create_mt",
    "reject_legacy_mt_schema",
    "load_dimer",
    "load_decoration_unit",
]
