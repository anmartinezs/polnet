"""Arp2/3 branch junction: unit, fitted geometry and pose assembly.

This package holds what a branch of the actin network needs from the
Arp2/3 complex: its density unit, the geometry fitted to PDB 7TPT,
and the function that turns a mother subunit's pose into the poses
of the complex and of the daughter filament.

The module re-exports :class:`Arp23Unit` (the density loader), the
pure pose assembly of :mod:`.junction` (:class:`JunctionPose`,
:func:`mother_frame`, :func:`assemble_junction`), and the fitted
constants of :mod:`.geom` that the rest of
:mod:`~polnet.sample.filaments.actin` uses.
"""

from .geom import (
    ACT_LOCAL_AZIMUTH,
    ARP_POSE_Q,
    ARP_POSE_T,
    BRANCH_ANGLE_DEG,
    DAUGHTER_AXIS,
    DAUGHTER_RADIAL,
    DAUGHTER_SEED,
    POLARITY,
)
from .junction import (
    JunctionPose,
    assemble_junction,
    mother_frame,
)
from .unit import Arp23Unit

__all__ = [
    "ACT_LOCAL_AZIMUTH",
    "ARP_POSE_Q",
    "ARP_POSE_T",
    "Arp23Unit",
    "BRANCH_ANGLE_DEG",
    "DAUGHTER_AXIS",
    "DAUGHTER_RADIAL",
    "DAUGHTER_SEED",
    "JunctionPose",
    "POLARITY",
    "assemble_junction",
    "mother_frame",
]
