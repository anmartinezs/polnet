"""Polymers sub-package: abstract chain and network primitives.

Re-exports :class:`Monomer`, :class:`Polymer`, :class:`Network`, and
:class:`OverlapTolerance` as the shared building blocks for all
polymer-like structures in PolNet (filaments, proteins, etc.).
"""

from .monomer import Monomer
from .network import Network
from .polymer import Polymer
from .tolerance import OverlapTolerance

__all__ = [
    "Monomer",
    "Polymer",
    "Network",
    "OverlapTolerance",
]
