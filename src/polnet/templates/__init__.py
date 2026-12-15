"""Atomistic template registry and atom loader.

A template is an mmCIF structure file plus a registry entry pinning
its local frame (:class:`~polnet.templates.registry.LocalFrame`) and,
for membrane proteins, its membrane alignment
(:class:`~polnet.templates.registry.MembraneSpec`).
:func:`~polnet.templates.atoms.load`, exported here as ``load_atoms``,
turns a validated :class:`~polnet.templates.registry.TemplateEntry`
into an :class:`~polnet.templates.atoms.AtomSet`.
The on-disk atoms/footprint cache lives in :mod:`polnet.templates.cache`
(:func:`~polnet.templates.cache.atoms`,
:func:`~polnet.templates.cache.footprint`); it is not re-exported
here because it imports :mod:`polnet.render.density`, which would
otherwise pull the renderer into this package's initialisation.
"""

from .atoms import AtomSet
from .atoms import load as load_atoms
from .registry import (
    LocalFrame,
    MembraneSpec,
    Registry,
    TemplateEntry,
    write_registry,
)

__all__ = [
    "Registry",
    "TemplateEntry",
    "LocalFrame",
    "MembraneSpec",
    "write_registry",
    "AtomSet",
    "load_atoms",
]
