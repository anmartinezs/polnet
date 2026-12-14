"""Microtubule dimer density and surface loaded from a density array.

Defines :class:`MTDimer`, which normalises a single tubulin-dimer density
array (normally a template registry footprint, see
:func:`polnet.templates.cache.footprint`), builds a matching VTK surface,
and exposes both in the local frame used by
:mod:`polnet.sample.filaments.mt.lattice`:

* local +x: radial (MT-exterior-facing face)
* local +y: tangential (right-handed)
* local +z: alpha-beta long axis

The input array is assumed to already follow this convention. An
orientation fix for a source with a different axis assignment belongs in
the ``local_frame`` of the template registry.
"""

from ..footprint_unit import FootprintUnit


class MTDimer(FootprintUnit):
    """Tubulin dimer loaded from a density array.

    The constructor, its validation and the ``tomo``, ``vtp``, ``v_size``
    and ``mmer_iso`` properties are those of
    :class:`~polnet.sample.filaments.footprint_unit.FootprintUnit`. The
    density array is expected in the local frame of the module docstring.
    """

    @property
    def radial_half_extent_A(self) -> float:
        """Inward extent of the dimer surface along local ``+x`` (A).

        It is the distance from the dimer centroid, which sits at the
        lattice radius, to the inner (``-x``) face of the surface. The
        lumen placement subtracts it, with the radius of a particle, from
        the lattice radius to keep the particle clear of the tubulin wall.
        """
        # Not half the full x extent: C-terminal tails grow the surface on
        # the +x (exterior) side only, which would deepen the inset.
        b = self.vtp.GetBounds()
        return -b[0]
