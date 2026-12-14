"""Arp2/3 complex density loaded from a density array.

Defines :class:`Arp23Unit`, the rigid Arp2/3 complex stamped once per
actin branch junction by
:class:`~polnet.sample.filaments.actin.network.NetHelixFiberB`.

The normalise/isosurface pipeline is protein-agnostic and is
inherited from
:class:`~polnet.sample.filaments.footprint_unit.FootprintUnit`. The
input array is normally a template registry footprint
(:func:`polnet.templates.cache.footprint`). Only the *local-frame
contract* differs, and that contract lives with the caller, not the
loader:

Local frame convention (frame T)::

    frame T: 7TPT's deposited orientation; no rotation is applied
        when the footprint is baked.
    origin:  the complex's mass-weighted centroid, at the box centre.

Unlike :class:`~polnet.sample.filaments.actin.subunit.ActinSubunit`,
the complex has no helical axis of its own, so there is no "radial"
or "axial" direction baked into the map. The rotation from T to the
canonical frame S of the mother subunit, in which the junction is
assembled, is the fitted constant ``ARP_POSE_Q`` (``arp23/geom.py``).
:class:`~polnet.sample.filaments.actin.network.NetHelixFiberB`
applies it at placement time, not this loader.
"""

from ...footprint_unit import FootprintUnit


class Arp23Unit(FootprintUnit):
    """Arp2/3 complex loaded from a density array.

    See the module docstring for the local-frame contract. The
    ``__init__`` signature, the validation and the :attr:`tomo`,
    :attr:`vtp`, :attr:`v_size` and :attr:`mmer_iso` properties are
    those of :class:`FootprintUnit`, to which ``tomo`` is passed.
    """
