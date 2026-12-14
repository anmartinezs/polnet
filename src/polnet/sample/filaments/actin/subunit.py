"""Actin subunit density and surface loaded from a density array.

Defines :class:`ActinSubunit`, the repeat unit stamped along an actin
filament by :class:`~polnet.sample.filaments.actin.filament.HelixFiber`.

The normalise/isosurface pipeline is protein-agnostic and is
inherited from
:class:`~polnet.sample.filaments.footprint_unit.FootprintUnit`. The
input array is normally a template registry footprint
(:func:`polnet.templates.cache.footprint`). Only the *local-frame
contract* differs, and that contract lives with the caller, not the
loader:

Local frame convention (what the input array is assumed to follow)::

    local +z: filament (helical) axis
    origin:   ON the axis, at the subunit's axial centre

The unit is a **single** actin subunit, stamped once per helical step
(27.77 A rise, -166.62 deg twist, set by ``HX_MZ_LEN`` and
``ACT_TWIST_DEG``). The origin is where the helical axis crosses the
subunit's axial centre, *not* the subunit centroid, which sits ~15.8 A
off-axis. ``HelixFiber`` places each unit's box centre onto the
filament curve and spins it about the local tangent, so a
centroid-centred map would stamp every subunit onto the axis and
build a rod instead of a helix. The registry entry's ``local_frame``
puts the origin on such an axis-centred box.

If the array's axis is not already +z, the fix belongs in the
template registry's ``local_frame``, not in a ``.flms`` key.
"""

from ..footprint_unit import FootprintUnit


class ActinSubunit(FootprintUnit):
    """Actin subunit loaded from a density array.

    See the module docstring for the local-frame contract. The
    ``__init__`` signature, the validation and the :attr:`tomo`,
    :attr:`vtp`, :attr:`v_size` and :attr:`mmer_iso` properties are
    those of :class:`FootprintUnit`, to which ``tomo`` is passed.
    """
