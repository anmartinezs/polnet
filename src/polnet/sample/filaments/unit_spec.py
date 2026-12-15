"""One repeat-unit species of a placed helical filament network.

Defines :class:`UnitSpec`, the record that ties a loaded repeat unit to
its registry code and its role in the network.
"""

from dataclasses import dataclass

_UNIT_ROLES = (
    "filament",
    "arp23",
    "decoration",
    "lumen",
)


@dataclass(frozen=True)
class UnitSpec:
    """One repeat unit of a placed network, keyed by list index.

    ``FlmsFactory.create`` returns a ``list[UnitSpec]``; a unit's
    ``mmer_id`` (the id ``Polymer.get_mmer_id`` reports for its
    monomers) is its index in that list. Index 0 is the network's
    filament unit; the others follow in the order the ``.flms`` config
    lists them (for example the actin build's Arp2/3 complex, or an MT
    build's decoration species in ``MT_DECORATIONS`` order).

    Attributes:
        unit (object): The loaded footprint, exposing ``.tomo`` and
            ``.vtp``: an :class:`~.mt.MTDimer`, a
            :class:`~.footprint_unit.FootprintUnit`, an
            :class:`~.actin.subunit.ActinSubunit` or an
            :class:`~.actin.arp23.Arp23Unit`.
        code (str): Registry code the unit was loaded from; must be
            non-empty.
        role (str): One of ``"filament"``, ``"arp23"``,
            ``"decoration"`` or ``"lumen"``; tells
            ``sample.add_helicoidal_network`` how to commit the
            species (type key, model name, count).

    Raises:
        ValueError: At construction, if ``code`` is empty or ``role``
            is not one of the four roles.
    """

    unit: object
    code: str
    role: str

    def __post_init__(self) -> None:
        """Check that ``code`` is non-empty and ``role`` is known."""
        if not self.code:
            raise ValueError("code must be non-empty.")
        if self.role not in _UNIT_ROLES:
            raise ValueError(f"role must be one of {_UNIT_ROLES}.")
