"""Overlap-tolerance value object shared by the filament networks.

Defines :class:`OverlapTolerance`, a frozen dataclass carrying the
three overlap-fraction tolerances a filament network needs: one for
:meth:`~polnet.sample.polymers.polymer.Polymer.overlap_polymer`
(same polymer), one for
:meth:`~polnet.sample.polymers.monomer.Monomer.overlap_net` (other
polymers in the network), and one for
:meth:`~polnet.sample.polymers.monomer.Monomer.overlap_voi` (the
VOI boundary). ``NetMT`` and ``NetHelixFiberB`` accept
either a plain float or an :class:`OverlapTolerance` for their
``over_tolerance`` argument, via :meth:`OverlapTolerance.coerce`, and
route ``.intra`` / ``.inter`` / ``.boundary`` to the matching test.
"""

import numbers
from dataclasses import dataclass
from typing import TYPE_CHECKING

if TYPE_CHECKING:  # annotations only
    from typing import Self


def _check_fraction(name: str, value: float) -> None:
    """Raise ``ValueError`` if ``value`` is below 0 or above 1.

    Args:
        name (str): Field name, used only in the error message.
        value (float): Candidate overlap-fraction tolerance.

    Raises:
        ValueError: If ``value`` is below 0 or above 1.
    """
    if value < 0.0 or value > 1.0:
        raise ValueError(f"{name} must be in [0, 1], got {value}.")


@dataclass(frozen=True)
class OverlapTolerance:
    """The three overlap tolerances of a filament network.

    Each one is a fraction of the surface vertices of a unit, in [0, 1]
    with both ends allowed. The overlap tests reject a unit only when
    the fraction they measure is strictly above the tolerance: at 0 a
    single overlapping vertex is enough, and at 1 the test rejects
    nothing. The fields are stored as given.

    Attributes:
        intra (float): Tolerance between the units of one polymer, on
            the fraction of a placed unit's surface vertices that lie
            inside the candidate unit, as ``Polymer.overlap_polymer``
            and ``Monomer.overlap_mmer`` measure it.
        inter (float): Tolerance against the polymers already in the
            network, on the fraction of a placed unit's surface vertices
            that lie inside the candidate, as ``Monomer.overlap_net``
            measures it.
        boundary (float): Tolerance on the fraction of the candidate's
            surface vertices that fall outside the VOI, as
            ``Monomer.overlap_voi`` measures it.

    Raises:
        ValueError: If a field is below 0 or above 1.
    """

    intra: float
    inter: float
    boundary: float

    def __post_init__(self) -> None:
        """Check that the three fractions are in [0, 1]."""
        _check_fraction("intra", self.intra)
        _check_fraction("inter", self.inter)
        _check_fraction("boundary", self.boundary)

    @classmethod
    def uniform(cls, tau: float) -> "Self":
        """Build a tolerance with one value on the three fields.

        Args:
            tau (float): The fraction, in [0, 1], stored as ``float(tau)``.

        Returns:
            OverlapTolerance: An instance whose ``intra``, ``inter`` and
            ``boundary`` are all ``float(tau)``.

        Raises:
            ValueError: If ``tau`` is below 0 or above 1.
        """
        tau = float(tau)
        return cls(intra=tau, inter=tau, boundary=tau)

    @classmethod
    def coerce(cls, value: "OverlapTolerance | float") -> "OverlapTolerance":
        """Return a tolerance from an instance or from a plain number.

        Args:
            value (OverlapTolerance | float): An instance, returned as it
                is, or a real number (``numbers.Real``), which goes to
                :meth:`uniform` as a float.

        Returns:
            OverlapTolerance: ``value`` itself, or
            ``uniform(float(value))`` for a number.

        Raises:
            TypeError: If ``value`` is neither of the two; a string that
                holds a number is refused as well.
            ValueError: If ``value`` is a number below 0 or above 1.
        """
        if isinstance(value, cls):
            return value
        if isinstance(value, numbers.Real):
            return cls.uniform(float(value))
        raise TypeError(
            "over_tolerance must be an OverlapTolerance instance or "
            f"a real number, got {type(value).__name__}."
        )
