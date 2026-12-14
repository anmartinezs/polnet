"""Microtubule decoration specs: the records of the decoration pass.

Contains :class:`DecorationSpec`, one outer-surface decoration species
(a kinesin motor domain, an EB comet, ...), and :class:`LumenSpec`, the
luminal-particle list. Both are frozen records that only validate
their values.
"""

from collections.abc import Sequence
from dataclasses import dataclass


def _validate_float_pair(
    pair: Sequence[float], name: str, lo_bound: float, hi_bound: float
) -> tuple[float, float]:
    """Validate ``pair`` as ``lo_bound <= lo <= hi <= hi_bound``.

    Returns the pair as floats; raises ValueError if it is not valid.
    """
    if len(pair) != 2:
        raise ValueError(f"{name} must be a pair (lo, hi).")
    lo, hi = float(pair[0]), float(pair[1])
    if not (lo_bound <= lo <= hi <= hi_bound):
        raise ValueError(
            f"{name} must satisfy {lo_bound} <= lo <= hi <= {hi_bound}."
        )
    return (lo, hi)


@dataclass(frozen=True)
class DecorationSpec:
    """One outer-surface decoration species.

    Attributes:
        code (str): Registry code of the decoration unit, in the dimer frame.
            Must be non-empty.
        site (str): Attachment site, ``"dimer"`` or ``"vertex"``.
        prob (float): Probability that a given microtubule carries this
            species. Must lie in ``[0, 1]``.
        coverage (tuple[float, float]): ``(lo, hi)`` range the per-microtubule
            stationary occupancy is drawn from, within ``[0, 1]``.
        run (tuple[float, float]): ``(lo, hi)`` range the per-microtubule mean
            run length, in sites, is drawn from; both bounds at least 1.
        gradient_A (float): Axial decay length towards the plus end, in A.
            ``inf``, the default, is a uniform occupancy; a finite value
            must be greater than 0.

    Raises:
        ValueError: On construction, if ``code`` is empty, ``site`` is
            not one of the two values, ``prob`` or a range is out of
            bounds or unordered, or ``gradient_A`` is not positive.
    """

    code: str
    site: str
    prob: float
    coverage: tuple[float, float]
    run: tuple[float, float]
    gradient_A: float = float("inf")

    def __post_init__(self) -> None:
        if not self.code:
            raise ValueError("code must be non-empty.")
        if self.site not in ("dimer", "vertex"):
            raise ValueError('site must be "dimer" or "vertex".')
        if not (0.0 <= self.prob <= 1.0):
            raise ValueError("prob must be in [0, 1].")
        object.__setattr__(
            self,
            "coverage",
            _validate_float_pair(self.coverage, "coverage", 0.0, 1.0),
        )
        object.__setattr__(
            self,
            "run",
            _validate_float_pair(self.run, "run", 1.0, float("inf")),
        )
        if not (self.gradient_A > 0.0):
            raise ValueError("gradient_A must be > 0 (inf means uniform).")


@dataclass(frozen=True)
class LumenSpec:
    """The luminal-particle list.

    Attributes:
        codes (tuple[str, ...]): Registry codes of the luminal particle
            species, in any frame. A non-empty tuple of non-empty strings.
        prob (float): Probability that a given microtubule carries luminal
            particles. Must lie in ``[0, 1]``.
        density (tuple[float, float]): ``(lo, hi)`` range of particles per
            1000 A of axis, with ``0 <= lo <= hi``.
        min_gap_A (float): Minimum centre-to-centre distance between particles,
            in A. At least 0.

    Raises:
        ValueError: On construction, if ``codes`` is empty or has an
            empty entry, ``prob`` is outside ``[0, 1]``, ``density``
            is not an ordered non-negative pair, or ``min_gap_A`` is
            negative.
    """

    codes: tuple[str, ...]
    prob: float
    density: tuple[float, float]
    min_gap_A: float

    def __post_init__(self) -> None:
        if len(self.codes) == 0:
            raise ValueError("codes must be non-empty.")
        if any(not c for c in self.codes):
            raise ValueError("codes entries must be non-empty.")
        if not (0.0 <= self.prob <= 1.0):
            raise ValueError("prob must be in [0, 1].")
        if len(self.density) != 2:
            raise ValueError("density must be a pair (lo, hi).")
        lo, hi = self.density
        if not (0.0 <= lo <= hi):
            raise ValueError("density must satisfy 0 <= lo <= hi.")
        if self.min_gap_A < 0.0:
            raise ValueError("min_gap_A must be >= 0.")
