"""Microtubule lattice defects: interior holes in the site grid.

Contains :class:`HoleSpec`, the Poisson model of rectangular holes
(missing dimers); :func:`draw_holes`, which draws the rectangles; and
:func:`hole_mask`, which combines them with the per-PF dimer counts,
the ragged plus end, into one boolean site-survival mask. The module
needs no VOI or VTK.
"""

from dataclasses import dataclass
from typing import TYPE_CHECKING

import numpy as np

if TYPE_CHECKING:  # annotations only
    from types import ModuleType

    import numpy.typing as npt


@dataclass(frozen=True)
class HoleSpec:
    """Hole-defect model: a Poisson field of rectangular gaps.

    ``rate_per_um == 0`` is the inactive marker (:attr:`is_active`).

    Attributes:
        rate_per_um (float): Expected number of holes per micron of axial
            length. Must be >= 0.
        n_pf_range (tuple[int, int]): Inclusive ``(lo, hi)`` range for the
            width of a hole in protofilaments, ints with ``1 <= lo <= hi``.
        n_dimer_range (tuple[int, int]): Inclusive ``(lo, hi)`` range for the
            height of a hole in dimers, with the same constraints.

    Raises:
        ValueError: On construction, if ``rate_per_um < 0`` or a range
            is not a pair of ints with ``1 <= lo <= hi``.
    """

    rate_per_um: float = 0.0
    n_pf_range: tuple[int, int] = (1, 1)
    n_dimer_range: tuple[int, int] = (1, 1)

    def __post_init__(self) -> None:
        if self.rate_per_um < 0.0:
            raise ValueError("rate_per_um must be >= 0.")
        _validate_range(self.n_pf_range, "n_pf_range")
        _validate_range(self.n_dimer_range, "n_dimer_range")

    @property
    def is_active(self) -> bool:
        """True if ``rate_per_um > 0``; a zero rate draws no holes."""
        return self.rate_per_um > 0.0


def _validate_range(rng: tuple[int, int], name: str) -> None:
    """Raise ValueError unless ``rng`` is a pair of ints, 1 <= lo <= hi."""
    if len(rng) != 2:
        raise ValueError(f"{name} must be a pair (lo, hi).")
    lo, hi = rng
    int_types = (int, np.integer)
    if not (isinstance(lo, int_types) and isinstance(hi, int_types)):
        raise ValueError(f"{name} must contain ints.")
    if not (1 <= lo <= hi):
        raise ValueError(f"{name} must satisfy 1 <= lo <= hi.")


def draw_holes(
    n_pf: int,
    max_n: int,
    axial_len_A: float,
    spec: HoleSpec,
    rng: "np.random.Generator | ModuleType | None" = None,
) -> list[tuple[int, int, int, int]]:
    """Draw hole rectangles over an ``n_pf`` by ``max_n`` site grid.

    The number of holes is Poisson with mean ``spec.rate_per_um`` per
    micron of ``axial_len_A``. Each hole is a rectangle of PFs by
    dimers, with width and height drawn uniformly from
    ``spec.n_pf_range`` and ``spec.n_dimer_range``, anchored at a
    uniformly random site. An inactive ``spec`` draws nothing.

    Args:
        n_pf (int): Number of protofilaments, at least 1.
        max_n (int): Number of dimer sites along the longest PF, at
            least 1.
        axial_len_A (float): Axial length spanned by the lattice, in A,
            for the Poisson mean. At least 0.
        spec (HoleSpec): Hole model.
        rng (np.random.Generator | ModuleType | None): Object with
            ``poisson(lam)`` and ``random(size)``, a generator or the
            ``numpy.random`` module. ``None`` uses the global
            ``numpy.random`` module, so ``np.random.seed`` governs the
            draw.

    Returns:
        list[tuple[int, int, int, int]]: Rectangles as
        ``(pf0, dim0, width_pf, height_dim)``. ``pf0`` and ``dim0`` are valid
        site indices; the rectangle may still extend past ``max_n`` or wrap
        past ``n_pf`` (see :func:`hole_mask`). Empty if ``spec`` is inactive.

    Raises:
        TypeError: If ``spec`` is not a :class:`HoleSpec`.
        ValueError: If ``n_pf < 1``, ``max_n < 1`` or
            ``axial_len_A < 0``.
    """
    if not isinstance(spec, HoleSpec):
        raise TypeError("spec must be a HoleSpec instance.")
    if n_pf < 1:
        raise ValueError("n_pf must be >= 1.")
    if max_n < 1:
        raise ValueError("max_n must be >= 1.")
    if axial_len_A < 0.0:
        raise ValueError("axial_len_A must be >= 0.")

    if not spec.is_active:
        return []

    if rng is None:
        rng = np.random

    # The draw order is fixed, so a seed reproduces the holes: the count
    # (A to micron: 1e4), then per hole one rng.random(4) for the
    # anchor PF, the anchor dimer, the width and the height.
    count = int(rng.poisson(spec.rate_per_um * axial_len_A / 1e4))

    pf_lo, pf_hi = spec.n_pf_range
    dim_lo, dim_hi = spec.n_dimer_range

    holes = []
    for _ in range(count):
        u = rng.random(4)
        # The min() guards the u == 1.0 edge that random() excludes.
        pf0 = min(int(np.floor(u[0] * n_pf)), n_pf - 1)
        dim0 = min(int(np.floor(u[1] * max_n)), max_n - 1)
        width = pf_lo + int(np.floor(u[2] * (pf_hi - pf_lo + 1)))
        height = dim_lo + int(np.floor(u[3] * (dim_hi - dim_lo + 1)))
        holes.append((pf0, dim0, width, height))
    return holes


def hole_mask(
    n_pf: int,
    n_dimers_per_pf: "npt.ArrayLike",
    dimer_step_A: float,
    spec: HoleSpec,
    rng: "np.random.Generator | ModuleType | None" = None,
) -> np.ndarray:
    """Build the boolean site-survival mask for one microtubule.

    The mask starts as the end mask:
    True where ``j < n_dimers_per_pf[i]``
    for PF ``i`` and dimer ``j``,
    which encodes the ragged plus end.
    The rectangles of :func:`draw_holes` are then
    punched out. PF indices wrap around the seam and dimer indices are
    clipped to the grid, so a hole near the plus end never turns on a
    site beyond the length of its PF, and overlapping holes merge.

    Args:
        n_pf (int): Number of protofilaments, at least 1.
        n_dimers_per_pf (npt.ArrayLike): Dimer count of each PF, of
            length ``n_pf``, ints of at least 1.
        dimer_step_A (float): Axial rise per dimer in A,
            greater than 0. With ``max(n_dimers_per_pf)`` it gives the
            axial length for the Poisson mean of the holes.
        spec (HoleSpec): Hole model, passed to :func:`draw_holes`.
        rng (np.random.Generator | ModuleType | None): Passed to
            :func:`draw_holes`.

    Returns:
        np.ndarray: Boolean mask of shape ``(n_pf, max(n_dimers_per_pf))``;
        True where the site survives.

    Raises:
        ValueError: If ``n_pf < 1``, ``n_dimers_per_pf`` does not have
            length ``n_pf``, has a non-integer dtype or an entry
            below 1, or ``dimer_step_A <= 0``.
        TypeError: If ``spec`` is not a :class:`HoleSpec`, raised by
            :func:`draw_holes`.
    """
    if n_pf < 1:
        raise ValueError("n_pf must be >= 1.")
    n_dimers_per_pf = np.asarray(n_dimers_per_pf)
    if n_dimers_per_pf.shape != (n_pf,):
        raise ValueError("n_dimers_per_pf must have length n_pf.")
    if not np.issubdtype(n_dimers_per_pf.dtype, np.integer):
        raise ValueError("n_dimers_per_pf entries must be ints.")
    if np.any(n_dimers_per_pf < 1):
        raise ValueError("n_dimers_per_pf entries must be >= 1.")
    if dimer_step_A <= 0.0:
        raise ValueError("dimer_step_A must be > 0.")

    max_n = int(n_dimers_per_pf.max())
    mask = np.arange(max_n)[np.newaxis, :] < n_dimers_per_pf[:, np.newaxis]

    axial_len_A = max_n * dimer_step_A
    holes = draw_holes(n_pf, max_n, axial_len_A, spec, rng=rng)
    for pf0, dim0, width, height in holes:
        dim_from = max(dim0, 0)
        dim_to = min(dim0 + height, max_n)
        if dim_to <= dim_from:
            continue
        for k in range(width):
            pf = (pf0 + k) % n_pf
            mask[pf, dim_from:dim_to] = False

    return mask
