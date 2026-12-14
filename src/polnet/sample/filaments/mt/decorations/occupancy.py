"""Microtubule decoration occupancy: gradient weight and run-length chain.

Contains :func:`site_weights`, the axial gradient weight of each site;
:func:`occupancy_along_pf`, the occupied/empty chain along a
protofilament (PF); and :func:`lumen_positions`, the axial positions of
luminal particles. The module needs no VOI or VTK.
"""

from typing import TYPE_CHECKING

import numpy as np

if TYPE_CHECKING:  # annotations only
    from types import ModuleType

    import numpy.typing as npt


def site_weights(
    dim_idx: "npt.ArrayLike",
    dimer_step: float,
    s_max: float,
    gradient_A: float,
) -> np.ndarray:
    """Per-site axial gradient weight, largest at the plus end.

    For site ``k`` at dimer index ``dim_idx[k]`` the axial position is
    ``s_k = dim_idx[k] * dimer_step`` and the weight is
    ``exp(-(s_max - s_k) / gradient_A)``: 1 at ``s_max`` and
    decaying away from the plus end. ``gradient_A == inf`` gives all
    ones.

    Args:
        dim_idx (npt.ArrayLike): Dimer index of each site, an integer
            array of any shape.
        dimer_step (float): Axial rise per dimer in A.
        s_max (float): Axial position of the last site of the longest
            PF, in A, ``(max(n_dimers_per_pf) - 1) * dimer_step``.
        gradient_A (float): Axial decay length in A; ``inf``
            for a uniform weight.

    Returns:
        np.ndarray: Float weights with the shape of ``dim_idx``.
    """
    dim_idx = np.asarray(dim_idx)
    if dim_idx.size == 0:
        return np.zeros(dim_idx.shape, dtype=float)
    if not np.isfinite(gradient_A):
        return np.ones(dim_idx.shape, dtype=float)
    s_k = dim_idx.astype(float) * dimer_step
    return np.exp(-(s_max - s_k) / gradient_A)


def occupancy_along_pf(
    n_sites: int,
    coverage: float,
    run: float,
    weights: "npt.ArrayLike",
    rng: "np.random.Generator | ModuleType | None" = None,
) -> np.ndarray:
    """Draw the occupied/empty chain along one protofilament.

    The chain is a two-state Markov chain with target occupancy
    ``p_k = coverage * weights[k]`` at site ``k`` and requested mean
    run length ``run``. Runs are lengthened, never shortened, when
    ``coverage`` is too high for ``run``.

    Args:
        n_sites (int): Number of sites along the PF; at least 0.
        coverage (float): Target occupancy, in ``[0, 1]``.
        run (float): Requested mean run length in sites; at least 1.
        weights (npt.ArrayLike): Gradient weight of each site from
            :func:`site_weights`, shape ``(n_sites,)``, entries in
            ``[0, 1]``.
        rng (np.random.Generator | ModuleType | None): Object with
            ``random(size)``, a generator or the ``numpy.random``
            module. ``None`` uses the global ``numpy.random`` module, so
            ``np.random.seed`` governs the draw.

    Returns:
        np.ndarray: Boolean occupancy, shape ``(n_sites,)``.

    Raises:
        ValueError: If ``coverage`` is outside ``[0, 1]``, ``run < 1``,
            ``weights`` does not have shape ``(n_sites,)`` or has an
            entry outside ``[0, 1]``.
    """
    if not (0.0 <= coverage <= 1.0):
        raise ValueError("coverage must be in [0, 1].")
    if run < 1.0:
        raise ValueError("run must be >= 1.")
    weights = np.asarray(weights, dtype=float)
    if weights.shape != (n_sites,):
        raise ValueError("weights must have shape (n_sites,).")
    if weights.size and (weights.min() < 0.0 or weights.max() > 1.0):
        raise ValueError("weights entries must be in [0, 1].")

    if n_sites == 0:
        return np.zeros(0, dtype=bool)

    if rng is None:
        rng = np.random

    # One rng.random(n_sites) call, consumed in PF order, so a seed
    # reproduces the chain. Site 0 is occupied if u[0] < p[0]. After an
    # occupied site, the next one stays occupied if u[k] >= a[k]; after
    # an empty site, it becomes occupied if u[k] < b[k].
    # a = 1 / L is the occupied-to-empty probability, with
    # L = max(run, p / (1 - p)) (a = 0 where p = 1). b = a * p / (1 - p)
    # is the empty-to-occupied probability (b = 1 where p = 1), so that
    # for a constant p the stationary occupancy is p.
    p = coverage * weights
    u = rng.random(n_sites)

    full = p >= 1.0
    odds = np.zeros(n_sites, dtype=float)
    odds[~full] = p[~full] / (1.0 - p[~full])
    odds[full] = np.inf

    length = np.maximum(run, odds)
    finite = np.isfinite(length)
    a = np.zeros(n_sites, dtype=float)
    a[finite] = 1.0 / length[finite]

    b = np.zeros(n_sites, dtype=float)
    b[full] = 1.0
    b[~full] = a[~full] * odds[~full]

    occupied = np.zeros(n_sites, dtype=bool)
    occupied[0] = u[0] < p[0]
    for k in range(1, n_sites):
        if occupied[k - 1]:
            occupied[k] = u[k] >= a[k]
        else:
            occupied[k] = u[k] < b[k]

    return occupied


def lumen_positions(
    length_A: float,
    density: float,
    min_gap_A: float,
    rng: "np.random.Generator | ModuleType | None" = None,
) -> np.ndarray:
    """Draw a hard-core axial point process of luminal particles.

    The number of candidates is Poisson with mean
    ``density * length_A / 1000``. They are placed uniformly on
    ``[0, length_A]``, sorted, and kept greedily: the first is kept,
    and each later one only if it is at least ``min_gap_A`` beyond the
    last kept one. A rejected candidate is dropped, not redrawn.

    Args:
        length_A (float): Axial window length in A; if it is 0
            or less, nothing is placed.
        density (float): Mean number of particles per 1000 A of
            axis; at least 0.
        min_gap_A (float): Minimum distance between kept positions,
            in A; at least 0.
        rng (np.random.Generator | ModuleType | None): Object with
            ``poisson(lam)`` and ``random(size)``, a generator or the
            ``numpy.random`` module. ``None`` uses the global
            ``numpy.random`` module, so ``np.random.seed`` governs the
            draw.

    Returns:
        np.ndarray: Kept axial positions in A from ``s = 0``,
        ascending, shape ``(m,)``.

    Raises:
        ValueError: If ``density < 0`` or ``min_gap_A < 0``.
    """
    if density < 0.0:
        raise ValueError("density must be >= 0.")
    if min_gap_A < 0.0:
        raise ValueError("min_gap_A must be >= 0.")

    if length_A <= 0.0:
        return np.zeros(0, dtype=float)

    if rng is None:
        rng = np.random

    n = rng.poisson(density * length_A / 1000.0)
    if n == 0:
        return np.zeros(0, dtype=float)

    candidates = np.sort(rng.random(n) * length_A)

    kept = [candidates[0]]
    for s in candidates[1:]:
        if s - kept[-1] >= min_gap_A:
            kept.append(s)

    return np.asarray(kept, dtype=float)
