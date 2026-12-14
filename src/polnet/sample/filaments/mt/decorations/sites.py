"""Microtubule decoration site geometry: eligible lattice locations.

Contains :func:`dimer_sites`, which selects the monomers of a host
microtubule where a decoration species can sit, and
:func:`lumen_sites`, which draws the poses of luminal particles. The
module needs no VOI or VTK.
"""

from typing import TYPE_CHECKING

import numpy as np

if TYPE_CHECKING:  # annotations only
    from types import ModuleType

    import numpy.typing as npt


def dimer_sites(
    site: str,
    pf_idx: "npt.ArrayLike",
    dim_idx: "npt.ArrayLike",
    site_mask: "npt.ArrayLike",
) -> np.ndarray:
    """Monomer indices eligible for one decoration species.

    ``pf_idx`` and ``dim_idx`` are the lattice indices of the lattice
    monomers of an
    :class:`~polnet.sample.filaments.mt.polymer.MTPolymer`, one entry
    per surviving site, and ``site_mask`` is the boolean mask applied
    to its lattice. With ``site == "dimer"`` every monomer is a site.
    With ``site == "vertex"``, monomer ``k`` at
    ``(i, j) = (pf_idx[k], dim_idx[k])`` is a site
    if ``i <= n_pf - 2``, ``j <= max_n - 2``
    and ``site_mask`` is True at ``(i, j + 1)``, ``(i + 1, j)`` and
    ``(i + 1, j + 1)``.

    Args:
        site (str): Attachment site, ``"dimer"`` or ``"vertex"``.
        pf_idx (npt.ArrayLike): PF index of each monomer, shape ``(K,)``,
            ints of at least 0.
        dim_idx (npt.ArrayLike): Dimer index of each monomer, shape
            ``(K,)``, ints of at least 0.
        site_mask (npt.ArrayLike): Boolean site mask,
            shape ``(n_pf, max_n)``.

    Returns:
        np.ndarray: Int indices ``k`` of the eligible monomers, sorted by
        ``(pf_idx[k], dim_idx[k])``.

    Raises:
        ValueError: If ``site`` is not ``"dimer"`` or ``"vertex"``, if
            ``pf_idx`` and ``dim_idx`` are not 1-D arrays of the same
            shape, if ``site_mask`` is not a 2-D boolean array, if an
            index falls outside ``site_mask``, or if ``site_mask`` is
            False at some ``(pf_idx[k], dim_idx[k])``.
    """
    if site not in ("dimer", "vertex"):
        raise ValueError(f'site must be "dimer" or "vertex", got {site!r}.')

    pf_idx = np.asarray(pf_idx)
    dim_idx = np.asarray(dim_idx)
    if pf_idx.ndim != 1 or dim_idx.shape != pf_idx.shape:
        raise ValueError(
            "pf_idx and dim_idx must be 1-D arrays of the same shape."
        )

    site_mask = np.asarray(site_mask)
    if site_mask.ndim != 2 or site_mask.dtype != np.bool_:
        raise ValueError("site_mask must be a 2-D boolean array.")
    n_pf, max_n = site_mask.shape

    if pf_idx.size:
        if (
            np.any(pf_idx < 0)
            or np.any(pf_idx >= n_pf)
            or np.any(dim_idx < 0)
            or np.any(dim_idx >= max_n)
        ):
            raise ValueError("pf_idx/dim_idx fall outside site_mask.")
        if not np.all(site_mask[pf_idx, dim_idx]):
            raise ValueError(
                "every (pf_idx[k], dim_idx[k]) must be True in site_mask."
            )

    order = np.lexsort((dim_idx, pf_idx))

    if site == "dimer":
        return order

    # A vertex site needs its B-lattice neighbours, which are absent
    # across the seam PF and past the last dimer of a PF. A ragged PF
    # or a hole is False in site_mask, so the mask check covers them.
    i = pf_idx[order]
    j = dim_idx[order]
    eligible = (i <= n_pf - 2) & (j <= max_n - 2)
    idx = np.flatnonzero(eligible)
    ok = np.zeros(order.shape, dtype=bool)
    ok[idx] = (
        site_mask[i[idx], j[idx] + 1]
        & site_mask[i[idx] + 1, j[idx]]
        & site_mask[i[idx] + 1, j[idx] + 1]
    )
    return order[ok]


def lumen_sites(
    axial_s: "npt.ArrayLike",
    n_pf: int,
    radius: float,
    wall_half_A: float,
    bounding_radius_A: "npt.ArrayLike",
    rng: "np.random.Generator | ModuleType | None" = None,
) -> tuple[np.ndarray, np.ndarray]:
    """Site poses for luminal particles, in the lattice-local frame.

    Each axial position gets a place on the inner wall at the azimuth
    of a random protofilament (PF) and a uniformly random orientation.
    The frame has ``+z`` along the axis and ``s = 0`` at the minus end.
    The radial distance is
    ``rho = max(radius - wall_half_A - bounding_radius_A, 0)``,
    so an oversized particle is centred on the axis;
    the host-dimer overlap test then decides whether it fits.
    The azimuth is ``2 pi floor(u * n_pf) / n_pf`` and the position
    ``(rho cos(azimuth), rho sin(azimuth), s)``. Nothing is drawn for
    an empty ``axial_s``.

    Args:
        axial_s (npt.ArrayLike): Axial positions in A, shape
            ``(m,)``, as drawn by :func:`.occupancy.lumen_positions`.
        n_pf (int): Number of protofilaments, at least 1.
        radius (float): Dimer-centroid radius in A
            (``MTLatticeParams.radius``), greater than 0.
        wall_half_A (float): Half the radial extent of the dimer
            surface along local ``+x`` in A, at least 0.
        bounding_radius_A (npt.ArrayLike): Bounding radius of the
            particle in A, one value or an array broadcastable
            to ``(m,)``, with every entry at least 0.
        rng (np.random.Generator | ModuleType | None): Object with
            ``random(size)``, a generator or the ``numpy.random``
            module. ``None`` uses the global ``numpy.random`` module, so
            ``np.random.seed`` governs the draw.

    Returns:
        tuple[np.ndarray, np.ndarray]: ``(positions, quaternions)``, float
        arrays of shape ``(m, 3)`` and ``(m, 4)``; the quaternions are unit
        quaternions ``(w, x, y, z)``.

    Raises:
        ValueError: If ``axial_s`` is not 1-D, ``n_pf < 1``,
            ``radius <= 0``, ``wall_half_A < 0`` or an entry of
            ``bounding_radius_A`` is negative.
    """
    axial_s = np.asarray(axial_s, dtype=float)
    if axial_s.ndim != 1:
        raise ValueError("axial_s must be a 1-D array.")
    if n_pf < 1:
        raise ValueError("n_pf must be >= 1.")
    if radius <= 0.0:
        raise ValueError("radius must be > 0.")
    if wall_half_A < 0.0:
        raise ValueError("wall_half_A must be >= 0.")

    bounding_radius_A = np.broadcast_to(
        np.asarray(bounding_radius_A, dtype=float), axial_s.shape
    )
    if bounding_radius_A.size and np.any(bounding_radius_A < 0.0):
        raise ValueError("bounding_radius_A entries must be >= 0.")

    m = axial_s.shape[0]
    if m == 0:
        return np.zeros((0, 3), dtype=float), np.zeros((0, 4), dtype=float)

    if rng is None:
        rng = np.random

    rho = np.maximum(radius - wall_half_A - bounding_radius_A, 0.0)

    # The draw order is fixed, so a seed reproduces the poses: u for the
    # azimuths, then v for the orientations.
    u = rng.random(m)
    theta = 2.0 * np.pi * np.floor(u * n_pf) / n_pf
    positions = np.stack(
        (rho * np.cos(theta), rho * np.sin(theta), axial_s), axis=1
    )

    # Uniform random unit quaternion, vectorised from the construction of
    # polnet.utils.affine.gen_rand_unit_quaternion (Kuffner).
    v = rng.random((m, 3))
    s = v[:, 0]
    sigma_1 = np.sqrt(1.0 - s)
    sigma_2 = np.sqrt(s)
    theta_1 = 2.0 * np.pi * v[:, 1]
    theta_2 = 2.0 * np.pi * v[:, 2]
    w = np.cos(theta_2) * sigma_2
    x = np.sin(theta_1) * sigma_1
    y = np.cos(theta_1) * sigma_1
    z = np.sin(theta_2) * sigma_2
    quaternions = np.stack((w, x, y, z), axis=1)

    return positions, quaternions
