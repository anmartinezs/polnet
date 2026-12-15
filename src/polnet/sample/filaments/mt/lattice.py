"""Microtubule surface lattice geometry.

Pure geometry, with no VOI, no VTK and no density stamping. Contains the
lattice parameters (:class:`MTLatticeParams`), the per-protofilament curl
(:class:`PFCurl`, :class:`PFPath`), the whole-MT bend (:class:`MTBend`,
:func:`apply_mt_bend`) and :func:`mt_transforms`, which returns the position
and orientation frame of every dimer of a multi-start helical lattice.

Each protofilament is a planar meridian curve (rho, z) whose tangent angle
psi evolves under a curvature profile kappa(s). The azimuth theta(s) is
attached on top: it follows the macroscopic supertwist while the lateral
bonds are intact and freezes at the curl onset.

The S-start lateral helix is left-handed, as in real microtubules:
protofilament i+1 (the counter-clockwise neighbour in azimuth, viewed from
+z) sits lower along z than protofilament i (see
:attr:`MTLatticeParams.lat_rise`). The helical parameters of 6DPV, an
azimuth of -25.766 deg per +8.754 A of rise, have this same sign
(Chrétien and Wade 1991; Zhang, LaFrance and Nogales 2018). The
macroscopic supertwist (:attr:`MTLatticeParams.st_hand`) is a separate
effect with its own sign.

The whole-MT bend is applied after the straight cylinder is built: the
cylinder axis is mapped onto a planar arc in the (z_hat, n_hat(phi))-plane
under a half-cosine curvature profile, and each cross-section is moved as a
rigid rotation around the out-of-plane binormal. Curl and bend are
independent: the bend does not enter the per-protofilament meridian frame.
"""

from dataclasses import dataclass
from collections.abc import Sequence
from typing import TYPE_CHECKING

import numpy as np
from scipy.integrate import cumulative_trapezoid

if TYPE_CHECKING:  # annotations only
    import numpy.typing as npt


@dataclass(frozen=True)
class MTLatticeParams:
    """Geometric parameters of an MT surface lattice.

    All lengths share the same unit (A in PolNet).

    Attributes:
        n_pf (int): Number of protofilaments (N).
        start (int): Helical start number (S); 3 for a 3-start lattice.
        mon_len (float): Monomer longitudinal length (a).
        mon_width (float): Monomer lateral width (w).
        st_pitch (float): Supertwist pitch (P). ``np.inf`` disables it.
        st_hand (int): Supertwist handedness; +1 right, -1 left, 0
            disables it.
    """

    n_pf: int = 14
    start: int = 3
    mon_len: float = 40.0
    mon_width: float = 50.0
    st_pitch: float = 58000.0
    st_hand: int = -1

    @property
    def dimer_step(self) -> float:
        """Longitudinal spacing between dimer centroids along a PF."""
        return 2.0 * self.mon_len

    @property
    def radius(self) -> float:
        """Cylinder radius from lateral packing, ``w / (2 sin(pi/N))``."""
        return self.mon_width / (2.0 * np.sin(np.pi / self.n_pf))

    @property
    def lat_rise(self) -> float:
        """Z offset between adjacent protofilaments, ``S * a / N``.

        Protofilament i+1, the counter-clockwise neighbour in azimuth
        (viewed from +z), sits ``lat_rise`` lower along z than
        protofilament i: the left-handed S-start lateral helix.
        """
        return self.start * self.mon_len / self.n_pf

    @property
    def kappa_super(self) -> float:
        """Signed supertwist rate (radians per unit axial length)."""
        if self.st_hand == 0 or not np.isfinite(self.st_pitch):
            return 0.0
        return np.sign(self.st_hand) * 2.0 * np.pi / self.st_pitch


@dataclass(frozen=True)
class PFCurl:
    """Outward curl applied to the high-arc end of a protofilament.

    The PF is straight (closed lattice) for arc lengths ``s < onset_arc``;
    past the onset the curvature kappa ramps from 0 to ``kappa_max`` over
    ``ramp_length`` via a half-cosine, then stays at ``kappa_max``.

    The defaults describe a straight PF (no curl).

    Attributes:
        onset_arc (float): Arc length at which the curvature starts to
            grow.
        kappa_max (float): Plateau curvature (1/A).
        ramp_length (float): Length over which kappa grows from 0 to
            ``kappa_max``; 0 gives a step at ``onset_arc``.
    """

    onset_arc: float = np.inf
    kappa_max: float = 0.0
    ramp_length: float = 0.0


@dataclass(frozen=True)
class MTBend:
    """Planar centerline bend applied to an entire microtubule.

    It acts one level above :class:`PFCurl`: the lattice is built in a
    local cylindrical frame (by :class:`PFPath`) and then the whole
    lattice is moved onto a planar arc. The tangent angle of the arc grows
    from 0 at the base to ``kappa_max * ramp_length / 2`` at the far end of
    the ramp.

    The MT is straight for arc lengths ``s < onset_arc``; past the
    onset the curvature kappa ramps from 0 to ``kappa_max`` over
    ``ramp_length`` via a half-cosine, then stays at ``kappa_max``.
    The bend plane is spanned by the lattice-local z axis and the
    unit vector ``n_hat = (cos phi, sin phi, 0)``; the rotation axis
    (binormal) is ``b_hat = z_hat x n_hat`` and stays constant along
    the centerline. The bend pivots at ``s = 0``: the base dimer of
    the lattice is unchanged, the tip swings.

    The defaults describe a straight MT (no bend); ``kappa_max == 0.0``
    disables the bend whatever the other fields hold.

    Note:
        ``kappa_max`` is in 1/A. A radius of curvature
        ``1/kappa_max`` below a few thousand A is implausible for
        a real microtubule; no upper bound is enforced.

    Attributes:
        kappa_max (float): Plateau curvature (1/A); 0 disables the
            bend.
        phi (float): Azimuth of the bend direction in the xy-plane
            (radians).
        onset_arc (float): Arc length along the MT at which the ramp
            starts.
        ramp_length (float): Length over which kappa ramps from 0 to
            ``kappa_max`` via a half-cosine; 0 gives a step at
            ``onset_arc``.
    """

    kappa_max: float = 0.0
    phi: float = 0.0
    onset_arc: float = 0.0
    ramp_length: float = 0.0


class PFPath:
    """One protofilament as a planar meridian curve plus azimuth.

    The constructor integrates the planar Frenet equations::

        drho/ds = sin(psi),  dz/ds = cos(psi),  dpsi/ds = kappa(s)

    on a dense arc-length grid and attaches the supertwisted azimuth.
    :meth:`sample` interpolates on that grid, so repeated calls are cheap.

    Args:
        pf_index (int): Index of the protofilament in the ring.
        params (MTLatticeParams): Lattice parameters.
        arc_extent (float): Arc length covered by the grid, above 0.
        curl (PFCurl | None): Curl of this protofilament. ``None`` means
            a straight one.
        n_grid (int): Number of grid points, at least 8.

    Raises:
        ValueError: If ``arc_extent`` is 0 or negative, or ``n_grid`` is
            below 8.
    """

    def __init__(
        self,
        pf_index: int,
        params: MTLatticeParams,
        arc_extent: float,
        curl: PFCurl | None = None,
        n_grid: int = 4096,
    ) -> None:
        if arc_extent <= 0.0:
            raise ValueError("arc_extent must be > 0.")
        if n_grid < 8:
            raise ValueError("n_grid must be >= 8.")
        self.i = int(pf_index)
        self.params = params
        self.curl = curl or PFCurl()
        self._build(float(arc_extent), int(n_grid))

    def _build(self, s_max: float, n_grid: int) -> None:
        """Integrate the path on an ``n_grid``-point grid up to ``s_max``."""
        p, c = self.params, self.curl
        s = np.linspace(0.0, s_max, n_grid)

        if np.isfinite(c.onset_arc) and c.kappa_max != 0.0:
            if c.ramp_length > 0.0:
                u = np.clip((s - c.onset_arc) / c.ramp_length, 0.0, 1.0)
                kappa = c.kappa_max * 0.5 * (1.0 - np.cos(np.pi * u))
            else:
                kappa = np.where(s >= c.onset_arc, c.kappa_max, 0.0)
            kappa = np.where(s < c.onset_arc, 0.0, kappa)
        else:
            kappa = np.zeros_like(s)

        psi = np.concatenate([[0.0], cumulative_trapezoid(kappa, s)])
        dr = np.sin(psi)
        dz = np.cos(psi)
        rho = p.radius + np.concatenate([[0.0], cumulative_trapezoid(dr, s)])
        z_local = np.concatenate([[0.0], cumulative_trapezoid(dz, s)])
        # Left-handed S-start helix (see MTLatticeParams.lat_rise): PF
        # i+1 sits lat_rise LOWER than PF i, hence the minus sign.
        z_world = -self.i * p.lat_rise + z_local

        theta_open = self.i * (2.0 * np.pi / p.n_pf) + p.kappa_super * z_world
        dth_open = p.kappa_super * dz

        if np.isfinite(c.onset_arc) and (s >= c.onset_arc).any():
            j_freeze = int(np.argmax(s >= c.onset_arc))
            theta = np.where(
                s >= c.onset_arc, theta_open[j_freeze], theta_open
            )
            dth = np.where(s >= c.onset_arc, 0.0, dth_open)
        else:
            theta = theta_open
            dth = dth_open

        self._s = s
        self._rho = rho
        self._zw = z_world
        self._psi = psi
        self._theta = theta
        self._dth = dth

    def sample(
        self, s_query: "npt.ArrayLike"
    ) -> tuple[np.ndarray, np.ndarray]:
        """Sample positions and rotation frames along this protofilament.

        Args:
            s_query (npt.ArrayLike): Arc-length positions, shape (M,), at
                which to place dimer centroids. Values outside the grid
                take its end values.

        Returns:
            tuple[np.ndarray, np.ndarray]: ``(positions, rotations)`` where

            * ``positions`` -- (M, 3) array of dimer centroids.
            * ``rotations`` -- (M, 3, 3) array whose columns
              ``[x_hat | y_hat | z_hat]`` map the local dimer frame
              (x radial outward, y tangential, z alpha-to-beta long
              axis) into world coordinates.
        """
        s_q = np.asarray(s_query, dtype=float)
        rho = np.interp(s_q, self._s, self._rho)
        zw = np.interp(s_q, self._s, self._zw)
        psi = np.interp(s_q, self._s, self._psi)
        th = np.interp(s_q, self._s, self._theta)
        dth = np.interp(s_q, self._s, self._dth)

        ct, st = np.cos(th), np.sin(th)
        cp, sp = np.cos(psi), np.sin(psi)

        pos = np.stack([rho * ct, rho * st, zw], axis=1)

        tau_merid = np.stack([sp * ct, sp * st, cp], axis=1)
        x_merid = np.stack([cp * ct, cp * st, -sp], axis=1)
        tangential = np.stack([-st, ct, np.zeros_like(th)], axis=1)
        tau = tau_merid + (rho * dth)[:, None] * tangential
        tau /= np.linalg.norm(tau, axis=1, keepdims=True)

        x_dim = x_merid - np.sum(x_merid * tau, axis=1, keepdims=True) * tau
        x_dim /= np.linalg.norm(x_dim, axis=1, keepdims=True)
        y_dim = np.cross(tau, x_dim)
        return pos, np.stack([x_dim, y_dim, tau], axis=2)


def apply_mt_bend(
    positions: np.ndarray,
    rotations: np.ndarray,
    bend: MTBend,
    n_grid: int = 4096,
) -> tuple[np.ndarray, np.ndarray]:
    """Map the dimers of a straight lattice onto a planar bent centerline.

    For every dimer, with ``s_i = positions[i, 2]`` the straight-lattice
    z coordinate, the centerline ``C(s_i)``, the bend angle
    ``alpha(s_i)`` and the rotation ``R_bend(s_i)`` about the binormal are
    evaluated on a dense grid and interpolated. The cross-section at
    height ``s_i`` is moved rigidly along the centerline::

        p_bent = C(s_i) + R_bend(s_i) @ (p - s_i * z_hat)
        R_bent = R_bend(s_i) @ R

    Args:
        positions (np.ndarray): (K, 3) straight-lattice dimer centroids.
        rotations (np.ndarray): (K, 3, 3) local-to-lattice rotation
            matrices.
        bend (MTBend): Bend specification. With ``kappa_max == 0`` the
            inputs are returned unchanged.
        n_grid (int): Number of integration samples.

    Returns:
        tuple[np.ndarray, np.ndarray]: ``(positions_bent, rotations_bent)``
        where

        * ``positions_bent`` -- (K, 3) bent dimer centroids.
        * ``rotations_bent`` -- (K, 3, 3) bent local-to-lattice
          rotations.
    """
    if bend.kappa_max == 0.0:
        return positions, rotations

    phi = float(bend.phi)
    n_hat = np.array([np.cos(phi), np.sin(phi), 0.0])
    b_hat = np.array([-np.sin(phi), np.cos(phi), 0.0])

    pz = positions[:, 2]
    s_max = float(pz.max()) if pz.size else 0.0
    s_extent = s_max + 1.0
    s = np.linspace(0.0, s_extent, n_grid)

    if bend.ramp_length > 0.0:
        u = np.clip((s - bend.onset_arc) / bend.ramp_length, 0.0, 1.0)
        kappa = bend.kappa_max * 0.5 * (1.0 - np.cos(np.pi * u))
    else:
        kappa = np.where(s >= bend.onset_arc, bend.kappa_max, 0.0)
    kappa = np.where(s < bend.onset_arc, 0.0, kappa)

    alpha = np.concatenate([[0.0], cumulative_trapezoid(kappa, s)])
    cos_a = np.cos(alpha)
    sin_a = np.sin(alpha)
    cz_grid = np.concatenate([[0.0], cumulative_trapezoid(cos_a, s)])
    cn_grid = np.concatenate([[0.0], cumulative_trapezoid(sin_a, s)])

    # The left-handed lateral-helix stagger (MTLatticeParams.lat_rise)
    # can put the base ring's high-index PFs at pz < 0, outside the
    # grid above (which starts at the pivot, s = 0). The lattice is
    # straight before the onset, so for onset_arc >= 0 the closed form
    # applies there: alpha = 0, cz = pz, cn = 0. Only nonnegative pz
    # needs the numerically integrated grid.
    pz_grid_q = np.clip(pz, 0.0, None)
    is_pre = pz < 0.0
    a_i = np.where(is_pre, 0.0, np.interp(pz_grid_q, s, alpha))
    cz_i = np.where(is_pre, pz, np.interp(pz_grid_q, s, cz_grid))
    cn_i = np.where(is_pre, 0.0, np.interp(pz_grid_q, s, cn_grid))

    centerline = np.empty_like(positions)
    centerline[:, 0] = cn_i * n_hat[0]
    centerline[:, 1] = cn_i * n_hat[1]
    centerline[:, 2] = cz_i

    offset = positions.copy()
    offset[:, 2] = 0.0

    ca = np.cos(a_i)[:, None]
    sa = np.sin(a_i)[:, None]
    bxv = np.cross(b_hat, offset)
    bdv = (offset @ b_hat)[:, None]
    offset_rot = offset * ca + bxv * sa + b_hat * bdv * (1.0 - ca)

    positions_bent = centerline + offset_rot

    bx, by, bz = b_hat
    K_x = np.array([[0.0, -bz, by], [bz, 0.0, -bx], [-by, bx, 0.0]])
    K_x2 = K_x @ K_x
    sa3 = np.sin(a_i)[:, None, None]
    ca3 = np.cos(a_i)[:, None, None]
    R_bend = np.eye(3)[None] + sa3 * K_x[None] + (1.0 - ca3) * K_x2[None]
    rotations_bent = np.einsum("kij,kjm->kim", R_bend, rotations)

    return positions_bent, rotations_bent


def _normalize_n_dimers(
    n_dimers: int | Sequence[int] | np.ndarray, n_pf: int
) -> np.ndarray:
    """Normalise ``n_dimers`` to an ``(n_pf,)`` int array of lengths.

    A single int applies to every protofilament; a sequence gives one
    length per protofilament (a ragged plus end).

    Args:
        n_dimers (int | Sequence[int] | np.ndarray): An int, or ``n_pf``
            ints, each at least 1.
        n_pf (int): Number of protofilaments.

    Returns:
        np.ndarray: ``(n_pf,)`` int array, every entry at least 1.

    Raises:
        ValueError: If a sequence does not have ``n_pf`` entries or an
            entry is 0 or negative.
    """
    arr = np.asarray(n_dimers)
    if arr.ndim == 0:
        n_val = int(arr)
        if n_val <= 0:
            raise ValueError("n_dimers must be > 0.")
        return np.full(n_pf, n_val, dtype=int)
    if arr.shape != (n_pf,):
        raise ValueError(
            "n_dimers sequence must have exactly params.n_pf entries."
        )
    out = arr.astype(int)
    if np.any(out <= 0):
        raise ValueError("n_dimers entries must all be > 0.")
    return out


def _normalize_site_mask(
    site_mask: "npt.ArrayLike | None", n_pf: int, max_n: int
) -> np.ndarray | None:
    """Validate an optional per-site boolean mask.

    Args:
        site_mask (npt.ArrayLike | None): ``None``, or an array of shape
            ``(n_pf, max_n)`` where ``False`` removes a site.
        n_pf (int): Number of protofilaments.
        max_n (int): Longest per-PF length.

    Returns:
        np.ndarray | None: The mask as an array, or ``None`` if none was given.

    Raises:
        ValueError: If the shape is wrong or the dtype is not boolean
            (a numeric mask is rejected, not cast).
    """
    if site_mask is None:
        return None
    mask_arr = np.asarray(site_mask)
    if mask_arr.dtype != np.bool_:
        raise ValueError("site_mask must be a boolean array.")
    if mask_arr.shape != (n_pf, max_n):
        raise ValueError(
            "site_mask must have shape (params.n_pf, max(n_dimers))."
        )
    return mask_arr


def mt_transforms(
    params: MTLatticeParams,
    n_dimers: int | Sequence[int] | np.ndarray,
    curl_per_pf: list[PFCurl] | None = None,
    bend: MTBend | None = None,
    n_grid: int = 4096,
    site_mask: np.ndarray | None = None,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Compute the placement of every dimer of a microtubule lattice.

    Builds one :class:`PFPath` per protofilament, samples it at the arc
    lengths ``s_j = j * dimer_step`` of the sites that survive on that
    protofilament, concatenates the results and, if a bend is given,
    applies it with :func:`apply_mt_bend`.

    Args:
        params (MTLatticeParams): Lattice parameters.
        n_dimers (int | Sequence[int] | np.ndarray): Dimers per
            protofilament. An int gives every protofilament that many
            sites; a sequence of ``params.n_pf`` ints, each at least 1,
            gives one length per protofilament (a ragged plus end). The
            sample grid spans the longest one.
        curl_per_pf (list[PFCurl] | None): Curl of each protofilament,
            ``params.n_pf`` entries. ``None`` means no curl.
        bend (MTBend | None): Centerline bend applied to the straight
            lattice. ``None`` or ``kappa_max == 0`` leaves it straight.
        n_grid (int): Number of integration samples per protofilament and
            for the bend.
        site_mask (np.ndarray | None): Boolean array of shape
            ``(params.n_pf, max(n_dimers))``; ``False`` removes a site (an
            interior hole). A site past the length of its protofilament is
            never emitted, whatever the mask holds there.

    Returns:
        tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        ``(positions, rotations, pf_idx, dim_idx)`` where

        * ``positions`` -- (K, 3) dimer centroids, K the number of
          surviving sites.
        * ``rotations`` -- (K, 3, 3) local-to-world rotation matrices.
        * ``pf_idx`` -- (K,) int array of protofilament indices.
        * ``dim_idx`` -- (K,) int array of dimer indices along each
          protofilament; a hole leaves a gap in the run of indices.

    Raises:
        ValueError: If ``n_dimers`` has the wrong length or an entry
            that is 0 or negative, if ``curl_per_pf`` does not have
            ``params.n_pf`` entries, if ``site_mask`` has the wrong shape
            or a non-boolean dtype, if ``n_grid`` is below 8, or if no
            site survives.
    """
    n_per_pf = _normalize_n_dimers(n_dimers, params.n_pf)

    if curl_per_pf is None:
        curl_per_pf = [PFCurl()] * params.n_pf
    if len(curl_per_pf) != params.n_pf:
        raise ValueError("curl_per_pf must have exactly params.n_pf entries.")

    max_n = int(n_per_pf.max())
    s_q = np.arange(max_n) * params.dimer_step
    s_extent = float(s_q[-1] + 20.0 * params.dimer_step)

    site_mask = _normalize_site_mask(site_mask, params.n_pf, max_n)

    positions, rotations, pf_idx, dim_idx = [], [], [], []
    for i in range(params.n_pf):
        n_i = int(n_per_pf[i])
        keep = np.arange(n_i)
        if site_mask is not None:
            keep = keep[site_mask[i, :n_i]]
        if keep.size == 0:
            continue
        pf = PFPath(i, params, s_extent, curl_per_pf[i], n_grid=n_grid)
        p, r = pf.sample(s_q[keep])
        positions.append(p)
        rotations.append(r)
        pf_idx.append(np.full(keep.size, i, dtype=int))
        dim_idx.append(keep.astype(int))

    if not positions:
        raise ValueError(
            "mt_transforms: no site survived the length/mask (empty "
            "lattice)."
        )

    positions = np.concatenate(positions, axis=0)
    rotations = np.concatenate(rotations, axis=0)
    pf_idx = np.concatenate(pf_idx, axis=0)
    dim_idx = np.concatenate(dim_idx, axis=0)

    if bend is not None:
        positions, rotations = apply_mt_bend(
            positions, rotations, bend, n_grid=n_grid
        )

    return positions, rotations, pf_idx, dim_idx
