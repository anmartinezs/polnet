"""Worm-like-chain (WLC) and imported-path centrelines.

Contains the discrete WLC tangent process (:class:`WLCParams`,
:func:`draw_cos_theta`, :class:`WLCTangent`) and its counterpart for
an imported path (:func:`resample_polyline`, :class:`PathTangent`).
In the WLC the contour step is the axial rise, and between
consecutive units the tangent turns by a random angle about a
uniformly random axis perpendicular to the current tangent, with
``cos(theta)`` drawn from the Kratky-Porod density. In both walks
the orientation reference is carried from step to step by parallel
transport (:func:`.frames.transport_quat`), not re-derived from the
world frame.

Pure module: ``numpy``, ``math``, ``polnet.utils.affine`` and
``.frames`` only. No VTK, no
:class:`~polnet.sample.polymers.Polymer`, and no other ``actin``
submodule.
"""

import math
from dataclasses import dataclass
from typing import TYPE_CHECKING

import numpy as np

from .frames import transport_quat
from ....utils.affine import quat_mult, vector_module

if TYPE_CHECKING:  # annotations only
    import numpy.typing as npt


@dataclass(frozen=True)
class WLCParams:
    """Worm-like-chain parameters for the discrete tangent walk.

    Attributes:
        step (float): Contour step between consecutive units, equal
            to the axial rise ``Delta z``, in A; must be
            > 0.
        p_len (float): Persistence length ``L_p``, in A;
            must be > 0.

    Raises:
        ValueError: If ``step`` or ``p_len`` is not > 0.
    """

    step: float
    p_len: float

    def __post_init__(self) -> None:
        if self.step <= 0:
            raise ValueError("step must be > 0.")
        if self.p_len <= 0:
            raise ValueError("p_len must be > 0.")

    @property
    def kappa(self) -> float:
        """float: Bending stiffness ``kappa = p_len / step``."""
        return self.p_len / self.step


def draw_cos_theta(params: WLCParams) -> float:
    """Draw one turn-angle cosine from the Kratky-Porod density.

    Inverse-CDF sampling of ``p(c) ~ exp(kappa * c)`` on ``[-1, 1]``:
    ``c = 1 + ln(u + (1 - u) * exp(-2 * kappa)) / kappa``
    for ``u ~ U(0, 1)``. Above ``kappa = 700`` the form
    ``c = 1 + ln(u) / kappa`` is used, since ``exp(-2 * kappa)``
    is negligible there. The result is clipped to ``[-1, 1]``.

    Args:
        params (WLCParams): Worm-like-chain parameters.

    Returns:
        float: ``cos(theta)`` for one step, in ``[-1, 1]``.
    """
    k = params.kappa
    u = np.random.random()
    if k > 700:
        c = 1.0 + math.log(u) / k
    else:
        c = 1.0 + math.log(u + (1.0 - u) * math.exp(-2.0 * k)) / k
    return float(np.clip(c, -1.0, 1.0))


class WLCTangent:
    """Discrete worm-like-chain tangent walk with a transported frame.

    Keeps the current unit tangent and a reference quaternion
    ``q_ref`` that maps local +z onto it, parallel-transported one
    step at a time so that the walk itself introduces no spin about
    the tangent.

    Args:
        params (WLCParams): Worm-like-chain parameters.
        t0 (npt.ArrayLike): Initial tangent (3 elements); need
            not be normalised.
        q_ref0 (npt.ArrayLike): Initial reference quaternion
            (unit quaternion, w, x, y, z) mapping local +z onto
            ``t0``.
    """

    def __init__(
        self,
        params: WLCParams,
        t0: "npt.ArrayLike",
        q_ref0: "npt.ArrayLike",
    ) -> None:
        self._params: WLCParams = params
        self._t: np.ndarray = np.asarray(t0, dtype=float)
        self._t = self._t / vector_module(self._t)
        self._q_ref: np.ndarray = np.asarray(q_ref0, dtype=float)

    @property
    def tangent(self) -> np.ndarray:
        """np.ndarray: Current unit tangent."""
        return self._t

    @property
    def q_ref(self) -> np.ndarray:
        """np.ndarray: Current transported reference quaternion."""
        return self._q_ref

    def advance(self) -> np.ndarray:
        """Draw the next tangent and transport the reference onto it.

        ``cos(theta)`` is drawn first, then the azimuth ``phi``.
        ``theta`` is the turn angle away from the current tangent;
        ``phi`` picks the direction of that turn within the plane
        perpendicular to it.

        Returns:
            np.ndarray: The new unit tangent (also available afterwards as
            :attr:`tangent`).
        """
        c = draw_cos_theta(self._params)
        s = math.sqrt(max(0.0, 1.0 - c * c))
        phi = np.random.uniform(0.0, 2.0 * math.pi)

        t = self._t
        axes = np.eye(3)
        e = axes[np.argmin(np.abs(t))]
        u = np.cross(t, e)
        u = u / vector_module(u)
        v = np.cross(t, u)

        t_new = c * t + s * (math.cos(phi) * u + math.sin(phi) * v)
        t_new = t_new / vector_module(t_new)

        self._q_ref = quat_mult(self._q_ref, transport_quat(t, t_new))
        self._t = t_new
        return self._t


def resample_polyline(points: "npt.ArrayLike", step: float) -> np.ndarray:
    """Resample a polyline by arc length at a fixed step.

    The first output point is the first input point.
    Point ``k`` lies at arc length ``k * step`` along the polyline,
    by linear interpolation between the input points.
    The last partial step is dropped,
    so the last output point is at most ``step`` short of the end.
    Repeated input points (zero-length segments) are tolerated.

    Args:
        points (npt.ArrayLike): Polyline vertices, shape ``(m, 3)``.
        step (float): Arc-length spacing of the output; must be > 0.

    Returns:
        np.ndarray: The resampled points, shape ``(n, 3)`` with ``n >= 2``.

    Raises:
        ValueError: If ``step`` is not > 0, ``points`` is not an
            ``(m, 3)`` array with ``m >= 2``, or the polyline is
            shorter than one step.
    """
    if step <= 0:
        raise ValueError("step must be > 0.")
    pts = np.asarray(points, dtype=float)
    if pts.ndim != 2 or pts.shape[1] != 3 or pts.shape[0] < 2:
        raise ValueError("points must have shape (m, 3) with m >= 2.")
    seg = np.linalg.norm(np.diff(pts, axis=0), axis=1)
    s = np.concatenate(([0.0], np.cumsum(seg)))
    total = s[-1]
    # The small slack keeps a path whose length is a multiple of
    # step from losing its last point to rounding.
    n = int(math.floor(total / step + 1e-9)) + 1
    if n < 2:
        raise ValueError(
            f"path length {total:.3f} is shorter than one step "
            f"({step:.3f})."
        )
    targets = np.minimum(np.arange(n) * step, total)
    return np.stack(
        [np.interp(targets, s, pts[:, d]) for d in range(3)], axis=1
    )


class PathTangent:
    """Tangent walk along a given, resampled centreline.

    The counterpart of :class:`WLCTangent` for an imported path,
    with the same ``tangent``, ``q_ref`` and ``advance()`` surface,
    but the tangents are read off the path instead of drawn. Step
    ``k`` has tangent ``p[k + 1] - p[k]`` (normalised); the last
    point reuses the tangent of the last segment, so that every
    point, the last one included, has a tangent. The reference is
    parallel-transported from one tangent to the next with
    :func:`.frames.transport_quat`, as in the random walk.

    Args:
        points (npt.ArrayLike): Resampled path, shape ``(n, 3)``
            with ``n >= 2`` (see :func:`resample_polyline`).
        q_ref0 (npt.ArrayLike): Initial reference quaternion
            (unit quaternion, w, x, y, z) mapping local +z onto
            the first tangent.

    Raises:
        ValueError: If ``points`` is not ``(n, 3)`` with
            ``n >= 2``, or two consecutive points coincide.
    """

    def __init__(
        self, points: "npt.ArrayLike", q_ref0: "npt.ArrayLike"
    ) -> None:
        pts = np.asarray(points, dtype=float)
        if pts.ndim != 2 or pts.shape[1] != 3 or pts.shape[0] < 2:
            raise ValueError("points must have shape (n, 3), n >= 2.")
        d = np.diff(pts, axis=0)
        norm = np.linalg.norm(d, axis=1)
        if np.any(norm <= 0):
            raise ValueError("consecutive path points must differ.")
        tans = d / norm[:, None]
        self._points: np.ndarray = pts
        self._tans: np.ndarray = np.vstack((tans, tans[-1:]))
        self._k: int = 0
        self._q_ref: np.ndarray = np.asarray(q_ref0, dtype=float)

    @property
    def tangent(self) -> np.ndarray:
        """np.ndarray: Current unit tangent."""
        return self._tans[self._k]

    @property
    def q_ref(self) -> np.ndarray:
        """np.ndarray: Current transported reference quaternion."""
        return self._q_ref

    @property
    def index(self) -> int:
        """int: Index of the current path point."""
        return self._k

    @property
    def point(self) -> np.ndarray:
        """np.ndarray: Current path point."""
        return self._points[self._k]

    def advance(self) -> np.ndarray:
        """Move to the next path point and transport the reference.

        Returns:
            np.ndarray: The new unit tangent (also available afterwards as
            :attr:`tangent`; the new position is :attr:`point`).

        Raises:
            StopIteration: If the walk is already at the last point.
        """
        if self._k + 1 >= self._points.shape[0]:
            raise StopIteration
        t = self._tans[self._k]
        t_new = self._tans[self._k + 1]
        self._q_ref = quat_mult(self._q_ref, transport_quat(t, t_new))
        self._k += 1
        return t_new
