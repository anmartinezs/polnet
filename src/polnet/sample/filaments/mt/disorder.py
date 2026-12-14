"""Microtubule lattice disorder: per-dimer rigid jitter.

Contains :class:`Jitter`, the standard deviations of the model;
:func:`draw_jitter`, which draws a small translation and a small
rotation about a random axis for each dimer; and :func:`apply_jitter`,
which composes them with the lattice poses. The module needs no VOI or
VTK.
"""

from dataclasses import dataclass
from typing import TYPE_CHECKING

import numpy as np

if TYPE_CHECKING:  # annotations only
    from types import ModuleType

    import numpy.typing as npt


@dataclass(frozen=True)
class Jitter:
    """Per-dimer rigid-perturbation model.

    Both standard deviations at zero is the inactive marker
    (:attr:`is_active`): no jitter is drawn or applied.

    Attributes:
        sigma_trans_A (float): Standard deviation of each component of the
            translation, in A. Must be >= 0.
        sigma_rot_deg (float): Standard deviation of the rotation angle about a
            uniformly random axis, in degrees. Must be >= 0.

    Raises:
        ValueError: On construction, if either value is negative.
    """

    sigma_trans_A: float = 0.0
    sigma_rot_deg: float = 0.0

    def __post_init__(self) -> None:
        if self.sigma_trans_A < 0.0:
            raise ValueError("sigma_trans_A must be >= 0.")
        if self.sigma_rot_deg < 0.0:
            raise ValueError("sigma_rot_deg must be >= 0.")

    @property
    def is_active(self) -> bool:
        """True if either sigma is > 0."""
        return self.sigma_trans_A > 0.0 or self.sigma_rot_deg > 0.0


def draw_jitter(
    jitter: Jitter,
    n: int,
    rng: "np.random.Generator | ModuleType | None" = None,
) -> tuple[np.ndarray, np.ndarray]:
    """Draw ``n`` independent per-dimer rigid perturbations.

    The translation has independent normal components,
    ``normal(0, sigma_trans_A)``. The rotation angle is
    ``normal(0, sigma_rot_deg)`` degrees about a uniformly random axis.
    An inactive ``jitter`` draws nothing and returns the identity.

    Args:
        jitter (Jitter): Jitter model.
        n (int): Number of dimers; at least 0.
        rng (np.random.Generator | ModuleType | None): Object with
            ``normal(loc, scale, size)``, a generator or the
            ``numpy.random`` module. ``None`` uses the global
            ``numpy.random`` module, so ``np.random.seed`` governs the
            draw.

    Returns:
        tuple[np.ndarray, np.ndarray]: ``(dt, dR)``, the translations, shape
        ``(n, 3)``, and the rotation matrices, shape ``(n, 3, 3)``, both
        float64.

    Raises:
        TypeError: If ``jitter`` is not a :class:`Jitter`.
        ValueError: If ``n < 0``.
    """
    if not isinstance(jitter, Jitter):
        raise TypeError("jitter must be a Jitter instance.")
    if n < 0:
        raise ValueError("n must be >= 0.")

    if not jitter.is_active:
        dt = np.zeros((n, 3), dtype=np.float64)
        dR = np.tile(np.eye(3, dtype=np.float64), (n, 1, 1))
        return dt, dR

    if rng is None:
        rng = np.random

    # The draw order is fixed, so a seed reproduces the jitter:
    # translations, then rotation axes, then rotation angles.
    dt = rng.normal(0.0, jitter.sigma_trans_A, (n, 3)).astype(np.float64)
    axes = rng.normal(0.0, 1.0, (n, 3)).astype(np.float64)
    sigma_rot_rad = np.deg2rad(jitter.sigma_rot_deg)
    angles = rng.normal(0.0, sigma_rot_rad, n).astype(np.float64)

    # Axes are normalised standard normals, so they are uniform on the
    # sphere; a norm below 1e-12 falls back to +z.
    norms = np.linalg.norm(axes, axis=1)
    fallback = norms < 1e-12
    if np.any(fallback):
        axes[fallback] = np.array([0.0, 0.0, 1.0])
        norms[fallback] = 1.0
    axes = axes / norms[:, np.newaxis]

    dR = _rodrigues(axes, angles)
    return dt, dR


def _rodrigues(axes: np.ndarray, angles: np.ndarray) -> np.ndarray:
    """Rodrigues rotation matrices, shape ``(n, 3, 3)``, for unit axes."""
    n = axes.shape[0]
    eye = np.tile(np.eye(3, dtype=np.float64), (n, 1, 1))

    kx, ky, kz = axes[:, 0], axes[:, 1], axes[:, 2]
    zeros = np.zeros(n, dtype=np.float64)
    k_cross = np.stack(
        [
            np.stack([zeros, -kz, ky], axis=-1),
            np.stack([kz, zeros, -kx], axis=-1),
            np.stack([-ky, kx, zeros], axis=-1),
        ],
        axis=-2,
    )

    sin_a = np.sin(angles)[:, np.newaxis, np.newaxis]
    cos_a = np.cos(angles)[:, np.newaxis, np.newaxis]
    k_outer = np.einsum("ni,nj->nij", axes, axes)

    return cos_a * eye + sin_a * k_cross + (1.0 - cos_a) * k_outer


def apply_jitter(
    positions: "npt.ArrayLike",
    rotations: "npt.ArrayLike",
    dt: "npt.ArrayLike",
    dR: "npt.ArrayLike",
) -> tuple[np.ndarray, np.ndarray]:
    """Compose lattice-local poses with a drawn jitter.

    For each dimer, ``R' = dR @ R`` and ``p' = p + dt``. The inputs
    are not modified.

    Args:
        positions (npt.ArrayLike): Lattice-local positions, shape
            ``(n, 3)``.
        rotations (npt.ArrayLike): Lattice-local rotation matrices, shape
            ``(n, 3, 3)``.
        dt (npt.ArrayLike): Translations from :func:`draw_jitter`, shape
            ``(n, 3)``.
        dR (npt.ArrayLike): Rotation matrices from :func:`draw_jitter`,
            shape ``(n, 3, 3)``.

    Returns:
        tuple[np.ndarray, np.ndarray]: The jittered positions and rotations,
        with the shapes of the inputs.

    Raises:
        ValueError: If an array has the wrong shape or ``dt`` or ``dR``
            does not match the number of positions.
    """
    positions = np.asarray(positions)
    rotations = np.asarray(rotations)
    dt = np.asarray(dt)
    dR = np.asarray(dR)

    if positions.ndim != 2 or positions.shape[1] != 3:
        raise ValueError("positions must have shape (n, 3).")
    n = positions.shape[0]
    if rotations.shape != (n, 3, 3):
        raise ValueError("rotations must have shape (n, 3, 3).")
    if dt.shape != (n, 3):
        raise ValueError("dt must have shape (n, 3), matching positions.")
    if dR.shape != (n, 3, 3):
        raise ValueError("dR must have shape (n, 3, 3), matching positions.")

    new_rotations = np.einsum("nij,njk->nik", dR, rotations)
    new_positions = positions + dt
    return new_positions, new_rotations
