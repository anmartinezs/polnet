"""Implicit analytic surfaces: the ``Surface`` ABC, a sphere and an ellipsoid.

Defines :class:`Surface` (``evaluate`` and ``bounds``), :class:`Sphere`
and :class:`Ellipsoid`. They are
the analytic reference of the tests
(``lipids.analytic_signed_distance`` reads the exact ellipsoid distance
through :class:`Ellipsoid`); the pipeline measures its distance to a
mesh instead (``field.mesh_signed_distance_field``).

All lengths are in A.
"""

from abc import ABC, abstractmethod

import numpy as np

# ======================================================================
# the abstract base class
# ======================================================================


class Surface(ABC):
    """An implicit surface, defined as the zero level set of f: R^3 -> R.

    Sign convention: ``f < 0`` inside, ``f > 0`` outside, the surface itself
    at ``f = 0``. All lengths are in A.

    A ``Surface`` evaluates f and reports the box that should be gridded, and
    nothing more: it knows nothing about the isovalue, the grid resolution,
    meshes, triangulations or output formats.

    f is not required to be a signed distance function, and ``||grad f||``
    need not be unit; a correct sign and a clean zero crossing at the
    surface are all that is required.
    """

    @abstractmethod
    def evaluate(self, points: np.ndarray) -> np.ndarray:
        """Evaluate f at a set of points.

        Args:
            points (np.ndarray): ``(N, 3)`` points in A, as ``(x, y, z)``.

        Returns:
            np.ndarray: ``(N,)`` field values, negative inside the surface and
            positive outside it.
        """

    @abstractmethod
    def bounds(self, margin: float) -> tuple[np.ndarray, np.ndarray]:
        """Return the axis-aligned box enclosing the region to be gridded.

        Args:
            margin (float): Extra padding in A added on every side of the box.

        Returns:
            tuple[np.ndarray, np.ndarray]: ``(lo, hi)``: the ``(3,)`` corner
            points of the box, in A.
        """


# ======================================================================
# the sphere
# ======================================================================


class Sphere(Surface):
    """A sphere, ``f(p) = ||p - c||^2 - r^2``.

    The algebraic form is used deliberately: no square root, so ``f`` is
    smooth everywhere including at the centre. It is not a signed distance
    function, which the contract does not require.

    Attributes:
        center (np.ndarray): ``(3,)`` centre of the sphere in A.
        radius (float): Radius in A.
    """

    def __init__(self, center: np.ndarray, radius: float) -> None:
        """Initialise the sphere.

        Args:
            center (np.ndarray): ``(3,)`` centre in A.
            radius (float): Radius in A.
        """
        self.center = np.asarray(center, dtype=np.float64).reshape(3)
        self.radius = float(radius)

    def evaluate(self, points: np.ndarray) -> np.ndarray:
        """Evaluate ``||p - c||^2 - r^2``.

        Args:
            points (np.ndarray): ``(N, 3)`` points in A.

        Returns:
            np.ndarray: ``(N,)`` field values.
        """
        offset = np.asarray(points, dtype=np.float64) - self.center
        return np.sum(offset * offset, axis=1) - self.radius**2

    def bounds(self, margin: float) -> tuple[np.ndarray, np.ndarray]:
        """Return the centre plus/minus radius box, padded by ``margin``.

        Args:
            margin (float): Extra padding in A added on every side.

        Returns:
            tuple[np.ndarray, np.ndarray]: ``(lo, hi)``: the ``(3,)`` corner
            points of the box, in A.
        """
        extent = self.radius + float(margin)
        return self.center - extent, self.center + extent


# ======================================================================
# the ellipsoid
# ======================================================================


class Ellipsoid(Surface):
    """A centred axis-aligned ellipsoid.

    ``f(p) = ((x - cx) / a)^2 + ((y - cy) / b)^2 + ((z - cz) / c)^2 - 1``,
    with semi-axes ``(a, b, c)``. The explicit centre gives parity
    with :class:`Sphere`.

    Attributes:
        center (np.ndarray): ``(3,)`` centre of the ellipsoid in A.
        semi_axes (np.ndarray): ``(3,)`` semi-axes ``(a, b, c)`` in A.
    """

    def __init__(self, center: np.ndarray, semi_axes: np.ndarray) -> None:
        """Initialise the ellipsoid.

        Args:
            center (np.ndarray): ``(3,)`` centre in A.
            semi_axes (np.ndarray): ``(3,)`` semi-axes ``(a, b, c)`` in A,
                all non-zero.
        """
        self.center = np.asarray(center, dtype=np.float64).reshape(3)
        self.semi_axes = np.asarray(semi_axes, dtype=np.float64).reshape(3)

    def evaluate(self, points: np.ndarray) -> np.ndarray:
        """Evaluate the normalised quadratic form minus one.

        Args:
            points (np.ndarray): ``(N, 3)`` points in A.

        Returns:
            np.ndarray: ``(N,)`` field values.
        """
        scaled = (
            np.asarray(points, dtype=np.float64) - self.center
        ) / self.semi_axes
        return np.sum(scaled * scaled, axis=1) - 1.0

    def bounds(self, margin: float) -> tuple[np.ndarray, np.ndarray]:
        """Return the centre plus/minus semi-axes box, padded by ``margin``.

        Args:
            margin (float): Extra padding in A added on every side.

        Returns:
            tuple[np.ndarray, np.ndarray]: ``(lo, hi)``: the ``(3,)`` corner
            points of the box, in A.
        """
        extent = self.semi_axes + float(margin)
        return self.center - extent, self.center + extent
