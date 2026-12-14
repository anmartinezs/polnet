"""Spherical membrane generator.

Defines :class:`SphGen`, registered as ``"sphere"`` in
:class:`~polnet.sample.membranes.mb_factory.MbFactory`: it draws (or
takes fixed) a centre, a radius and a thickness and builds the bilayer
mask, the mid-surface mesh and the shape field (the signed radial
distance in A) of a sphere.
"""

import math
import random
from typing import TYPE_CHECKING

import numpy as np

from .mb import (
    Mb,
    MbError,
    MbGen,
)
from .mb_factory import MbFactory
from ...utils.poly import (
    add_sfield_to_poly,
)
from ...utils.utils import (
    iso_surface,
    poly_threshold,
)

if TYPE_CHECKING:  # annotations only
    from typing import Self
    import numpy.typing as npt


@MbFactory.register("sphere")
class SphGen(MbGen):
    """Spherical membrane generator.

    A draw takes, in this order from ``random``, a radius uniform in
    ``[min_rad, max_rad]``, a centre uniform in the VOI box and a thickness
    uniform in ``thick_rg``. A fixed centre or radius replaces its draw
    after it is made, so a seeded run consumes the same random numbers
    whatever is fixed.

    Args:
        thick_rg (tuple[float, float]): Bilayer thickness ``(min, max)`` in A.
        occ_rg (tuple[float, float]): Target occupancy ``(min, max)``, a
            fraction of the VOI.
        over_tol (float): Overlap tolerance fraction.
        min_rad (float): Smallest radius drawn, in A.
        max_rad (float | None): Largest radius drawn, in A; ``None`` takes
            ``sqrt(3) * max(voi_shape) * v_size``, the diagonal of the cube
            on the longest VOI side.
        center (tuple[float, float, float] | None): Fixed centre in A (VOI
            frame); ``None`` draws it.
        radius (float | None): Fixed mid-surface radius in A; drawn when
            ``None`` is given.

    Raises:
        ValueError: As :class:`~polnet.sample.membranes.mb.MbGen` raises for
            ``thick_rg`` and ``occ_rg``.
    """

    def __init__(
        self,
        thick_rg: tuple[float, float],
        occ_rg: tuple[float, float],
        over_tol: float,
        min_rad: float,
        max_rad: float | None = None,
        center: tuple[float, float, float] | None = None,
        radius: float | None = None,
    ) -> None:
        super().__init__(
            thick_rg=thick_rg,
            occ_rg=occ_rg,
            over_tol=over_tol,
        )
        self._min_radius = min_rad
        self._max_radius = max_rad
        self._center = (
            None if center is None else tuple(float(c) for c in center)
        )
        self._radius = None if radius is None else float(radius)

    @classmethod
    def from_params(cls, params: dict) -> "Self":
        """Build a generator from the keys of an ``.mbs`` file.

        Args:
            params (dict): The keys and values of an ``.mbs`` file. Read,
                with these defaults: ``MB_THICK_RG`` (``(25.0, 35.0)``),
                ``MB_OCC_RG`` (``(0.001, 0.003)``), ``MB_OVER_TOL``
                (``0.0``), ``MB_MIN_RAD`` (``75.0``), and ``MB_MAX_RAD``,
                ``MB_CENTER_A`` and ``MB_RADIUS_A`` (``None``).

        Returns:
            SphGen: The generator.

        Raises:
            ValueError: If the ``MB_THICK_RG`` or the ``MB_OCC_RG`` range
                is not valid.
        """
        return cls(
            thick_rg=params.get("MB_THICK_RG", (25.0, 35.0)),
            occ_rg=params.get("MB_OCC_RG", (0.001, 0.003)),
            over_tol=params.get("MB_OVER_TOL", 0.0),
            min_rad=params.get("MB_MIN_RAD", 75.0),
            max_rad=params.get("MB_MAX_RAD", None),
            center=params.get("MB_CENTER_A", None),
            radius=params.get("MB_RADIUS_A", None),
        )

    def _draw(self, voi_shape: tuple[int, int, int], v_size: float) -> dict:
        """Draw one membrane's parameters; a fixed one replaces its draw.

        Every parameter is drawn from the global RNG, in a fixed order,
        even when a fixed value then replaces it, so a seeded run consumes
        the same random numbers whatever is fixed.
        """
        max_radius = (
            self._max_radius
            if self._max_radius is not None
            else math.sqrt(3) * max(voi_shape) * v_size
        )
        radius = random.uniform(self._min_radius, max_radius)
        center = np.array(
            [
                voi_shape[0] * v_size * random.random(),
                voi_shape[1] * v_size * random.random(),
                voi_shape[2] * v_size * random.random(),
            ]
        )
        thick = random.uniform(self._thick_rg[0], self._thick_rg[1])
        if self._radius is not None:
            radius = self._radius
        if self._center is not None:
            center = np.array(self._center, dtype=np.float64)
        return {"center": center, "radius": radius, "thick": thick}

    def _build(self, voi_shape: tuple[int, int, int], v_size: float) -> Mb:
        """Generate one spherical membrane from drawn parameters.

        Raises:
            MbError: If the radius does not exceed half the bilayer thickness.
        """
        return self.build_from_params(
            voi_shape, v_size, **self._draw(voi_shape, v_size)
        )

    def build_from_params(
        self,
        voi_shape: tuple[int, int, int],
        v_size: float,
        *,
        center: "npt.ArrayLike",
        radius: float,
        thick: float,
    ) -> Mb:
        """Build a spherical membrane from explicit parameters.

        Args:
            voi_shape (tuple[int, int, int]): VOI shape ``(X, Y, Z)``, in
                voxels per axis.
            v_size (float): Voxel size in A.
            center (npt.ArrayLike): ``(3,)`` centre in A, VOI frame.
            radius (float): Mid-surface radius in A.
            thick (float): Bilayer thickness in A.

        Returns:
            Mb: The membrane with its mask and surface,
            :attr:`~polnet.sample.membranes.mb.Mb.shape`
            the signed radial distance ``|x - c| - R`` in A (negative
            inside) and a geometry of ``type``, ``center_A`` and ``radius_A``.

        Raises:
            MbError: If ``radius`` does not exceed half of ``thick``.
        """
        center = np.asarray(center, dtype=np.float64)
        radius = float(radius)
        thick = float(thick)

        # --- geometry ---

        t_v = 0.5 * thick / v_size
        rad_v = radius / v_size
        ao_v = rad_v + t_v
        ai_v = rad_v - t_v

        if ai_v <= 0:
            raise MbError(
                f"Inner radius ai_v={ai_v:.2f} vx is non-positive "
                f"(radius={radius:.1f} A, thick={thick:.1f} A, "
                f"v_size={v_size:.1f} A). Radius must exceed half "
                "the bilayer thickness."
            )
        p0_v = center / v_size

        dx, dy, dz = (
            float(voi_shape[0]),
            float(voi_shape[1]),
            float(voi_shape[2]),
        )
        dx2, dy2, dz2 = (
            math.floor(0.5 * dx),
            math.floor(0.5 * dy),
            math.floor(0.5 * dz),
        )
        p0_v[0] -= dx2
        p0_v[1] -= dy2
        p0_v[2] -= dz2
        x_l, y_l, z_l = -dx2, -dy2, -dz2
        x_h, y_h, z_h = -dx2 + dx, -dy2 + dy, -dz2 + dz
        X, Y, Z = np.meshgrid(
            np.arange(x_l, x_h),
            np.arange(y_l, y_h),
            np.arange(z_l, z_h),
            indexing="ij",
        )

        R_o = (
            ((X - p0_v[0]) / ao_v) ** 2
            + ((Y - p0_v[1]) / ao_v) ** 2
            + ((Z - p0_v[2]) / ao_v) ** 2
        )
        R_i = (
            ((X - p0_v[0]) / ai_v) ** 2
            + ((Y - p0_v[1]) / ai_v) ** 2
            + ((Z - p0_v[2]) / ai_v) ** 2
        )
        mask = np.logical_and(R_i >= 1, R_o <= 1)

        R_i = (
            ((X - p0_v[0]) / rad_v) ** 2
            + ((Y - p0_v[1]) / rad_v) ** 2
            + ((Z - p0_v[2]) / rad_v) ** 2
        )
        surf = iso_surface(R_i, 1)
        add_sfield_to_poly(
            surf, mask, "mb_mask", dtype="int", interp="NN", mode="points"
        )
        surf = poly_threshold(surf, "mb_mask", mode="points", low_th=0.5)

        # Shape field: the signed radial distance in A,
        # negative inside, zero on the mid-surface; node = voxel centre
        # i * v_size (X - p0_v is exactly i - c / v_size).
        shape = v_size * (
            np.sqrt(
                (X - p0_v[0]) ** 2 + (Y - p0_v[1]) ** 2 + (Z - p0_v[2]) ** 2
            )
            - rad_v
        )

        return Mb(
            voi_shape=voi_shape,
            v_size=v_size,
            thick=thick,
            mask=mask,
            surf=surf,
            shape=shape,
            geometry={
                "type": "sphere",
                "center_A": [float(c) for c in center],
                "radius_A": radius,
            },
        )
