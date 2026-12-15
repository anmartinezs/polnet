"""Toroidal membrane generator.

Defines :class:`TorGen`, registered as ``"toroid"`` in
:class:`~polnet.sample.membranes.mb_factory.MbFactory`: it draws (or
takes fixed) a centre, a major and a minor radius, a rotation and a
thickness and builds the bilayer mask, the mid-surface mesh and the
shape field of a torus.
"""

import math
import random
from typing import TYPE_CHECKING

import numpy as np

from .mb import (
    Mb,
    MbError,
    MbGen,
    rotated_voxel_coords,
)
from .mb_factory import MbFactory
from ...utils.affine import (
    gen_rand_unit_quaternion,
    tomo_rotate,
)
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


@MbFactory.register("toroid")
class TorGen(MbGen):
    """Toroidal membrane generator.

    A draw takes, in this order from ``random``, a centre uniform in the
    VOI box, a thickness uniform in ``thick_rg``, a rotation and two radii
    uniform in ``[min_rad, max_rad]``, the larger of which is the major
    one. Fixed values replace their draws after they are made, so a seeded
    run consumes the same random numbers whatever is fixed.

    Args:
        thick_rg (tuple[float, float]): Bilayer thickness ``(min, max)`` in A.
        occ_rg (tuple[float, float]): Target occupancy ``(min, max)``, a
            fraction of the VOI.
        over_tol (float): Overlap tolerance fraction.
        min_rad (float): Smallest radius drawn, major or minor, in A.
        max_rad (float | None): Largest radius drawn, in A; ``None`` takes
            ``sqrt(3) * max(voi_shape) * v_size``, the diagonal of the cube
            on the longest VOI side.
        center (tuple[float, float, float] | None): Fixed centre in A (VOI
            frame, before the rotation about the volume centre); ``None``
            draws it.
        radii (tuple[float, float] | None): Fixed ``(major, minor)`` radii
            in A, taken in that order as given; ``None`` draws them.
        rot_q (tuple[float, float, float, float] | None): Fixed quaternion
            ``(w, x, y, z)``; ``None`` draws it.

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
        radii: tuple[float, float] | None = None,
        rot_q: tuple[float, float, float, float] | None = None,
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
        self._radii = None if radii is None else tuple(float(r) for r in radii)
        self._rot_q = None if rot_q is None else tuple(float(q) for q in rot_q)

    @classmethod
    def from_params(cls, params: dict) -> "Self":
        """Build a generator from the keys of an ``.mbs`` file.

        Args:
            params (dict): The keys and values of an ``.mbs`` file. Read,
                with these defaults: ``MB_THICK_RG`` (``(25.0, 35.0)``),
                ``MB_OCC_RG`` (``(0.001, 0.003)``), ``MB_OVER_TOL``
                (``0.0``), ``MB_MIN_RAD`` (``75.0``), and ``None`` for the
                keys ``MB_MAX_RAD``, ``MB_CENTER_A``, ``MB_RADII_A`` and
                ``MB_ROT_Q`` when absent.

        Returns:
            TorGen: The generator.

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
            radii=params.get("MB_RADII_A", None),
            rot_q=params.get("MB_ROT_Q", None),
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

        center = np.array(
            [
                voi_shape[0] * v_size * random.random(),
                voi_shape[1] * v_size * random.random(),
                voi_shape[2] * v_size * random.random(),
            ]
        )
        thick = random.uniform(self._thick_rg[0], self._thick_rg[1])
        rot_q = gen_rand_unit_quaternion()

        major_radius = random.uniform(self._min_radius, max_radius)
        minor_radius = random.uniform(self._min_radius, max_radius)
        if minor_radius >= major_radius:
            major_radius, minor_radius = minor_radius, major_radius
        if self._center is not None:
            center = np.array(self._center, dtype=np.float64)
        if self._radii is not None:
            major_radius, minor_radius = self._radii
        if self._rot_q is not None:
            rot_q = np.array(self._rot_q, dtype=np.float64)
        return {
            "center": center,
            "major_radius": major_radius,
            "minor_radius": minor_radius,
            "rot_q": rot_q,
            "thick": thick,
        }

    def _build(self, voi_shape: tuple[int, int, int], v_size: float) -> Mb:
        """Generate one toroidal membrane from drawn parameters.

        Raises:
            MbError: If the minor radius does not exceed half the bilayer
                thickness, or the membrane has zero volume.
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
        major_radius: float,
        minor_radius: float,
        rot_q: "npt.ArrayLike",
        thick: float,
    ) -> Mb:
        """Build a toroidal membrane from explicit parameters.

        ``rot_q`` rotates the whole volume about the volume centre
        (``tomo_rotate``). The mid-surface is level **1** of
        ``(a - rho)**2 + z**2 - b**2`` in voxel units, i.e. a tube of
        radius ``sqrt(b_v**2 + 1)`` voxels rather than ``b_v``.

        Args:
            voi_shape (tuple[int, int, int]): VOI shape ``(X, Y, Z)``, in
                voxels per axis.
            v_size (float): Voxel size in A.
            center (npt.ArrayLike): ``(3,)`` centre in A, VOI frame,
                before the rotation.
            major_radius (float): Major (ring) radius in A.
            minor_radius (float): Minor (tube) radius in A.
            rot_q (npt.ArrayLike): Quaternion ``(w, x, y, z)``,
                normalised here; a float64 array is normalised in place.
            thick (float): Bilayer thickness in A.

        Returns:
            Mb: The membrane with its mask and surface,
            :attr:`~polnet.sample.membranes.mb.Mb.shape`
            that implicit, rotated, minus 1 (negative inside, in squared
            voxels, not a distance) and a geometry of ``type``,
            ``center_A``, ``major_radius_A``, ``minor_radius_A``,
            ``midsurface_minor_radius_A``, ``rot_q_wxyz`` and
            ``rotation_center_A`` keys.

        Raises:
            MbError: If ``minor_radius`` does not exceed half of ``thick``,
                or the rotated mask is empty.
            ValueError: If ``rot_q`` does not have 4 elements.
        """
        center = np.asarray(center, dtype=np.float64)
        major_radius = float(major_radius)
        minor_radius = float(minor_radius)
        rot_q = np.asarray(rot_q, dtype=np.float64)
        thick = float(thick)

        # --- geometry ---

        t_v = 0.5 * thick / v_size
        rad_a_v = major_radius / v_size
        rad_b_v = minor_radius / v_size
        bo_v, bi_v = rad_b_v + t_v, rad_b_v - t_v

        if bi_v <= 0:
            raise MbError(
                f"Inner tube radius bi_v={bi_v:.2f} vx is non-positive "
                f"(minor_radius={minor_radius:.1f} A, thick={thick:.1f} A, "
                f"v_size={v_size:.1f} A). Minor radius must exceed half "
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
            (rad_a_v - np.sqrt((X - p0_v[0]) ** 2 + (Y - p0_v[1]) ** 2)) ** 2
            + (Z - p0_v[2]) ** 2
            - bo_v * bo_v
        ) <= 1
        R_i = (
            (rad_a_v - np.sqrt((X - p0_v[0]) ** 2 + (Y - p0_v[1]) ** 2)) ** 2
            + (Z - p0_v[2]) ** 2
            - bi_v * bi_v
        ) >= 1
        mask = tomo_rotate(np.logical_and(R_i, R_o), rot_q, order=0)

        if mask.sum() == 0:
            raise MbError("Generated membrane has zero volume.")

        R_i = (
            (rad_a_v - np.sqrt((X - p0_v[0]) ** 2 + (Y - p0_v[1]) ** 2)) ** 2
            + (Z - p0_v[2]) ** 2
            - rad_b_v * rad_b_v
        )
        R_i = tomo_rotate(R_i, rot_q, mode="reflect")
        surf = iso_surface(R_i, 1)
        add_sfield_to_poly(
            surf, mask, "mb_mask", dtype="int", interp="NN", mode="points"
        )
        surf = poly_threshold(surf, "mb_mask", mode="points", low_th=0.5)

        # Shape field: the rotated implicit whose level 1 is the
        # mid-surface, shifted so it is zero there and negative inside.
        # Rotated exactly (see mb_ellipsoid.py), not resampled.
        Xr, Yr, Zr = rotated_voxel_coords(X, Y, Z, rot_q, voi_shape)
        shape = (
            (rad_a_v - np.sqrt((Xr - p0_v[0]) ** 2 + (Yr - p0_v[1]) ** 2)) ** 2
            + (Zr - p0_v[2]) ** 2
            - rad_b_v * rad_b_v
            - 1.0
        )

        return Mb(
            voi_shape=voi_shape,
            v_size=v_size,
            thick=thick,
            mask=mask,
            surf=surf,
            shape=shape,
            geometry={
                "type": "toroid",
                "center_A": [float(x) for x in center],
                "major_radius_A": major_radius,
                "minor_radius_A": minor_radius,
                # the mid-surface is level 1 of the voxel-unit implicit,
                # a tube of radius sqrt(b_v**2 + 1) voxels
                "midsurface_minor_radius_A": float(
                    math.sqrt(rad_b_v * rad_b_v + 1.0) * v_size
                ),
                "rot_q_wxyz": [float(x) for x in rot_q],
                "rotation_center_A": [
                    0.5 * (float(n) - 1.0) * v_size for n in voi_shape
                ],
            },
        )
