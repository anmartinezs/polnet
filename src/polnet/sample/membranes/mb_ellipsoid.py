"""Ellipsoidal membrane generator.

Defines :class:`EllipGen`, registered as ``"ellipsoid"`` in
:class:`~polnet.sample.membranes.mb_factory.MbFactory`: it draws (or
takes fixed) a centre, three semi-axes, a rotation and a thickness and
builds the bilayer mask, the mid-surface mesh and the shape field of an
ellipsoid. The semi-axes come from a bounded exponential and are
redrawn until both eccentricities are at most ``MB_MAX_ECC``.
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
    gen_bounded_exp,
    iso_surface,
    poly_threshold,
)

if TYPE_CHECKING:  # annotations only
    from typing import Self
    from collections.abc import Sequence

    import numpy.typing as npt


@MbFactory.register("ellipsoid")
class EllipGen(MbGen):
    """Ellipsoidal membrane generator.

    A draw takes, in this order, a centre uniform in the VOI box, a
    thickness uniform in ``thick_rg`` and a rotation (all from ``random``),
    then three semi-axes from an exponential of scale ``8 * min_axis``
    bounded to ``[min_axis, max_axis]`` (``np.random``), redrawn until both
    eccentricities are at most ``max_ecc``. Fixed values replace their
    draws after they are made, so a seeded run consumes the same random
    numbers whatever is fixed.

    A draw fails with :class:`~polnet.sample.membranes.mb.MbError` after
    1e6 sets of semi-axes over ``max_ecc``, and with the ``RuntimeError``
    of ``gen_bounded_exp`` when its first 1e6 - 1 exponential draws miss
    the bounds (as with ``max_axis < min_axis``).

    Args:
        thick_rg (tuple[float, float]): Bilayer thickness ``(min, max)`` in A.
        occ_rg (tuple[float, float]): Target occupancy ``(min, max)``, a
            fraction of the VOI.
        over_tol (float): Overlap tolerance fraction.
        max_ecc (float): Largest eccentricity ``sqrt(1 - (b / a)**2)`` of
            each shorter semi-axis ``b`` against the longest ``a``.
        min_axis (float): Smallest semi-axis drawn, in A.
        max_axis (float | None): Largest semi-axis drawn, in A; ``None``
            takes ``sqrt(3) * max(voi_shape) * v_size``, the diagonal of the
            cube on the longest VOI side.
        center (tuple[float, float, float] | None): Fixed centre in A (VOI
            frame, before the rotation about the volume centre); ``None``
            draws it.
        axes (tuple[float, float, float] | None): Fixed semi-axes
            ``(a, b, c)`` in A; ``None`` draws them. Fixed axes are not
            checked against ``max_ecc``; the draw they replace still is.
        rot_q (tuple[float, float, float, float] | None): Fixed quaternion
            ``(w, x, y, z)``; ``None`` draws it.

    Raises:
        ValueError: As :class:`~polnet.sample.membranes.mb.MbGen` raises for
            ``thick_rg`` and ``occ_rg``.
    """

    _ECC_MAX_TRIES = int(1e6)

    def __init__(
        self,
        thick_rg: tuple[float, float],
        occ_rg: tuple[float, float],
        over_tol: float,
        max_ecc: float,
        min_axis: float,
        max_axis: float | None = None,
        center: tuple[float, float, float] | None = None,
        axes: tuple[float, float, float] | None = None,
        rot_q: tuple[float, float, float, float] | None = None,
    ) -> None:
        super().__init__(
            thick_rg=thick_rg,
            occ_rg=occ_rg,
            over_tol=over_tol,
        )
        self._max_ecc = max_ecc
        self._min_axis = min_axis
        self._max_axis = max_axis
        self._center = (
            None if center is None else tuple(float(c) for c in center)
        )
        self._axes = None if axes is None else tuple(float(a) for a in axes)
        self._rot_q = None if rot_q is None else tuple(float(q) for q in rot_q)

    @classmethod
    def from_params(cls, params: dict) -> "Self":
        """Build a generator from the keys of an ``.mbs`` file.

        Args:
            params (dict): The keys and values of an ``.mbs`` file. Read,
                with these defaults: ``MB_THICK_RG`` (``(25.0, 35.0)``),
                ``MB_OCC_RG`` (``(0.001, 0.003)``), ``MB_OVER_TOL``
                (``0.0``), ``MB_MAX_ECC`` (``0.75``), ``MB_MIN_AXIS``
                (``75.0``), and ``MB_MAX_AXIS``, ``MB_CENTER_A``,
                ``MB_AXES_A`` and ``MB_ROT_Q`` (``None``).

        Returns:
            EllipGen: The generator.

        Raises:
            ValueError: If the ``MB_THICK_RG`` or the ``MB_OCC_RG`` range
                is not valid.
        """
        return cls(
            thick_rg=params.get("MB_THICK_RG", (25.0, 35.0)),
            occ_rg=params.get("MB_OCC_RG", (0.001, 0.003)),
            over_tol=params.get("MB_OVER_TOL", 0.0),
            max_ecc=params.get("MB_MAX_ECC", 0.75),
            min_axis=params.get("MB_MIN_AXIS", 75.0),
            max_axis=params.get("MB_MAX_AXIS", None),
            center=params.get("MB_CENTER_A", None),
            axes=params.get("MB_AXES_A", None),
            rot_q=params.get("MB_ROT_Q", None),
        )

    def _draw(self, voi_shape: tuple[int, int, int], v_size: float) -> dict:
        """Draw one membrane's parameters; a fixed one replaces its draw.

        Every parameter is drawn from the global RNGs, in a fixed order,
        even when a fixed value then replaces it, so a seeded run consumes
        the same random numbers whatever is fixed.

        Raises:
            MbError: If no set of semi-axes meets the eccentricity
                constraint in ``_ECC_MAX_TRIES`` draws.
            RuntimeError: If ``gen_bounded_exp`` finds no semi-axis within
                its bounds.
        """
        max_axis = (
            self._max_axis
            if self._max_axis is not None
            else math.sqrt(3) * max(voi_shape) * v_size
        )

        center = tuple(
            (
                voi_shape[0] * v_size * random.random(),
                voi_shape[1] * v_size * random.random(),
                voi_shape[2] * v_size * random.random(),
            )
        )
        thick = random.uniform(self._thick_rg[0], self._thick_rg[1])
        rot_q = gen_rand_unit_quaternion()

        # Find semi-axes satisfying eccentricity constraint
        for _ in range(self._ECC_MAX_TRIES):
            axes = np.sort(
                np.array(
                    [
                        gen_bounded_exp(
                            8.0 * self._min_axis, self._min_axis, max_axis
                        ),
                        gen_bounded_exp(
                            8.0 * self._min_axis, self._min_axis, max_axis
                        ),
                        gen_bounded_exp(
                            8.0 * self._min_axis, self._min_axis, max_axis
                        ),
                    ]
                )
            )[::-1]
            ecc1 = math.sqrt(1 - (axes[1] / axes[0]) ** 2)
            ecc2 = math.sqrt(1 - (axes[2] / axes[0]) ** 2)
            if ecc1 <= self._max_ecc and ecc2 <= self._max_ecc:
                break
        else:
            raise MbError(
                "Could not generate ellipsoid with the specified maximum "
                "eccentricity"
            )

        if self._center is not None:
            center = self._center
        if self._axes is not None:
            axes = np.array(self._axes, dtype=np.float64)
        if self._rot_q is not None:
            rot_q = np.array(self._rot_q, dtype=np.float64)
        return {"center": center, "axes": axes, "rot_q": rot_q, "thick": thick}

    def _build(self, voi_shape: tuple[int, int, int], v_size: float) -> Mb:
        """Generate one ellipsoidal membrane from drawn parameters.

        Raises:
            MbError: If the eccentricity constraint cannot be met, a
                semi-axis does not exceed half the thickness, or the
                membrane has zero volume.
            RuntimeError: If no semi-axis can be drawn within its bounds.
        """
        return self.build_from_params(
            voi_shape, v_size, **self._draw(voi_shape, v_size)
        )

    def build_from_params(
        self,
        voi_shape: tuple[int, int, int],
        v_size: float,
        *,
        center: "Sequence[float]",
        axes: "npt.ArrayLike",
        rot_q: "npt.ArrayLike",
        thick: float,
    ) -> Mb:
        """Build an ellipsoidal membrane from explicit parameters.

        ``rot_q`` rotates the whole volume about the volume centre
        (``tomo_rotate``): the ellipsoid centred at ``center`` is rotated
        *around the VOI centre*, not around itself.

        Args:
            voi_shape (tuple[int, int, int]): VOI shape ``(X, Y, Z)``, in
                voxels per axis.
            v_size (float): Voxel size in A.
            center (Sequence[float]): ``(3,)`` centre in A, VOI frame,
                before the rotation.
            axes (npt.ArrayLike): ``(3,)`` semi-axes ``(a, b, c)`` in A,
                along x, y and z before the rotation.
            rot_q (npt.ArrayLike): Quaternion ``(w, x, y, z)``,
                normalised here; a float64 array is normalised in place.
            thick (float): Bilayer thickness in A.

        Returns:
            Mb: The membrane with its mask and surface,
            :attr:`~polnet.sample.membranes.mb.Mb.shape`
            the rotated implicit ``(x / a)**2 + (y / b)**2 + (z / c)**2 - 1``
            about the centre (negative inside, dimensionless, not a
            distance) and a geometry of ``type``, ``center_A``,
            ``semi_axes_A``, ``rot_q_wxyz`` and ``rotation_center_A``.

        Raises:
            MbError: If a semi-axis does not exceed half of ``thick``
                (the inner semi-axis is then zero or negative), or if the
                rotated mask is empty.
            ValueError: If ``rot_q`` does not have 4 elements.
        """
        axes = np.asarray(axes, dtype=np.float64)
        rot_q = np.asarray(rot_q, dtype=np.float64)
        thick = float(thick)
        a, b, c = float(axes[0]), float(axes[1]), float(axes[2])
        center_arr = np.array([float(x) for x in center])

        # --- geometry ---

        t_v = 0.5 * thick / v_size
        a_v, b_v, c_v = a / v_size, b / v_size, c / v_size
        ao_v, bo_v, co_v = a_v + t_v, b_v + t_v, c_v + t_v
        ai_v, bi_v, ci_v = a_v - t_v, b_v - t_v, c_v - t_v
        if min(ai_v, bi_v, ci_v) <= 0:
            raise MbError(
                f"Inner semi-axes ({ai_v:.2f}, {bi_v:.2f}, {ci_v:.2f}) vx "
                f"are not all positive (semi-axes=({a:.1f}, {b:.1f}, "
                f"{c:.1f}) A, thick={thick:.1f} A, v_size={v_size:.1f} A). "
                "Every semi-axis must exceed half the bilayer thickness."
            )
        p0_v = center_arr / v_size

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
            + ((Y - p0_v[1]) / bo_v) ** 2
            + ((Z - p0_v[2]) / co_v) ** 2
        )
        R_i = (
            ((X - p0_v[0]) / ai_v) ** 2
            + ((Y - p0_v[1]) / bi_v) ** 2
            + ((Z - p0_v[2]) / ci_v) ** 2
        )
        mask = tomo_rotate(np.logical_and(R_i >= 1, R_o <= 1), rot_q, order=0)
        if mask.sum() == 0:
            raise MbError(
                "Generated membrane has zero volume. Try changing "
                "its parameters."
            )

        R_i = (
            ((X - p0_v[0]) / a_v) ** 2
            + ((Y - p0_v[1]) / b_v) ** 2
            + ((Z - p0_v[2]) / c_v) ** 2
        )
        R_i = tomo_rotate(R_i, rot_q, mode="reflect")
        surf = iso_surface(R_i, 1)
        add_sfield_to_poly(
            surf, mask, "mb_mask", dtype="int", interp="NN", mode="points"
        )
        surf = poly_threshold(surf, "mb_mask", mode="points", low_th=0.5)

        # Shape field: the rotated implicit whose level 1 is the
        # mid-surface, shifted so it is zero there and negative inside.
        # Rotated exactly (coordinates pulled back through the same
        # rotation tomo_rotate applies) rather than resampled: the spline
        # resampling above rings into spurious negative pockets at the
        # box corners, which the surface hides behind mb_mask.
        Xr, Yr, Zr = rotated_voxel_coords(X, Y, Z, rot_q, voi_shape)
        shape = (
            ((Xr - p0_v[0]) / a_v) ** 2
            + ((Yr - p0_v[1]) / b_v) ** 2
            + ((Zr - p0_v[2]) / c_v) ** 2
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
                "type": "ellipsoid",
                "center_A": [float(x) for x in center_arr],
                "semi_axes_A": [a, b, c],
                "rot_q_wxyz": [float(x) for x in rot_q],
                # tomo_rotate rotates about the volume centre, in voxels
                # 0.5 * (n - 1), i.e. this point in A
                "rotation_center_A": [
                    0.5 * (float(n) - 1.0) * v_size for n in voi_shape
                ],
            },
        )
