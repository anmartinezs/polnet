"""Membrane data holder and abstract shape generator.

* :class:`Mb`: one membrane draw, with its bilayer thickness, the shape
  field of the mid-surface, the generator's geometry and, optionally, a
  binary mask and a VTK surface with their insertion methods.
* :class:`MbGen`: the abstract generator. Subclasses implement
  ``_build()``; ``build()`` returns one draw and ``generate_set()``
  fills a VOI up to a target occupancy.
* :class:`MbSetResult`: what ``generate_set()`` returns.
* :func:`rotated_voxel_coords`: voxel coordinates pulled back through
  the rotation ``tomo_rotate`` applies, for the rotated generators.
* :class:`MbError`: the exception of a failed membrane draw.
* :class:`MbUnavailableError`: the exception of a generator that cannot
  run on this machine, whatever the draw.
"""

from abc import (
    ABC,
    abstractmethod,
)
import math
import random
from typing import TYPE_CHECKING, NamedTuple

import numpy as np
import vtk
from scipy.ndimage import binary_dilation

from ...logging_conf import _LOGGER as logger
from ...utils.affine import (
    poly_scale,
)
from ...utils.poly import (
    poly_mask,
)
from ...utils.utils import (
    insert_svol_tomo,
)

if TYPE_CHECKING:  # annotations only
    from typing import Self
    from collections.abc import Sequence

    import numpy.typing as npt


class Mb:
    """One membrane draw: thickness, shape field, geometry, mask and surface.

    Built by the generators (``MbGen._build`` and ``MbGen._build_shape``).
    A shape-only draw (``mask`` and ``surf`` both ``None``, as the curvatubes
    generator builds it for :meth:`MbGen.build` with ``full_draw=False``)
    carries neither mask nor surface: :attr:`mask`, :attr:`vtp`, :attr:`vol`,
    :meth:`masking` and :meth:`insert_svol` then raise ``ValueError``.

    Args:
        voi_shape (tuple[int, int, int]): VOI shape ``(X, Y, Z)`` in voxels.
        v_size (float): Voxel size in A.
        thick (float): Bilayer thickness in A.
        mask (np.ndarray | None): ``(X, Y, Z)`` bool occupancy mask of the
            bilayer, held as given (not copied); ``None`` for a draw that
            is shape-only.
        surf (vtk.vtkPolyData | None): Surface of the mid-plane; given
            together with ``mask``, or ``None`` with it.
        shape (np.ndarray | None): Shape field of the mid-surface, an
            ``(X, Y, Z)`` array on the VOI grid (node ``i`` at
            ``i * v_size``, VOI frame): **negative inside**, zero on the
            mid-surface, positive outside, in the generator's own units.
            Held as a read-only float32 array; an input that is already
            contiguous float32 is not copied and becomes read-only itself.
        geometry (dict | None): Provenance of the draw (type, centre, radii,
            rotation...), which the lipid adapter records in the sidecar;
            held as a shallow copy.

    Raises:
        TypeError: If ``voi_shape`` does not have length 3.
        ValueError: If ``v_size`` is not positive, if only one of ``mask``
            and ``surf`` is given, or if ``mask`` or ``shape`` does not have
            the shape ``voi_shape``.
    """

    def __init__(
        self,
        voi_shape: tuple[int, int, int],
        v_size: float,
        thick: float,
        mask: np.ndarray | None,
        surf: vtk.vtkPolyData | None,
        shape: np.ndarray | None = None,
        geometry: dict | None = None,
    ) -> None:
        if not hasattr(voi_shape, "__len__") or len(voi_shape) != 3:
            raise TypeError("voi_shape must have length 3")
        if v_size <= 0:
            raise ValueError("v_size must be positive")
        if (mask is None) != (surf is None):
            raise ValueError("mask and surf are given together or not at all")
        if mask is not None and mask.shape != tuple(voi_shape):
            raise ValueError("mask shape must match voi_shape")
        if shape is not None:
            shape = np.ascontiguousarray(shape, dtype=np.float32)
            if shape.shape != tuple(voi_shape):
                raise ValueError("shape field shape must match voi_shape")
            shape.flags.writeable = False

        self._voi_shape = tuple(voi_shape)
        self._v_size = float(v_size)
        self._thick = float(thick)
        self._mask = mask
        self._surf = surf
        self._shape = shape
        self._geometry = None if geometry is None else dict(geometry)

    @property
    def thick(self) -> float:
        """Bilayer thickness in A."""
        return self._thick

    def _require_full_draw(self, what: str) -> None:
        """Raise ``ValueError`` when this ``Mb`` is a shape-only draw.

        Such a draw has no ``mask`` and no ``surf``.
        """
        if self._mask is None:
            raise ValueError(
                f"this Mb has no {what}: it is a shape-only draw "
                "(MbGen.build(..., full_draw=False)); build it with "
                "full_draw=True for the mask and the surface"
            )

    @property
    def vol(self) -> float:
        """Volume of the mask in A^3; raises on a shape-only draw."""
        self._require_full_draw("mask")
        return float(self._mask.sum()) * self._v_size**3

    @property
    def mask(self) -> np.ndarray:
        """A copy of the bool mask; raises on a shape-only draw."""
        self._require_full_draw("mask")
        return self._mask.copy()

    @property
    def vtp(self) -> vtk.vtkPolyData:
        """The surface itself, not a copy; raises on a shape-only draw."""
        self._require_full_draw("surface")
        return self._surf

    @property
    def shape(self) -> np.ndarray | None:
        """The shape field, read-only float32 ``(X, Y, Z)``, or ``None``."""
        return self._shape

    @property
    def geometry(self) -> dict | None:
        """A shallow copy of the draw's provenance, or ``None``."""
        return None if self._geometry is None else dict(self._geometry)

    def masking(self, ext_mask: np.ndarray) -> None:
        """Clear the mask outside a domain and clip the surface to it.

        In place: the mask voxels where ``ext_mask`` is False are cleared
        and the surface cells with a vertex there are removed
        (``poly_mask``). :attr:`shape` is left whole: the field is global
        and clipping it is the consumer's business.

        Args:
            ext_mask (np.ndarray): ``(X, Y, Z)`` bool domain to keep.

        Raises:
            TypeError: If ``ext_mask`` is not a boolean ndarray.
            ValueError: If ``ext_mask`` does not have the VOI's shape, or on
                a shape-only draw.
        """
        if not isinstance(ext_mask, np.ndarray) or ext_mask.dtype != bool:
            raise TypeError("ext_mask must be a boolean ndarray")
        if ext_mask.shape != self._voi_shape:
            raise ValueError("ext_mask shape must match voi_shape")
        self._require_full_draw("mask")
        self._mask[~ext_mask] = False
        self._surf = poly_mask(self._surf, ext_mask)

    def insert_svol(
        self,
        target: np.ndarray,
        mode: str = "mask",
        merge: str = "max",
        grow: int = 0,
    ) -> None:
        """Stamp the membrane's mask into a volume of the VOI's shape.

        The stamp is ``insert_svol_tomo`` about the VOI centre, which is not
        an exact copy of the mask: the last plane of every axis is left
        as it was. Along an axis of ``4k + 3`` voxels (7, 11, ...) the
        mask also lands one voxel further on, the half-integer centre
        being rounded to the even voxel: the first plane is left as it
        was too, and the last two planes of the mask are not stamped.

        Args:
            target (np.ndarray): ``(X, Y, Z)`` volume, modified in place.
            mode (str): ``"mask"`` stamps the mask; ``"voi"`` its
                complement, the mask dilated ``grow`` times first.
            merge (str): How the stamp combines with ``target``: ``"min"``,
                ``"max"``, ``"sum"`` or ``"insert"``.
            grow (int): Dilation iterations of the mask in ``"voi"`` mode;
                none below 1.

        Raises:
            TypeError: If ``target`` is not a 3-D ndarray.
            ValueError: If ``target`` does not have the VOI's shape, if
                ``merge`` or ``mode`` is not one of its values, or on a
                shape-only draw.
        """
        if not isinstance(target, np.ndarray) or target.ndim != 3:
            raise TypeError("target must be a 3D ndarray")
        if target.shape != self._voi_shape:
            raise ValueError("target shape must match voi_shape")
        if merge not in ("min", "max", "sum", "insert"):
            raise ValueError(f"Invalid merge mode: {merge}")
        if mode not in ("mask", "voi"):
            raise ValueError(f"Invalid mode: {mode}")
        self._require_full_draw("mask")

        if mode == "mask":
            hold = self._mask
        else:
            hold = (
                ~binary_dilation(self._mask, iterations=grow)
                if grow >= 1
                else ~self._mask
            )
        insert_svol_tomo(
            hold, target, 0.5 * np.asarray(self._voi_shape), merge=merge
        )


class MbSetResult(NamedTuple):
    """What :meth:`MbGen.generate_set` returns.

    Attributes:
        voi (np.ndarray): ``(X, Y, Z)`` bool VOI left after the inserted
            membranes were carved out of a copy of the input.
        mask (np.ndarray): ``(X, Y, Z)`` bool volume the inserted membranes'
            masks were stamped into (:meth:`Mb.insert_svol`).
        vtp (vtk.vtkPolyData): The inserted membranes' surfaces, scaled to
            A; empty when none was inserted.
        num_mbs (int): Number of membranes inserted.
        mb_occupancy (float): Mask voxels over VOI voxels as the generator
            counts them (its ``generate_set`` says over which VOI).
        shapes (tuple[np.ndarray | None, ...]): One :attr:`Mb.shape` per
            inserted membrane, in insertion order; an entry is ``None`` for
            a generator without shape field.
    """

    voi: np.ndarray
    mask: np.ndarray
    vtp: vtk.vtkPolyData
    num_mbs: int
    mb_occupancy: float
    shapes: tuple[np.ndarray | None, ...] = ()


class MbGen(ABC):
    """Abstract membrane generator.

    A subclass implements :meth:`from_params` and ``_build``, one membrane
    per call. :meth:`build` returns one draw and :meth:`generate_set`
    inserts draws in a VOI up to a target occupancy.

    Args:
        thick_rg (tuple[float, float]): Bilayer thickness ``(min, max)`` in A.
        occ_rg (tuple[float, float]): ``(min, max)`` target occupancy, a
            fraction of the VOI's voxels.
        over_tol (float): Fraction of a membrane's voxels that may fall
            outside the free VOI before :meth:`generate_set` rejects it.

    Raises:
        ValueError: If a thickness is not positive, an occupancy is
            negative, or a range is not ``(min, max)``.
    """

    def __init__(
        self,
        thick_rg: tuple[float, float],
        occ_rg: tuple[float, float],
        over_tol: float,
    ) -> None:
        if thick_rg[0] <= 0 or thick_rg[1] <= 0:
            raise ValueError("thick_rg values must be positive")
        if thick_rg[0] > thick_rg[1]:
            raise ValueError("thick_rg must be (min, max)")
        if occ_rg[0] < 0 or occ_rg[1] < 0:
            raise ValueError("occ_rg values must be non-negative")
        if occ_rg[0] > occ_rg[1]:
            raise ValueError("occ_rg must be (min, max)")

        self._thick_rg = thick_rg
        self._occ_rg = occ_rg
        self._over_tol = over_tol

    def rnd_occ(self) -> float:
        """Return a target occupancy drawn from the configured range.

        Returns:
            float: One ``random.uniform`` draw in ``occ_rg``.
        """
        return random.uniform(self._occ_rg[0], self._occ_rg[1])

    @property
    def over_tolerance(self) -> float:
        """The overlap tolerance, a fraction of a membrane's voxels."""
        return self._over_tol

    @classmethod
    @abstractmethod
    def from_params(cls, params: dict) -> "Self":
        """Build a generator from the keys of an ``.mbs`` file.

        Args:
            params (dict): The keys and values of an ``.mbs`` file.

        Returns:
            MbGen: The generator.
        """
        raise NotImplementedError

    @abstractmethod
    def _build(self, voi_shape: tuple[int, int, int], v_size: float) -> Mb:
        """Generate one membrane, mask and surface, from random parameters.

        Args:
            voi_shape (tuple[int, int, int]): ``(X, Y, Z)`` of the VOI in
                voxels.
            v_size (float): Voxel size in A.

        Returns:
            Mb: The :class:`Mb` of the draw.

        Raises:
            MbError: If the draw gives no valid membrane.
        """
        raise NotImplementedError

    def _build_shape(
        self, voi_shape: tuple[int, int, int], v_size: float
    ) -> Mb:
        """Make the shape-only draw: :attr:`Mb.shape` and geometry.

        It is the draw of the lipid adapter, with no mask and no surface.

        Must consume the global RNG exactly as :meth:`_build` does and raise
        :class:`MbError` under exactly the same conditions, so that a seed
        gives the same membrane either way. Generators without a cheaper
        shape-only route keep the full build.

        Args:
            voi_shape (tuple[int, int, int]): Volume shape in voxels.
            v_size (float): Voxel size in A.

        Returns:
            Mb: An :class:`Mb` whose :attr:`Mb.shape` is set.
        """
        return self._build(voi_shape, v_size)

    def build(
        self,
        voi_shape: tuple[int, int, int],
        v_size: float,
        *,
        full_draw: bool = True,
    ) -> Mb:
        """Build **one** membrane on the VOI grid, outside the occupancy loop.

        One generator draw as an :class:`Mb`, with no VOI carving and no
        overlap check. The atomistic lipid path calls it with
        ``full_draw=False`` and reads the draw's :attr:`Mb.shape`.

        Args:
            voi_shape (tuple[int, int, int]): VOI shape ``(X, Y, Z)``, in
                voxels per axis.
            v_size (float): Voxel size in A.
            full_draw (bool): Whether the draw is full or shape-only.
                ``True``, a full draw, gives the :class:`Mb` the binary
                mask and the surface :meth:`generate_set` works on.
                ``False``, a shape-only draw, asks only for what the
                lipid path reads (:attr:`Mb.shape`, :attr:`Mb.geometry`,
                :attr:`Mb.thick`), the same draw from the same random
                numbers: the curvatubes generator then builds neither
                mask nor surface, while the sphere, the ellipsoid and
                the toroid, which have no shape-only route, build both
                all the same.

        Returns:
            Mb: The draw.

        Raises:
            MbError: If the draw gives no valid membrane; each generator
                has its own conditions.
        """
        if full_draw:
            return self._build(voi_shape, v_size)
        return self._build_shape(voi_shape, v_size)

    def generate_set(
        self,
        *,
        voi: np.ndarray,
        v_size: float,
        bg_voi: np.ndarray | None = None,
        max_mbtries: int = 10,
        grow: int = 0,
    ) -> MbSetResult:
        """Insert membranes in a VOI until a target occupancy is reached.

        The target is one :meth:`rnd_occ` draw, compared with the mask
        voxels over the voxels **left** in the VOI. Each ``_build`` draw is
        clipped to ``bg_voi`` and rejected when nothing of it is left or
        when more than the overlap tolerance of its voxels fall outside the
        free VOI; otherwise it is stamped into the mask and carved out of
        the VOI. ``max_mbtries`` consecutive rejected draws also end the
        loop, with a warning. The generator itself is not changed.

        Args:
            voi (np.ndarray): ``(X, Y, Z)`` bool VOI; copied, not modified.
            v_size (float): Voxel size in A.
            bg_voi (np.ndarray | None): ``(X, Y, Z)`` bool domain every
                membrane is clipped to (:meth:`Mb.masking`), or ``None`` for
                no clipping.
            max_mbtries (int): Consecutive rejected draws that end the loop.
            grow (int): Dilation iterations of a membrane when it is carved
                out of the VOI.

        Returns:
            MbSetResult: The VOI left, the mask, the surfaces, the count,
            the occupancy reached (over the VOI left) and the shape fields.

        Raises:
            TypeError: If ``bg_voi`` is given and is not a boolean ndarray,
                once a membrane is drawn.
            ValueError: If ``bg_voi`` is given without the VOI's shape, once
                a membrane is drawn.
        """
        voi = voi.copy()
        shape = voi.shape
        mask = np.zeros(shape, dtype=bool)
        app_vtp = vtk.vtkAppendPolyData()
        count_mbs = 0
        shapes = []

        max_occ = self.rnd_occ()
        over_tol = self._over_tol

        def _occupancy() -> float:
            """Return the mask voxels over the voxels left in the VOI."""
            voi_sum = voi.sum()
            return mask.sum() / voi_sum if voi_sum > 0 else 0.0

        def _overlaps(mb: Mb) -> bool:
            """Return whether too much of the draw is outside the free VOI.

            Too much is more than ``over_tol`` of its mask voxels.
            """
            mb_mask = mb.mask
            available = np.logical_and(voi, ~mask)
            overlap = np.logical_and(mb_mask, ~available)
            mb_voxels = mb_mask.sum()
            return (
                (overlap.sum() / mb_voxels) > over_tol
                if mb_voxels > 0
                else False
            )

        count_fails = 0
        while _occupancy() < max_occ:
            try:
                mb = self._build(shape, v_size)

                if bg_voi is not None:
                    mb.masking(bg_voi)
                if mb.vol <= 0:
                    raise MbError("Generated membrane has zero volume.")
                if _overlaps(mb):
                    raise MbError("Membrane overlaps with existing set.")

                mb.insert_svol(mask, mode="mask", merge="max")
                mb.insert_svol(voi, mode="voi", merge="min", grow=grow)
                app_vtp.AddInputData(mb.vtp)
                shapes.append(mb.shape)
                count_mbs += 1
                count_fails = 0

            except MbError as e:
                logger.debug(
                    "Membrane generation try %d failed: %s",
                    count_fails + 1,
                    str(e),
                )
                count_fails += 1
                if count_fails >= max_mbtries:
                    logger.warning(
                        "Failed to insert membrane after %d consecutive "
                        "attempts.",
                        max_mbtries,
                    )
                    break
                continue

        if count_mbs > 0:
            app_vtp.Update()
            surfs = poly_scale(app_vtp.GetOutput(), v_size)
        else:
            surfs = vtk.vtkPolyData()

        return MbSetResult(
            voi=voi,
            mask=mask,
            vtp=surfs,
            num_mbs=count_mbs,
            mb_occupancy=_occupancy(),
            shapes=tuple(shapes),
        )


def rotated_voxel_coords(
    X: np.ndarray,
    Y: np.ndarray,
    Z: np.ndarray,
    rot_q: "npt.ArrayLike",
    voi_shape: "Sequence[int]",
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Voxel coordinates pulled back through the rotation of ``tomo_rotate``.

    ``tomo_rotate(vol, q)`` makes output node ``p`` read the input at
    ``R^T (p - c) + c``, with ``c = 0.5 * (n - 1)`` the volume centre in
    voxels and ``R = quat_to_mat(q / |q|)``. An implicit evaluated at these
    coordinates is the rotated field itself, about the same centre, not a
    resampling of it: the spline resampling's ``reflect`` boundary rings
    into spurious negative pockets at the box corners of a fast-growing
    implicit. The generators use it for :attr:`Mb.shape` only; their mask
    and surface come from the resampled volume.

    Args:
        X (np.ndarray): x coordinates of the voxel grid, centred as the
            generators centre them: ``i - floor(nx / 2)``.
        Y (np.ndarray): The same for y.
        Z (np.ndarray): The same for z.
        rot_q (npt.ArrayLike): Quaternion ``(w, x, y, z)``; a normalised
            copy is used, the argument is not modified.
        voi_shape (Sequence[int]): ``(nx, ny, nz)`` in voxels.

    Returns:
        tuple[np.ndarray, np.ndarray, np.ndarray]: ``(X', Y', Z')``, grids
        of the same shape in the same centred voxel coordinates.
    """
    from ...utils.affine import quat_to_mat, vector_module

    q = np.asarray(rot_q, dtype=np.float64)
    rot = quat_to_mat(q / vector_module(q))
    # tomo_rotate's centre is 0.5 * (n - 1) in index units; the grids are
    # index - floor(n / 2), so the centre in grid coordinates is
    half = [
        0.5 * (float(n) - 1.0) - math.floor(0.5 * float(n)) for n in voi_shape
    ]
    dx, dy, dz = X - half[0], Y - half[1], Z - half[2]
    # R^T applied to the centred coordinates
    Xr = rot[0, 0] * dx + rot[1, 0] * dy + rot[2, 0] * dz + half[0]
    Yr = rot[0, 1] * dx + rot[1, 1] * dy + rot[2, 1] * dz + half[1]
    Zr = rot[0, 2] * dx + rot[1, 2] * dy + rot[2, 2] * dz + half[2]
    return Xr, Yr, Zr


class MbError(Exception):
    """A membrane draw that failed.

    Args:
        message (str): What failed.
    """

    def __init__(self, message: str) -> None:
        super().__init__(message)


class MbUnavailableError(RuntimeError):
    """A membrane generator that cannot run on this machine.

    Not an :class:`MbError` on purpose: another draw would fail in the
    same way, so nothing that retries or skips a failed draw catches it
    and the run stops.

    Args:
        message (str): What is missing and what can be done about it.
    """

    def __init__(self, message: str) -> None:
        super().__init__(message)
