"""Rigid filament unit loaded from a density array.

Defines :class:`FootprintUnit`, which normalises a density array and
builds its isosurface. It is shared by the repeat units backed by a
density array:
:class:`~polnet.sample.filaments.mt.dimer.MTDimer`,
:class:`~polnet.sample.filaments.actin.subunit.ActinSubunit` and
:class:`~polnet.sample.filaments.actin.arp23.Arp23Unit`. It knows
nothing about tubulin, actin or any local-frame convention; that
belongs to the caller. The input array is normally a template registry
footprint (:func:`polnet.templates.cache.footprint`), but any cubic
array whose centre voxel is the local origin works.
"""

from typing import TYPE_CHECKING

import numpy as np
import vtk

from ...utils.affine import (
    poly_scale,
    poly_translate,
)
from ...utils.poly import poly_decimate
from ...utils.utils import (
    iso_surface,
    lin_map,
    vol_cube,
)

if TYPE_CHECKING:  # annotations only
    import numpy.typing as npt


class FootprintUnit:
    """Rigid unit loaded from a density array.

    Exposes the density sub-volume as :attr:`tomo` and the VTK surface
    as :attr:`vtp`. The surface is centred at the origin and scaled
    to A; the density is in [0, 1] with voxel size :attr:`v_size`.
    """

    def __init__(
        self,
        tomo: "npt.ArrayLike",
        v_size: float,
        mmer_iso: float,
        surf_dec: float = 0.9,
    ) -> None:
        """Normalise a density array and build its isosurface.

        Args:
            tomo (npt.ArrayLike): Density array of any float dtype,
                normally a template registry footprint
                (:func:`polnet.templates.cache.footprint`): cubic,
                odd side, centre voxel = local origin.
            v_size (float): Voxel size in A; must be > 0.
            mmer_iso (float): Iso-threshold in the [0, 1] normalised
                density range.
            surf_dec (float): Polygon decimation ratio for the
                isosurface.

        Raises:
            ValueError: If v_size <= 0, if mmer_iso is outside
                (0, 1), or if the isosurface is empty.
        """
        if v_size <= 0:
            raise ValueError("v_size must be > 0.")
        if not (0.0 < mmer_iso < 1.0):
            raise ValueError(
                "mmer_iso must be in (0, 1) after density normalisation."
            )

        self.__v_size: float = float(v_size)
        self.__mmer_iso: float = float(mmer_iso)

        tomo = np.asarray(tomo).astype(np.float32)
        tomo = lin_map(tomo, lb=0, ub=1)

        tomo = vol_cube(tomo)
        tomo[tomo < mmer_iso] = 0.0

        surf = iso_surface(tomo, mmer_iso, closed=False)
        surf = poly_decimate(surf, surf_dec)
        center = 0.5 * (np.asarray(tomo.shape, dtype=float) - 1)
        surf = poly_translate(surf, -center)
        surf = poly_scale(surf, self.__v_size)

        if surf.GetNumberOfPoints() == 0:
            raise ValueError(
                "Isosurface is empty. Check mmer_iso and the input "
                "density array."
            )

        self.__tomo: np.ndarray = tomo
        self.__vtp: vtk.vtkPolyData = surf

    @property
    def vtp(self) -> vtk.vtkPolyData:
        """VTK polygon surface of the unit, centred at origin (A)."""
        return self.__vtp

    @property
    def tomo(self) -> np.ndarray:
        """Density sub-volume of the unit, values in [0, 1]."""
        return self.__tomo

    @property
    def v_size(self) -> float:
        """Voxel size in A."""
        return self.__v_size

    @property
    def mmer_iso(self) -> float:
        """Iso-threshold used to build the surface."""
        return self.__mmer_iso
