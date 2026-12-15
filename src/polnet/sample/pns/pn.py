"""Cytosolic protein generator (``.pns`` parameters).

Contains :class:`PnGen`, which turns a ``.pns`` parameter set and the
collision footprint of its template into the monomer surface, the
carving mask and the placement parameters that a SAWLC network reads.
"""

import random
from typing import TYPE_CHECKING

import numpy as np

from ...templates import cache as template_cache
from ...utils.affine import (
    poly_scale,
    poly_translate,
)
from ...utils.poly import (
    poly_decimate,
    poly_diam,
)
from ...utils.utils import (
    iso_surface,
    lin_map,
    vol_cube,
)

if TYPE_CHECKING:
    from typing import Self
    import vtk

    from ...templates.registry import Registry


class PnGen:
    """Monomer model and placement parameters of one ``.pns``.

    Pre-processes the template's collision footprint, builds its decimated
    isosurface and holds the parameters the SAWLC network reads. The
    network, not this class, places the monomers.

    The footprint is min-max normalised to ``[0, 1]`` (a constant map is
    left as it is), embedded in the middle of a cube of its longest side
    and zeroed below ``mmer_iso``, on a copy: ``model`` is not modified.
    The surface is the ``mmer_iso`` isosurface of that cube, decimated and
    translated so that the cube centre is the origin. Its coordinates are
    voxels times the scale, which is 1 until :meth:`set_scale` is called.

    Args:
        surf_dec (float): Target reduction of the isosurface's polygon
            count, passed to :func:`~polnet.utils.poly.poly_decimate`.
        mmer_id (str): Monomer identifier (``MMER_ID``); stored only.
        model (np.ndarray): ``(X, Y, Z)`` density map of the monomer footprint.
        mmer_iso (float): Iso-threshold (``MMER_ISO``) on the normalised
            footprint, for the mask and for the surface.
        pmer_l (float): Link length in monomer diameters (``PMER_L``): the
            sample passes it times :attr:`surf_diam` as the ``l_length`` of
            the network.
        pmer_l_max (float): Maximum polymer length in A (``PMER_L_MAX``).
        pmer_occ_rg (tuple[float, float]): ``(min, max)`` of the target
            occupancy (``PMER_OCC``), a percentage as
            :class:`~polnet.sample.pns.pn_network.NetSAWLC` reads it.
        pmer_over_tol (float): Overlap tolerance (``PMER_OVER_TOL``), a
            fraction of a monomer's surface vertices. It is not checked
            here: the network accepts it in ``[0, 1]``.

    Raises:
        TypeError: If ``model`` is a non-empty array that is not 3-D.
    """

    def __init__(
        self,
        surf_dec: float,
        mmer_id: str,
        model: np.ndarray,
        mmer_iso: float,
        pmer_l: float,
        pmer_l_max: float,
        pmer_occ_rg: tuple[float, float],
        pmer_over_tol: float = 0.0,
    ) -> None:
        self.__mmer_id = mmer_id
        self.__model = model
        self.__mmer_iso = mmer_iso
        self.__pmer_l = pmer_l
        self.__pmer_l_max = pmer_l_max
        self.__pmer_occ_rg = pmer_occ_rg
        self.__pmer_over_tol = pmer_over_tol
        self.__surf_dec = surf_dec
        self.__scale = 1.0
        self.__gen_model()

    @property
    def pmer_l(self) -> float:
        """Link length in monomer diameters (``PMER_L``)."""
        return self.__pmer_l

    @property
    def pmer_l_max(self) -> float:
        """Maximum polymer length in A (``PMER_L_MAX``)."""
        return self.__pmer_l_max

    def __gen_model(self) -> None:
        """Pre-process the footprint and build the monomer surface."""
        self.__model = lin_map(self.__model, lb=0, ub=1)
        self.__model = vol_cube(self.__model)
        self.__model_mask = self.__model < self.__mmer_iso
        self.__model[self.__model_mask] = 0.0
        self.__model_surf = iso_surface(
            self.__model, self.__mmer_iso, closed=False, normals=None
        )
        # The isosurface is closed here and the decimation opens it:
        # poly_decimate records on its output the volume the closed
        # one encloses, which Monomer.vol returns (the occupancy).
        self.__model_surf = poly_decimate(self.__model_surf, self.__surf_dec)
        self.__model_center = 0.5 * (
            np.asarray(self.__model.shape, dtype=float) - 1
        )
        self.__model_surf = poly_translate(
            self.__model_surf, -self.__model_center
        )

    def set_scale(self, scale: float) -> None:
        """Rescale the monomer surface to an absolute scale.

        The surface is scaled by ``scale`` over the current scale, so its
        coordinates become the voxel ones times ``scale`` whatever was set
        before; the sample passes the voxel size, which gives A. The
        enclosed volume recorded on the surface is rescaled with it.

        Args:
            scale (float): New scale; the initial one is 1.
        """
        self.__model_surf = poly_scale(self.__model_surf, scale / self.__scale)
        self.__scale = scale

    @property
    def surf_diam(self) -> float:
        """Diameter of :attr:`surf` (:func:`~polnet.utils.poly.poly_diam`)."""
        return poly_diam(self.__model_surf)

    def rnd_occ(self) -> float:
        """Return a target occupancy drawn from the configured range.

        Returns:
            float: One ``random.uniform`` draw in ``pmer_occ_rg``.
        """
        return random.uniform(self.__pmer_occ_rg[0], self.__pmer_occ_rg[1])

    @property
    def over_tolerance(self) -> float:
        """Overlap tolerance, a fraction of a monomer's surface vertices."""
        return self.__pmer_over_tol

    @property
    def surf(self) -> "vtk.vtkPolyData":
        """The monomer surface (``vtk.vtkPolyData``) at the current scale."""
        return self.__model_surf

    @property
    def model(self) -> np.ndarray:
        """The pre-processed footprint cube, zero below ``MMER_ISO``."""
        return self.__model

    @property
    def mask(self) -> np.ndarray:
        """Bool cube, ``True`` where the footprint is below ``MMER_ISO``."""
        return self.__model_mask

    @property
    def svol(self) -> np.ndarray:
        """The array of :attr:`mask`, as the sub-volume that carves the VOI."""
        return self.__model_mask

    @classmethod
    def from_params(
        cls,
        params: dict,
        registry: "Registry",
        surf_dec: float,
        v_size: float,
    ) -> "Self":
        """Build a generator from the keys of a ``.pns`` file.

        The surface of the result is in voxels until the caller sets its
        scale with :meth:`set_scale`.

        Args:
            params (dict): The keys and values of a ``.pns`` file. Read:
                ``MMER_ID``, ``MMER_ISO``, ``PMER_L``, ``PMER_L_MAX`` and
                ``PMER_OCC`` (required), and ``PMER_OVER_TOL`` (default
                ``0.0``). A ``PMER_OCC`` given as one number ``v`` is
                replaced, in this dict, by ``(v, v)``.
            registry (polnet.templates.Registry): Loaded template registry;
                ``MMER_ID`` is the code of the template whose collision
                footprint is the monomer model.
            surf_dec (float): Target reduction of the isosurface's polygon
                count (:func:`~polnet.utils.poly.poly_decimate`).
            v_size (float): Voxel size in A, passed to
                :func:`polnet.templates.cache.footprint` for the footprint.

        Returns:
            PnGen: The generator, at scale 1.

        Raises:
            ValueError: If ``params`` holds ``MMER_SVOL``, which is not a
                ``.pns`` key.
            KeyError: If a required key is missing, or ``MMER_ID`` is not
                a code of ``registry``.
        """
        if "MMER_SVOL" in params:
            raise ValueError(
                "MMER_SVOL is not a .pns key: the monomer density "
                "comes from the template registry "
                "(data/templates/registry.yaml) and MMER_ID is the "
                "registry code. Remove MMER_SVOL."
            )

        # Check if PMER_OCC is a float or a tuple
        if isinstance(params["PMER_OCC"], (int, float)):
            params["PMER_OCC"] = (params["PMER_OCC"], params["PMER_OCC"])

        code = params["MMER_ID"]
        mmer_svol = template_cache.footprint(registry, code, v_size)
        return cls(
            surf_dec=surf_dec,
            mmer_id=code,
            model=mmer_svol,
            mmer_iso=params["MMER_ISO"],
            pmer_l=params["PMER_L"],
            pmer_l_max=params["PMER_L_MAX"],
            pmer_occ_rg=params["PMER_OCC"],
            pmer_over_tol=params.get("PMER_OVER_TOL", 0.0),
        )
