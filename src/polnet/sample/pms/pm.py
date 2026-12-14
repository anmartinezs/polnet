"""Membrane-bound protein generator (``.pms`` parameters).

Contains :class:`PmGen`, which turns a ``.pms`` parameter set and the
collision footprint of its template into the monomer surface
(annotated with its membrane domain), the carving mask and the
placement parameters that a membrane protein network reads; and
``PMER_SIDES``, the accepted ``PMER_SIDE`` values.
"""

import random
from typing import TYPE_CHECKING

import numpy as np

from ..polymers.monomer import MB_DOMAIN_FIELD_STR
from ...logging_conf import _LOGGER as logger
from ...templates import cache as template_cache
from ...utils.affine import (
    poly_scale,
    poly_translate,
)
from ...utils.poly import (
    add_sfield_to_poly,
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

#: The ``PMER_SIDE`` values, the membrane side the template's ``+z`` (its
#: registered transmembrane axis) points to.
PMER_SIDES = ("outer", "inner")


def _resolve_side(params: dict) -> str:
    """``PMER_SIDE`` of a ``.pms``, defaulting to its ``PMER_REVERSE_NORMALS``.

    ``outer`` is equivalent to ``PMER_REVERSE_NORMALS = True`` (the
    default): the template's ``+z`` toward the membrane's outside. Topology
    belongs to each protein, so the ``.pms`` author sets it; both keys may
    be given only when they agree.

    Raises:
        ValueError: If ``PMER_SIDE`` is not ``outer`` / ``inner``, or
            contradicts an explicit ``PMER_REVERSE_NORMALS``.
    """
    reverse = params.get("PMER_REVERSE_NORMALS")
    side = params.get("PMER_SIDE")
    if side is None:
        return "outer" if (reverse is None or reverse) else "inner"
    side = str(side).strip().lower()
    if side not in PMER_SIDES:
        raise ValueError(
            f"PMER_SIDE must be one of {PMER_SIDES}, got "
            f"{params['PMER_SIDE']!r}."
        )
    if reverse is not None and bool(reverse) != (side == "outer"):
        raise ValueError(
            f"PMER_SIDE = {side} contradicts PMER_REVERSE_NORMALS = "
            f"{reverse} (outer is PMER_REVERSE_NORMALS = True); keep one "
            "of the two keys."
        )
    return side


class PmGen:
    """Monomer model and placement parameters of one ``.pms``.

    Pre-processes the template's collision footprint (min-max normalised to
    ``[0, 1]``, embedded in a cube, zeroed below ``mmer_iso``) and builds
    its decimated isosurface, in voxels about ``mmer_center`` until
    :meth:`set_scale` rescales it. The surface's ``mb_domain`` point array
    marks the membrane domain: 1 where the nearest voxel is at most at the
    z index ``mb_z_height``, 0 above. The other arguments are held for the
    membrane protein network, which places the monomers.

    Args:
        v_size (float): Voxel size of ``model`` in A; read only for the
            default of ``mb_z_height``.
        surf_dec (float): Target reduction of the isosurface's decimation
            (``poly_decimate``), a fraction in ``[0, 1)``.
        mmer_id (str): Registry code of the template; held, not read.
        model (np.ndarray): ``(X, Y, Z)`` collision footprint of the
            template; not modified.
        mmer_iso (float): Isosurface level on the normalised footprint;
            the voxels below it are zeroed and make :attr:`mask`.
        pmer_l (float): Link length in monomer diameters.
        pmer_l_max (float): Maximum polymer length in A.
        pmer_occ_rg (tuple[float, float]): Occupancy range ``(min, max)``,
            in percent.
        pmer_over_tol (float): Overlap tolerance, a fraction of a monomer's
            surface vertices.
        pmer_reverse_normals (bool): Read only when ``pmer_side`` is
            ``None``: ``True`` is ``"outer"`` and ``False`` is ``"inner"``.
        mmer_center (tuple[float, float, float] | np.ndarray | None):
            ``(3,)`` point of the cubed model, in voxels, that becomes the
            surface's origin: a tuple, a list or an array, held as a
            float array. ``None`` takes the cube's centre,
            ``0.5 * (side - 1)``.
        mb_z_height (int | None): Highest z index of the cubed model inside
            the membrane domain; ``None`` takes
            ``int(round(mmer_center[2] + 2.5 / v_size))``.
        pmer_side (str | None): ``"outer"`` or ``"inner"``, in upper or
            lower case; ``None`` follows ``pmer_reverse_normals``.
        pmer_depth_a (float): Anchor height along the template's ``+z``
            above the mid-surface, in A; held as a float.

    Raises:
        ValueError: If ``pmer_side`` is neither ``"outer"`` nor ``"inner"``.
        TypeError: If ``model`` is not a 3-D ``np.ndarray``.
    """

    def __init__(
        self,
        v_size: float,
        surf_dec: float,
        mmer_id: str,
        model: np.ndarray,
        mmer_iso: float,
        pmer_l: float,
        pmer_l_max: float,
        pmer_occ_rg: tuple[float, float],
        pmer_over_tol: float = 0.0,
        pmer_reverse_normals: bool = True,
        mmer_center: tuple[float, float, float] | np.ndarray | None = None,
        mb_z_height: int | None = None,
        pmer_side: str | None = None,
        pmer_depth_a: float = 0.0,
    ) -> None:
        if pmer_side is None:
            pmer_side = "outer" if pmer_reverse_normals else "inner"
        pmer_side = str(pmer_side).strip().lower()
        if pmer_side not in PMER_SIDES:
            raise ValueError(
                f"PMER_SIDE must be one of {PMER_SIDES}, got {pmer_side!r}."
            )
        self.__mmer_id = mmer_id
        self.__model = model
        self.__mmer_iso = mmer_iso
        self.__pmer_l = pmer_l
        self.__pmer_l_max = pmer_l_max
        self.__pmer_occ_rg = pmer_occ_rg
        self.__pmer_over_tol = pmer_over_tol
        # outer == PMER_REVERSE_NORMALS = True: the template's +z toward
        # the membrane's outside
        self.__pmer_side = pmer_side
        self.__pmer_reverse_normals = pmer_side == "outer"
        self.__pmer_depth_a = float(pmer_depth_a)
        self.__mmer_center = (
            None if mmer_center is None else np.asarray(mmer_center, float)
        )
        self.__mb_z_height = mb_z_height
        self.__surf_dec = surf_dec
        self.__v_size = v_size
        self.__scale = 1.0
        self.__gen_model()

    @property
    def pmer_l(self) -> float:
        """Link length in monomer diameters (``PMER_L``), as given."""
        return self.__pmer_l

    @property
    def pmer_l_max(self) -> float:
        """Maximum polymer length in A (``PMER_L_MAX``), as given."""
        return self.__pmer_l_max

    @property
    def reverse_normals(self) -> bool:
        """Whether :attr:`side` is ``"outer"``."""
        return self.__pmer_reverse_normals

    @property
    def side(self) -> str:
        """Side the template's ``+z`` points to, ``"outer"`` or ``"inner"``."""
        return self.__pmer_side

    @property
    def depth_a(self) -> float:
        """Anchor height along the template's ``+z``, in A."""
        return self.__pmer_depth_a

    def __gen_model(self) -> None:
        """Build the processed footprint, its mask and the marked surface."""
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

        center = self.__mmer_center
        if center is None:
            center = 0.5 * (np.asarray(self.__model.shape, dtype=float) - 1)

        mb_z_height = self.__mb_z_height
        if mb_z_height is None:
            mb_z_height = int(round(center[2] + 2.5 / self.__v_size))

        mb_domain_mask = np.ones(shape=self.__model.shape, dtype=bool)
        mb_domain_mask[:, :, mb_z_height + 1 :] = 0

        add_sfield_to_poly(
            self.__model_surf,
            mb_domain_mask,
            MB_DOMAIN_FIELD_STR,
            dtype="float",
            interp="NN",
            mode="points",
        )
        self.__model_surf = poly_translate(self.__model_surf, -center)

    def set_scale(self, scale: float) -> None:
        """Rescale the monomer surface to a new scale.

        Only the surface changes (and the enclosed volume recorded on it):
        its coordinates become voxel units times ``scale``, whatever scale
        was set before. The model and the mask stay in voxels.

        Args:
            scale (float): The new scale, the voxel size in A for a surface
                in A.
        """
        self.__model_surf = poly_scale(self.__model_surf, scale / self.__scale)
        self.__scale = scale

    @property
    def surf_diam(self) -> float:
        """Diameter of the monomer surface at its current scale."""
        return poly_diam(self.__model_surf)

    def rnd_occ(self) -> float:
        """Return a target occupancy drawn from the configured range.

        Returns:
            float: One ``random.uniform`` draw in ``pmer_occ_rg``.
        """
        return random.uniform(self.__pmer_occ_rg[0], self.__pmer_occ_rg[1])

    @property
    def over_tolerance(self) -> float:
        """The overlap tolerance (``PMER_OVER_TOL``), as given."""
        return self.__pmer_over_tol

    @property
    def surf(self) -> "vtk.vtkPolyData":
        """The monomer surface at its current scale, not a copy."""
        return self.__model_surf

    @property
    def model(self) -> np.ndarray:
        """The processed footprint, a cube with zeros below the threshold."""
        return self.__model

    @property
    def mask(self) -> np.ndarray:
        """Bool volume, ``True`` where the footprint is below the threshold."""
        return self.__model_mask

    @property
    def svol(self) -> np.ndarray:
        """The same array as :attr:`mask`, which the network carves with."""
        return self.__model_mask

    @classmethod
    def from_params(
        cls,
        params: dict,
        registry: "Registry",
        surf_dec: float,
        v_size: float,
        *,
        field_path: bool = False,
    ) -> "Self":
        """Build a generator from the keys of a ``.pms`` file.

        The model is the registry's collision footprint of ``MMER_ID`` at
        ``v_size`` (:func:`polnet.templates.cache.footprint`).

        Args:
            params (dict): Parsed ``.pms`` dict. Read: ``MMER_ID``,
                ``MMER_ISO``, ``PMER_L``, ``PMER_L_MAX``, ``PMER_OCC`` and,
                optionally, ``PMER_OVER_TOL`` (``0.0``), ``PMER_SIDE``,
                ``PMER_REVERSE_NORMALS``, ``PMER_DEPTH_A`` (``0.0``),
                ``MMER_CENTER`` and ``MB_Z_HEIGHT`` (the template's
                ``half_thickness_A`` above the footprint's centre, rounded
                to a voxel). A scalar ``PMER_OCC`` is replaced in ``params``
                by the pair ``(PMER_OCC, PMER_OCC)``.
            registry (polnet.templates.Registry): Loaded template registry;
                the entry of ``MMER_ID`` must carry a ``membrane`` block.
            surf_dec (float): Target reduction of the surface decimation.
            v_size (float): Voxel size in A.
            field_path (bool): Whether the proteins go on an atomistic
                lipid membrane, framed by its distance field
                (``sample/pms/pm_field.py``), rather than on the vertices of
                a mesh (:class:`NetSAWLCPoly`). With it ``MMER_CENTER`` is
                refused and ``MB_Z_HEIGHT`` is logged as ignored: it still
                marks :attr:`surf`, but the field network rewrites the
                membrane domain of every monomer. Without it
                ``PMER_DEPTH_A`` must be zero.

        Returns:
            PmGen: The generator, its surface still in voxels.

        Raises:
            ValueError: If ``params`` holds ``MMER_SVOL``, if ``PMER_SIDE``
                is not valid or contradicts ``PMER_REVERSE_NORMALS``, if
                ``MMER_CENTER`` is given with ``field_path`` or a non-zero
                ``PMER_DEPTH_A`` without it, or if the registry entry of
                ``MMER_ID`` has no ``membrane`` block.
            KeyError: If ``params`` lacks one of the five required keys, or
                if ``MMER_ID`` is not a registered code.
        """
        if "MMER_SVOL" in params:
            raise ValueError(
                "MMER_SVOL is not a .pms key: the monomer density "
                "comes from the template registry "
                "(data/templates/registry.yaml) and MMER_ID is the "
                "registry code. Remove MMER_SVOL."
            )
        side = _resolve_side(params)
        depth_a = float(params.get("PMER_DEPTH_A", 0.0))
        if field_path:
            if "MMER_CENTER" in params:
                raise ValueError(
                    "MMER_CENTER is not allowed for "
                    f"{params.get('MMER_ID')!r} on an atomistic lipid "
                    "membrane: it moves the collision surface but not the "
                    "motif row, which the render poses at the template's "
                    "local origin (the registry puts the bilayer centre "
                    "there). Drop it; PMER_DEPTH_A raises the protein along "
                    "its +z axis."
                )
            if "MB_Z_HEIGHT" in params:
                logger.warning(
                    "MB_Z_HEIGHT is ignored for %s on an atomistic lipid "
                    "membrane: the membrane domain is the band |d| <= "
                    "d_max of the membrane's distance field.",
                    params.get("MMER_ID"),
                )
        elif depth_a != 0.0:
            raise ValueError(
                f"PMER_DEPTH_A = {depth_a} for {params.get('MMER_ID')!r} "
                "needs an atomistic lipid membrane (the mesh path, "
                "field_path=False, anchors every protein on a mesh "
                "vertex)."
            )

        # Check if PMER_OCC is a float or a tuple
        if isinstance(params["PMER_OCC"], (int, float)):
            params["PMER_OCC"] = (params["PMER_OCC"], params["PMER_OCC"])

        code = params["MMER_ID"]
        entry = registry[code]
        if entry.membrane is None:
            raise ValueError(
                f"Registry entry {code!r} has no 'membrane' block; a "
                ".pms code needs one to define the membrane domain."
            )
        mmer_svol = template_cache.footprint(registry, code, v_size)

        # Membrane-domain height: OPM/local_fit entries have the
        # bilayer centre at the local origin, so the top is
        # +half_thickness_A.
        mb_z_height = params.get("MB_Z_HEIGHT", None)
        if mb_z_height is None:
            center_z = 0.5 * (mmer_svol.shape[2] - 1)
            mb_z_height = int(
                round(center_z + entry.membrane.half_thickness_A / v_size)
            )

        return cls(
            v_size=v_size,
            surf_dec=surf_dec,
            mmer_id=code,
            model=mmer_svol,
            mmer_iso=params["MMER_ISO"],
            pmer_l=params["PMER_L"],
            pmer_l_max=params["PMER_L_MAX"],
            pmer_occ_rg=params["PMER_OCC"],
            pmer_over_tol=params.get("PMER_OVER_TOL", 0.0),
            mmer_center=params.get("MMER_CENTER", None),
            mb_z_height=mb_z_height,
            pmer_side=side,
            pmer_depth_a=depth_a,
        )
