"""Adapter between the lipid placement engine and the sample stage.

Turns a membrane generator's shape field ``Mb.shape`` into the quantised
signed distance field of the mid-surface, places one phospholipid per
insertion point on both leaflets (globally, or by blocks through
:mod:`~polnet.sample.membranes.tiled`) and converts the resulting
:class:`~polnet.sample.membranes.placement.BilayerPlacement` into
``kind = "lipid"`` motif-table rows and their ``label_registry`` entry.

* Routing: :func:`is_lipid_membrane`, :func:`generator_type`.
* Distance field: :func:`shape_field`, :func:`build_distance_field`,
  :func:`quantise_field`, :func:`field_values_at`, :func:`field_geometry`,
  :func:`field_from_xyz`.
* Band and mid-surface: :func:`band_mask`, :func:`label_box_a`,
  :func:`midsurface_poly`, :func:`d_max_from_ensemble`, :func:`max_abs_d`.
* Placement: :func:`packing_params`,
  :func:`tiling_params`, :func:`place_lipids`.
* Rows and bookkeeping: :func:`to_motifs`,
  :func:`template_codes`, :func:`lipid_registry_entry`.
* Test oracles, not called by the pipeline:
  :func:`sphere_distance_field`, :func:`analytic_signed_distance`.

Lengths are in A. A field's ``values`` are ``(nz, ny, nx)``,
negative inside, with node ``(i, j, k)`` at ``(i, j, k) * v_size``.
"""

from __future__ import annotations

import hashlib
import logging
from pathlib import Path
from typing import TYPE_CHECKING

import numpy as np
import vtk
from scipy.spatial.transform import Rotation
from vtk.util import numpy_support

from .field import (
    DEFAULT_MESH_BOUND_A,
    DEFAULT_MESH_EDGE_A,
    analytic_signed_distance as _engine_analytic_distance,
    mesh_signed_distance_field,
    marching_cubes,
    gradient_normals_local,
    ScalarField,
)
from .surfaces import Ellipsoid
from .lipid import (
    DEFAULT_OFFSET_A,
    PIVOTAL_DEPTH_A,
    anchor,
    head_tail_axis,
    heavy_mask,
    read_pdb_ensemble,
)
from .sampling import DEFAULT_AREA_PER_LIPID_A2
from .placement import BilayerPlacement, place_bilayer_on_field, posed_atoms
from .packing import (
    DEFAULT_MBS_BACKEND,
    LEAFLET_INNER,
    LEAFLET_OUTER,
    MBS_BACKENDS,
    FieldGeometry,
    PackingParams,
    pack_leaflets,
    packing_requested,
    resolve_backend,
)
from .tiled import TilingParams, estimate_lipid_count, place_lipids_by_blocks

from ...motifs.table import MOTIF_DTYPE
from ...utils.affine import poly_scale, quat_to_mat, rot_to_quat
from ...utils.poly import poly_mask

if TYPE_CHECKING:  # annotations only
    import os
    from collections.abc import Sequence

    import numpy.typing as npt

    from ...templates.registry import Registry
    from .lipid import Lipid

logger = logging.getLogger("polnet")

#: ``label_registry`` kind of an atomistic lipid membrane.
LIPID_KIND = "lipid"

#: ``MB_TYPE`` alias of the ``sphere`` generator (:func:`generator_type`).
LIPID_SPHERE_TYPE = "lipid_sphere"

#: The ``.mbs`` key that routes a membrane through this adapter.
LIPID_ENSEMBLE_KEY = "MB_LIPID_ENSEMBLE"

#: Geometry type of a lipid band in the sidecar ``geometry`` block.
FIELD_GEOMETRY_TYPE = "field"

#: Distance-field construction recorded in the registry entry.
MESH_DISTANCE_CONSTRUCTION = "mesh_distance"

#: Lipids posed per chunk by :func:`max_abs_d`, about 16 MB per chunk
#: (x 52 heavy atoms x 3 float64).
_ENVELOPE_CHUNK = 12_000


# ---------------------------------------------------------------- routing
def is_lipid_membrane(params: dict) -> bool:
    """Whether a parsed ``.mbs`` dict is an atomistic lipid membrane.

    Args:
        params (dict): The keys and values of an ``.mbs`` file.

    Returns:
        bool: ``True`` with an ``MB_LIPID_ENSEMBLE`` key, whatever the
        generator type, or with ``MB_TYPE = lipid_sphere``.
    """
    return (
        LIPID_ENSEMBLE_KEY in params
        or params.get("MB_TYPE") == LIPID_SPHERE_TYPE
    )


def generator_type(params: dict) -> str:
    """Return the ``MbFactory`` type behind a lipid ``.mbs``.

    Args:
        params (dict): The keys and values of an ``.mbs`` file.

    Returns:
        str: ``MB_TYPE``, with the alias ``lipid_sphere`` read as ``sphere``.

    Raises:
        KeyError: If ``params`` has no ``MB_TYPE``.
    """
    mb_type = params.get("MB_TYPE")
    if mb_type is None:
        raise KeyError("params must include 'MB_TYPE'")
    return "sphere" if mb_type == LIPID_SPHERE_TYPE else str(mb_type)


# --------------------------------------------------- shape -> distance
def shape_field(shape_xyz: np.ndarray, v_size: float) -> ScalarField:
    """Wrap a generator's ``Mb.shape`` as an engine ``ScalarField``.

    Args:
        shape_xyz (np.ndarray): ``(nx, ny, nz)`` shape field on the VOI grid
            (PolNet order), negative inside.
        v_size (float): Voxel size in A.

    Returns:
        ScalarField: ``values`` are ``(nz, ny, nx)`` (a transposed view, no
        copy), ``origin = (0, 0, 0)`` and ``spacing = v_size``: node
        ``(i, j, k)`` is voxel centre ``(i, j, k) * v_size``.

    Raises:
        ValueError: If ``shape_xyz`` is not 3-D.
    """
    values = np.asarray(shape_xyz)
    if values.ndim != 3:
        raise ValueError(f"shape field must be 3-D, got {values.shape}")
    return ScalarField(
        values=values.transpose(2, 1, 0),
        origin=np.zeros(3, dtype=np.float64),
        spacing=float(v_size),
    )


def quantise_field(field: ScalarField) -> ScalarField:
    """Round the values of the field through float32, held in float64.

    The tomogram step writes the band ``.mrc`` in float32; going through it
    here makes that file reproduce the placement field exactly, for every
    generator, so a verification (or a later render) recomputes the very
    same placement from the file alone.

    Args:
        field (ScalarField): The distance field.

    Returns:
        ScalarField: A new field on the same grid, its ``origin`` a copy.
    """
    values = np.asarray(field.values, dtype=np.float32).astype(np.float64)
    return ScalarField(
        values=values,
        origin=np.asarray(field.origin, dtype=np.float64).copy(),
        spacing=float(field.spacing),
    )


#: The ``.mbs`` key that picks the backend of the distance field
#: (``auto`` | ``cpu`` | ``gpu``); absent, the field follows the packing's.
FIELD_BACKEND_KEY = "MB_LIPID_FIELD_BACKEND"


def field_backend(params: dict) -> str:
    """Return the backend of the distance field an ``.mbs`` asks for.

    ``MB_LIPID_FIELD_BACKEND`` when present, else
    ``MB_LIPID_PACKING_BACKEND`` (so a membrane packed on the GPU builds its
    field there too), else the packing's default (``auto``) for a packed
    membrane and ``cpu`` for one in the comparison mode
    (``MB_LIPID_PACKING = off``, whose output is the plain placement's byte
    for byte, sidecar included). ``auto`` is resolved by
    :func:`~polnet.sample.membranes.packing.resolve_backend`: the GPU when
    it answers the probe.

    Args:
        params (dict): The keys and values of an ``.mbs`` file.

    Returns:
        str: ``"cpu"`` or ``"gpu"``.

    Raises:
        ValueError: If the value is not one of
            :data:`~polnet.sample.membranes.packing.MBS_BACKENDS` (in any
            case; the message names the key the value was written
            under), or if ``MB_LIPID_FIELD_BACKEND`` is absent (or ``None``)
            and ``MB_LIPID_PACKING`` is a string that means neither on nor
            off, whether or not ``MB_LIPID_PACKING_BACKEND`` is present: the
            packing flag is read before that key is looked up. With
            ``MB_LIPID_FIELD_BACKEND`` present the flag is not read.
    """
    value = params.get(FIELD_BACKEND_KEY)
    if value is None:
        value = params.get(
            "MB_LIPID_PACKING_BACKEND",
            DEFAULT_MBS_BACKEND if packing_requested(params) else "cpu",
        )
        if (
            "MB_LIPID_PACKING_BACKEND" in params
            and str(value).strip().lower() not in MBS_BACKENDS
        ):
            # the value the file wrote is under this key: the error
            # names it, not the key the file left out
            raise ValueError(
                f"MB_LIPID_PACKING_BACKEND must be one of {MBS_BACKENDS}, "
                f"got {value!r}"
            )
    return resolve_backend(
        value, key=FIELD_BACKEND_KEY, what="Lipid distance field"
    )


def build_distance_field(
    shape_xyz: np.ndarray,
    v_size: float,
    *,
    edge_a: float = DEFAULT_MESH_EDGE_A,
    bound_a: float = DEFAULT_MESH_BOUND_A,
    backend: str = "cpu",
) -> tuple[ScalarField, str]:
    """Return the production distance field, and the backend that computed it.

    The mesh distance of :func:`shape_field`
    (:func:`~polnet.sample.membranes.field.mesh_signed_distance_field`),
    then :func:`quantise_field`: same grid as the VOI, negative inside.
    ``backend = "gpu"`` runs
    :func:`~polnet.sample.membranes.field_gpu.mesh_signed_distance_field_gpu`,
    the same field bit for bit; when the GPU backend is unavailable, or
    should the device fail mid-way, the CPU route runs with a warning, never
    aborting. ``"cpu"`` never imports the GPU module.

    Args:
        shape_xyz (np.ndarray): ``(nx, ny, nz)`` shape field (``Mb.shape``).
        v_size (float): Voxel size in A.
        edge_a (float): Sub-triangle edge of the mesh, in A (engine default
            2 A).
        bound_a (float): Saturation distance, in A (engine default 60 A).
        backend (str): ``"cpu"`` or ``"gpu"``, which give the same field.
            Not validated: any value other than ``"gpu"``, ``"auto"`` and
            ``"GPU"`` among them, runs the CPU route.

    Returns:
        tuple[ScalarField, str]: ``(field, backend_used)``, ``backend_used``
        being ``"gpu"`` or ``"cpu"``.

    Raises:
        ValueError: If ``shape_xyz`` is not 3-D, if ``edge_a`` or ``bound_a``
            is not strictly positive, or if the shape has no zero level set
            on its grid.
    """
    field = shape_field(shape_xyz, v_size)
    if backend == "gpu":
        from . import field_gpu  # lazy: the CPU path never imports it

        reason = field_gpu.unavailable_reason()
        if reason is None:
            try:
                distance = field_gpu.mesh_signed_distance_field_gpu(
                    field, edge_a=edge_a, bound_a=bound_a
                )
                return quantise_field(distance), "gpu"
            except ValueError:
                raise  # the CPU route would refuse the same input
            # pylint: disable-next=broad-exception-caught
            except Exception as exc:  # noqa: BLE001
                logger.warning(
                    "Lipid distance field: the GPU backend failed (%s: %s); "
                    "using the CPU.",
                    type(exc).__name__,
                    exc,
                )
        else:
            logger.warning(
                "Lipid distance field: GPU backend unavailable (%s); "
                "using the CPU.",
                reason,
            )
    distance = mesh_signed_distance_field(
        field, edge_a=edge_a, bound_a=bound_a
    )
    return quantise_field(distance), "cpu"


def field_from_xyz(values_xyz: np.ndarray, v_size: float) -> ScalarField:
    """Return a distance field read back from its ``(nx, ny, nz)`` array.

    Args:
        values_xyz (np.ndarray): ``(nx, ny, nz)`` distances in A, as the
            band ``.mrc`` holds them.
        v_size (float): Voxel size in A.

    Returns:
        ScalarField: ``values`` are a contiguous float64 ``(nz, ny, nx)``
        array, ``origin = (0, 0, 0)`` and ``spacing = v_size``.
    """
    return ScalarField(
        values=np.ascontiguousarray(
            np.asarray(values_xyz).transpose(2, 1, 0), dtype=np.float64
        ),
        origin=np.zeros(3, dtype=np.float64),
        spacing=float(v_size),
    )


def field_values_at(field: ScalarField, points: npt.ArrayLike) -> np.ndarray:
    """Trilinear interpolation of ``field`` at arbitrary points.

    The same interpolant the render's ``band_distance`` applies to the band
    ``.mrc`` (geometry ``type = "field"``): corner indices are clamped to
    the grid, so a point outside the box reads the nearest face.

    .. note:: Keep in sync with ``polnet.render.density._interpolate_field``
       (its torch twin): the envelope ``d_max`` is measured with this
       function and the band is cut with the other, so both must agree
       to float32 rounding. ``tests/unit/test_field_interpolants.py``
       pins them together; it is deliberate that they are not unified.

    Args:
        field (ScalarField): The distance field, ``values`` in
            ``(nz, ny, nx)`` order.
        points (npt.ArrayLike): ``(P, 3)`` points in A, VOI frame.

    Returns:
        np.ndarray: ``(P,)`` float64 values.
    """
    grid = np.asarray(field.values)
    n_z, n_y, n_x = grid.shape
    pts = np.asarray(points, dtype=np.float64).reshape(-1, 3)
    frac = (pts - np.asarray(field.origin, dtype=np.float64)) / float(
        field.spacing
    )

    def corners(
        f: np.ndarray, n: int
    ) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Return the clamped lower and upper node indices and the weight."""
        base = np.floor(f)
        lo = np.clip(base.astype(np.int64), 0, n - 1)
        hi = np.clip(base.astype(np.int64) + 1, 0, n - 1)
        w = np.clip(f - base, 0.0, 1.0)
        return lo, hi, w

    def values(k: np.ndarray, j: np.ndarray, i: np.ndarray) -> np.ndarray:
        """Return the grid values at the nodes ``(k, j, i)``, as float64."""
        # the corners are gathered first and cast to float64 afterwards, so
        # a float32 field (the band array the sample keeps as a view for
        # the membrane proteins, ``sample.py``) is never copied whole; the
        # values are the same as casting first
        return grid[k, j, i].astype(np.float64, copy=False)

    i0, i1, wx = corners(frac[:, 0], n_x)
    j0, j1, wy = corners(frac[:, 1], n_y)
    k0, k1, wz = corners(frac[:, 2], n_z)
    c000 = values(k0, j0, i0)
    c100 = values(k0, j0, i1)
    c010 = values(k0, j1, i0)
    c110 = values(k0, j1, i1)
    c001 = values(k1, j0, i0)
    c101 = values(k1, j0, i1)
    c011 = values(k1, j1, i0)
    c111 = values(k1, j1, i1)
    c00 = c000 * (1.0 - wx) + c100 * wx
    c10 = c010 * (1.0 - wx) + c110 * wx
    c01 = c001 * (1.0 - wx) + c101 * wx
    c11 = c011 * (1.0 - wx) + c111 * wx
    c0 = c00 * (1.0 - wy) + c10 * wy
    c1 = c01 * (1.0 - wy) + c11 * wy
    return c0 * (1.0 - wz) + c1 * wz


def field_geometry(
    v_size: float,
    shape_vox: Sequence[int],
    generator_geometry: dict | None,
    *,
    edge_a: float = DEFAULT_MESH_EDGE_A,
    bound_a: float = DEFAULT_MESH_BOUND_A,
    backend: str | None = None,
) -> dict:
    """Return the sidecar ``geometry`` block of a mesh-distance band.

    Args:
        v_size (float): Voxel size in A.
        shape_vox (Sequence[int]): ``(nx, ny, nz)`` of the VOI in voxels.
        generator_geometry (dict | None): The generator's own provenance
            (``Mb.geometry``), recorded under ``shape``; the analytic test
            oracles read it.
        edge_a (float): Sub-triangle edge of the mesh distance, in A.
        bound_a (float): Saturation distance, in A.
        backend (str | None): The backend that built the field
            (:func:`build_distance_field`), recorded under ``construction``;
            ``None`` leaves the block without a ``backend`` key.

    Returns:
        dict: The block: ``type = "field"``, ``field``, ``spacing_A``,
        ``origin_A``, ``shape_vox``, ``construction`` and ``shape``.
        ``field`` (the ``.mrc`` filename) is ``None`` here; the tomogram
        step fills it in when it writes the file.
    """
    construction = {
        "method": MESH_DISTANCE_CONSTRUCTION,
        "edge_A": float(edge_a),
        "bound_A": float(bound_a),
        "sign": "negative_inside",
        "dtype": "float32",
    }
    if backend is not None:
        construction["backend"] = str(backend)
    return {
        "type": FIELD_GEOMETRY_TYPE,
        "field": None,
        "spacing_A": float(v_size),
        "origin_A": [0.0, 0.0, 0.0],
        "shape_vox": [int(n) for n in shape_vox],
        "construction": construction,
        "shape": (
            None if generator_geometry is None else dict(generator_geometry)
        ),
    }


# ----------------------------------------------------- test oracles only
def sphere_distance_field(
    center_a: npt.ArrayLike,
    radius_a: float,
    shape_xyz: Sequence[int],
    v_size: float,
) -> ScalarField:
    """Closed-form signed distance to a sphere, on the VOI grid.

    **Test oracle only**: the sample stage builds its field with
    :func:`build_distance_field` for every shape.

    Args:
        center_a (npt.ArrayLike): ``(3,)`` centre in A, VOI frame.
        radius_a (float): Mid-surface radius in A.
        shape_xyz (Sequence[int]): ``(nx, ny, nz)`` of the VOI in voxels.
        v_size (float): Voxel size in A.

    Returns:
        ScalarField: ``values`` are ``(nz, ny, nx)`` (the engine's axis
        order), with ``origin = (0, 0, 0)`` and ``spacing = v_size``, so node
        ``(i, j, k)`` is voxel centre ``(i, j, k) * v_size``.
    """
    center = np.asarray(center_a, dtype=np.float64).reshape(3)
    nx, ny, nz = (int(n) for n in shape_xyz)
    x = v_size * np.arange(nx, dtype=np.float64)
    y = v_size * np.arange(ny, dtype=np.float64)
    z = v_size * np.arange(nz, dtype=np.float64)
    zz, yy, xx = np.meshgrid(z, y, x, indexing="ij")
    d = np.sqrt(
        (xx - center[0]) ** 2 + (yy - center[1]) ** 2 + (zz - center[2]) ** 2
    ) - float(radius_a)
    return ScalarField(
        values=d, origin=np.zeros(3, dtype=np.float64), spacing=float(v_size)
    )


def analytic_signed_distance(
    geometry: dict, points: npt.ArrayLike
) -> np.ndarray:
    """Closed-form or exact signed distance for a generator's ``Mb.geometry``.

    **Test oracle only**: sphere and toroid in closed form, ellipsoid by the
    engine's exact root solve, each in the generator's own frame. The
    ellipsoid and the toroid are rotated by ``rot_q_wxyz`` about
    ``rotation_center_A`` (``tomo_rotate`` rotates the whole volume about
    its centre), and the toroid's mid-surface is level 1 of the voxel-unit
    implicit, i.e. the tube radius ``midsurface_minor_radius_A``, not the
    nominal one.

    Args:
        geometry (dict): ``Mb.geometry`` of a sphere, ellipsoid or toroid.
        points (npt.ArrayLike): ``(P, 3)`` points in A, VOI frame.

    Returns:
        np.ndarray: ``(P,)`` signed distances in A, negative inside.

    Raises:
        NotImplementedError: For a generator without a closed
            form (curvatubes).
    """
    pts = np.asarray(points, dtype=np.float64).reshape(-1, 3)
    kind = geometry.get("type")
    center = np.asarray(geometry["center_A"], dtype=np.float64)
    if kind == "sphere":
        return np.linalg.norm(pts - center, axis=1) - float(
            geometry["radius_A"]
        )
    if kind in ("ellipsoid", "toroid"):
        rot_c = np.asarray(geometry["rotation_center_A"], dtype=np.float64)
        rot = quat_to_mat(np.asarray(geometry["rot_q_wxyz"], dtype=np.float64))
        # tomo_rotate maps output node p to input R^T (p - c) + c
        local = (pts - rot_c) @ rot + rot_c
        if kind == "ellipsoid":
            surface = Ellipsoid(
                center=center, semi_axes=np.asarray(geometry["semi_axes_A"])
            )
            return _engine_analytic_distance(surface, local)
        rho = np.sqrt(
            (local[:, 0] - center[0]) ** 2 + (local[:, 1] - center[1]) ** 2
        )
        tube = np.sqrt(
            (float(geometry["major_radius_A"]) - rho) ** 2
            + (local[:, 2] - center[2]) ** 2
        )
        return tube - float(geometry["midsurface_minor_radius_A"])
    raise NotImplementedError(f"no analytic distance for geometry {kind!r}")


def label_box_a(
    shape_vox: npt.ArrayLike, offset_vox: npt.ArrayLike, v_size: float
) -> list[list[float]]:
    """Return the placement domain ``bg_voi`` as a box in A.

    ``bg_voi`` is the VOI minus the ``voi_offset`` border: voxel ``i``
    (centre at ``i * v_size``) belongs to it when
    ``offset <= i < shape - offset``, so a voxel centre ``c`` of any grid is
    inside the box when ``lo <= c < hi`` (half-open). This is the sidecar's
    ``label_box_A`` (band entry), which the render uses to clip the
    membrane label and the solvent override to the domain where lipids
    were actually placed.

    Args:
        shape_vox (npt.ArrayLike): ``(3,)`` shape of the VOI in voxels.
        offset_vox (npt.ArrayLike): ``(3,)`` ``voi_offset`` border in voxels.
        v_size (float): Voxel size in A.

    Returns:
        list[list[float]]: ``[[lo], [hi]]``, two lists of three floats in A,
        with
        ``lo = offset * v_size`` and ``hi = (shape - offset) * v_size``.
    """
    shape = np.asarray(shape_vox, dtype=np.float64).reshape(3)
    offset = np.asarray(offset_vox, dtype=np.float64).reshape(3)
    lo = offset * float(v_size)
    hi = (shape - offset) * float(v_size)
    return [[float(v) for v in lo], [float(v) for v in hi]]


def band_mask(field: ScalarField, d_max_a: float) -> np.ndarray:
    """Return the band ``|d| <= d_max`` as a boolean mask.

    Args:
        field (ScalarField): The distance field.
        d_max_a (float): Half width of the band, in A.

    Returns:
        np.ndarray: ``(nx, ny, nz)`` bool array (PolNet order).
    """
    return (np.abs(field.values) <= float(d_max_a)).transpose(2, 1, 0)


def band_components(band: np.ndarray) -> int:
    """Return the number of 26-connected components of a band mask.

    Informative, not a constraint: one membrane is one entity whatever the
    count. A periodic curvatubes texture is one surface that the
    non-periodic VOI box cuts into several pieces, and every piece keeps the
    entity's label.

    Args:
        band (np.ndarray): The band mask, 3-D, read as bool.

    Returns:
        int: The number of components.
    """
    from scipy.ndimage import label as nd_label

    return int(
        nd_label(
            np.asarray(band, dtype=bool),
            structure=np.ones((3, 3, 3), dtype=bool),
        )[1]
    )


def midsurface_poly(
    field: ScalarField, bg_voi: np.ndarray | None = None
) -> vtk.vtkPolyData:
    """Marching-cubes mesh of ``d = 0`` as a vtkPolyData in A.

    The mesh carries **point normals** ``-grad d`` (unit, from the field's
    own gradient), i.e. pointing *inward*: that is the convention of the
    parametric generators' surfaces, whose ``vtkMarchingCubes`` normals are
    minus the gradient of a negative-inside implicit. No production consumer
    reads them (the membrane proteins are framed by the field and read no
    mesh normal, ``sample/pms/pm_field.py``, and the written
    ``tomo_NNN_mbs.vtp`` is read back by nothing).

    Args:
        field (ScalarField): The distance field.
        bg_voi (np.ndarray | None): ``(nx, ny, nz)`` bool placement domain.
            When given, the mesh is clipped to it exactly as the parametric
            generators clip theirs (``mb.py``: ``poly_mask`` in voxel units,
            then scaled back to A).

    Returns:
        vtk.vtkPolyData: The triangle mesh, its points in A. A mesh without
        points (no zero level set on the grid) carries no normals.

    Raises:
        ValueError: If the mesh is not empty and the grid has fewer than 3
            nodes along an axis.
        TypeError: If ``bg_voi`` is given, the mesh is not empty and
            ``bg_voi`` is not boolean.
    """
    points, triangles = marching_cubes(field, 0.0)
    poly = vtk.vtkPolyData()
    vtk_points = vtk.vtkPoints()
    vtk_points.SetData(
        numpy_support.numpy_to_vtk(
            np.ascontiguousarray(points, dtype=np.float64), deep=True
        )
    )
    poly.SetPoints(vtk_points)
    if len(points) > 0:
        # evaluated locally: bit-identical to the normals of the full-volume
        # gradient, without building it
        normals = -gradient_normals_local(field, points)
        vtk_normals = numpy_support.numpy_to_vtk(
            np.ascontiguousarray(normals, dtype=np.float32), deep=True
        )
        vtk_normals.SetName("Normals")
        poly.GetPointData().SetNormals(vtk_normals)
    cells = vtk.vtkCellArray()
    n_tris = int(len(triangles))
    offsets = np.arange(0, 3 * (n_tris + 1), 3, dtype=np.int64)
    connectivity = np.ascontiguousarray(triangles, dtype=np.int64).ravel()
    cells.SetData(
        numpy_support.numpy_to_vtkIdTypeArray(offsets, deep=True),
        numpy_support.numpy_to_vtkIdTypeArray(connectivity, deep=True),
    )
    poly.SetPolys(cells)
    if bg_voi is not None and n_tris > 0:
        v_size = float(field.spacing)
        poly = poly_scale(poly, 1.0 / v_size)
        poly = poly_mask(poly, bg_voi)
        poly = poly_scale(poly, v_size)
    return poly


# ----------------------------------------------------------------- lipids
def load_ensemble(path: str | os.PathLike) -> tuple[Lipid, ...]:
    """Load the conformers of an ensemble PDB.

    Args:
        path (str | os.PathLike): The multi-MODEL PDB file.

    Returns:
        tuple[Lipid, ...]: One :class:`~polnet.sample.membranes.lipid.Lipid`
        per MODEL, in file order.

    Raises:
        ValueError: If a model fails to
            parse (:func:`~polnet.sample.membranes.lipid.read_pdb_ensemble`).
    """
    return read_pdb_ensemble(Path(path))


def d_max_from_ensemble(
    ensemble: Sequence[Lipid],
    offset_a: float = DEFAULT_OFFSET_A,
    heavy_only: bool = True,
) -> float:
    """``offset`` plus the largest reach beyond the phosphorus of an ensemble.

    The reach is measured against the tail direction (``-axis``): it is how
    far the head group sticks out past the phosphorus once the lipid is
    placed, so ``|d| <= d_max`` covers every atom of every placed lipid.

    Args:
        ensemble (Sequence[Lipid]): The conformers.
        offset_a (float): Mid-surface-to-phosphorus distance in A.
        heavy_only (bool): Whether hydrogens are left out. They are by
            default, because the registry drops them.

    Returns:
        float: ``offset_a`` plus the largest reach along the head-tail axis
        over the ensemble, in A.

    Raises:
        ValueError: If the head-tail axis of a lipid has no
            direction (:func:`~polnet.sample.membranes.lipid.head_tail_axis`).
    """
    reach = 0.0
    for lipid in ensemble:
        axis = head_tail_axis(lipid)
        rel = lipid.positions - anchor(lipid)
        proj = rel @ axis
        if heavy_only:
            proj = proj[heavy_mask(lipid.elements)]
        reach = max(reach, float(-proj.min()))
    return float(offset_a) + reach


def max_abs_d(
    placement: BilayerPlacement, field: ScalarField, heavy_only: bool = True
) -> float:
    """Largest ``|d|`` of any placed atom, ``d`` interpolated from ``field``.

    On a curved mid-surface the head-group atoms displaced laterally from
    their anchor sit farther out than the axial reach of
    :func:`d_max_from_ensemble` predicts, so the band that must cover every
    rendered atom is the measured envelope, never narrower than the a-priori
    value. ``d`` is read by :func:`field_values_at`, the interpolant the
    render's band uses, so the envelope and the band agree by construction.

    Args:
        placement (BilayerPlacement): The placed bilayer.
        field (ScalarField): The distance field it was placed on.
        heavy_only (bool): Whether hydrogens are left out.

    Returns:
        float: The envelope, in A; ``0.0`` for a placement without lipids.
    """
    worst = 0.0
    for leaflet in (placement.outer, placement.inner):
        if len(leaflet) == 0:
            continue
        # the atoms of each conformer about its phosphorus (the heavy ones
        # alone when asked), posed by chunks of lipids with the placement's
        # own statement: the same coordinates the posed lipids would hold
        local = []
        for template in leaflet.ensemble:
            rel = template.positions - anchor(template)
            local.append(
                rel[heavy_mask(template.elements)] if heavy_only else rel
            )
        local = np.stack(local)
        for start in range(0, len(leaflet), _ENVELOPE_CHUNK):
            rows = slice(start, start + _ENVELOPE_CHUNK)
            xyz = posed_atoms(
                local,
                leaflet.conformer[rows],
                leaflet.rotations[rows],
                leaflet.anchors[rows],
            )
            d = np.abs(field_values_at(field, xyz.reshape(-1, 3)))
            worst = max(worst, float(d.max()))
    return worst


def lipid_rng(
    seed: int | None, tomo_index: int, entity: int
) -> np.random.Generator:
    """Per-membrane generator derived from ``global.seed`` (SeedSequence).

    Args:
        seed (int | None): ``global.seed``, ``None`` in an unseeded run.
        tomo_index (int): Index of the tomogram.
        entity (int): Entity id of the membrane.

    Returns:
        np.random.Generator: Seeded with ``[seed, tomo_index, entity]``.
        Unseeded when ``seed`` is ``None``: the placement is then not
        reproducible, as nothing else in an unseeded run is.
    """
    if seed is None:
        return np.random.default_rng()
    return np.random.default_rng([int(seed), int(tomo_index), int(entity)])


def seed_list(
    seed: int | None, tomo_index: int, entity: int
) -> list[int] | None:
    """Return what :func:`lipid_rng` was seeded with, for the provenance block.

    Args:
        seed (int | None): ``global.seed``, ``None`` in an unseeded run.
        tomo_index (int): Index of the tomogram.
        entity (int): Entity id of the membrane.

    Returns:
        list[int] | None: ``[seed, tomo_index, entity]``, or ``None`` for an
        unseeded run.
    """
    if seed is None:
        return None
    return [int(seed), int(tomo_index), int(entity)]


def packing_params(params: dict) -> PackingParams | None:
    """Return the lipid packing an ``.mbs`` asks for.

    The backend is already resolved (``auto``, the default, to the GPU when
    it answers the probe, else the CPU). See
    :mod:`polnet.sample.membranes.packing` and the ``MB_LIPID_PACKING_*``
    keys in ``docs/user_guide/configuration.md``.

    Args:
        params (dict): The keys and values of an ``.mbs`` file.

    Returns:
        PackingParams | None: The default knobs with the overrides of the
        ``.mbs``, or ``None`` with ``MB_LIPID_PACKING = off``.

    Raises:
        ValueError: If ``params`` holds an unknown ``MB_LIPID_PACKING_*``
            key or a value outside its range
            (:meth:`~polnet.sample.membranes.packing.PackingParams.from_mbs`).
    """
    return PackingParams.from_mbs(params)


def tiling_params(params: dict) -> TilingParams:
    """Return the placement by blocks an ``.mbs`` asks for.

    Args:
        params (dict): The keys and values of an ``.mbs`` file, of which
            ``MB_LIPID_TILING`` and the ``MB_LIPID_TILE_*`` keys are read.

    Returns:
        TilingParams: Always one. Without any key ``mode = "auto"``: the
        membrane is placed by blocks only when its estimated lipid count
        exceeds the GPU packing's cap.

    Raises:
        ValueError: If ``params`` holds an unknown tiling key or a value
            outside its range
            (:meth:`~polnet.sample.membranes.tiled.TilingParams.from_mbs`).
    """
    return TilingParams.from_mbs(params)


def packing_geometry(
    field: ScalarField, offset_a: float = DEFAULT_OFFSET_A
) -> FieldGeometry:
    """Return the leaflet level sets ``d = +/-offset`` of the placement field.

    Bound to :func:`field_values_at` (the band's own interpolant), so the
    phosphorus the packing re-projects onto ``d = +/-offset`` sits on the
    level set the render's band reads.

    Args:
        field (ScalarField): The placement field.
        offset_a (float): Mid-surface-to-phosphorus distance in A.

    Returns:
        FieldGeometry: The geometry the packing takes.
    """
    return FieldGeometry(field, offset_a, field_values_at)


def place_lipids(
    field: ScalarField,
    ensemble: Sequence[Lipid],
    *,
    offset_a: float = DEFAULT_OFFSET_A,
    area_per_lipid_a2: float = DEFAULT_AREA_PER_LIPID_A2,
    sampling_depth_a: float | None = PIVOTAL_DEPTH_A,
    rng: np.random.Generator,
    packing: PackingParams | None = None,
    tiling: TilingParams | None = None,
) -> BilayerPlacement:
    """Place the lipids of one membrane: globally or by blocks, packed or not.

    With ``packing = None`` (the comparison mode, ``MB_LIPID_PACKING = off``)
    this is the blind placement
    (:func:`~polnet.sample.membranes.placement.place_bilayer_on_field`).
    With packing parameters (what an ``.mbs`` asks for by default) the
    conformers are chosen in context during placement and the bilayer is
    then relaxed by :func:`~polnet.sample.membranes.packing.pack_leaflets`.
    A GPU-packed membrane is placed **by blocks**
    (:func:`~polnet.sample.membranes.tiled.place_lipids_by_blocks`:
    sampling, selection and relaxation slab by slab) when its estimated
    lipid count exceeds the packing's cap (``mode = "auto"``) or whatever
    its count (``mode = "on"``). With ``mode = "off"``, or in ``auto``
    without the GPU packing or within the cap, the global path runs.

    Args:
        field (ScalarField): The signed distance field of the mid-surface.
        ensemble (Sequence[Lipid]): The conformers to draw from.
        offset_a (float): Mid-surface-to-phosphorus distance in A.
        area_per_lipid_a2 (float): Target area per lipid in A^2.
        sampling_depth_a (float | None): Depth ``|d|`` at which the leaflets
            are sampled, in A: the pivotal plane by default
            (:data:`~polnet.sample.membranes.lipid.PIVOTAL_DEPTH_A`);
            ``None`` samples the phosphate plane ``d = +/-offset_a``.
        rng (np.random.Generator): The membrane's random stream.
        packing (PackingParams | None): The packing knobs; ``None`` leaves
            the blind placement.
        tiling (TilingParams | None): The placement by blocks; ``None`` is
            ``mode = "auto"``.

    Returns:
        BilayerPlacement: The placement, with the packing record in
        ``packing`` when packed and the record of the blocks in ``tiling``
        when placed by blocks.

    Raises:
        ValueError: If ``tiling.mode`` is ``"on"`` without the GPU packing,
            if ``offset_a`` or ``area_per_lipid_a2`` is not strictly
            positive, if ``sampling_depth_a`` is not in ``(0, offset_a]``,
            or if ``ensemble`` is empty: on the global path
            :func:`~polnet.sample.membranes.placement.place_leaflet` says
            so; by blocks the error is numpy's ``high <= 0``, from the
            conformer draw (or the heavy-atom count one below, when the
            outer leaflet has no usable site). Also if a conformer has no
            head-tail axis
            (:func:`~polnet.sample.membranes.lipid.head_tail_axis`; placed
            blind, only a conformer that is drawn) or, with ``packing``, if
            the conformers differ in their heavy-atom
            count (:func:`~polnet.sample.membranes.selection.ensemble_arrays`).
    """
    tiling = TilingParams() if tiling is None else tiling
    gpu_packing = packing is not None and packing.backend == "gpu"
    if tiling.mode == "on" or (tiling.mode == "auto" and gpu_packing):
        depth = offset_a if sampling_depth_a is None else sampling_depth_a
        n_estimated, meshes = estimate_lipid_count(
            field, depth, area_per_lipid_a2
        )
        tiled, reason = tiling.decides_to_tile(n_estimated, packing)
        if tiled:
            n_blocks = tiling.n_blocks(n_estimated)
            logger.info(
                "Lipid placement by blocks (%s): %d slab(s) of "
                "about %d lipids.",
                reason,
                n_blocks,
                int(round(n_estimated / n_blocks)),
            )
            return place_lipids_by_blocks(
                field,
                ensemble,
                offset_a=offset_a,
                area_per_lipid_a2=area_per_lipid_a2,
                sampling_depth_a=sampling_depth_a,
                rng=rng,
                packing=packing,
                tiling=tiling,
                n_blocks=n_blocks,
                meshes=meshes,
                values_at=field_values_at,
            )
        logger.info("Lipid placement: global path (%s).", reason)
        del meshes
    placement = place_bilayer_on_field(
        field,
        ensemble,
        offset=offset_a,
        area_per_lipid_a2=area_per_lipid_a2,
        sampling_depth_a=sampling_depth_a,
        rng=rng,
        packing=packing,
    )
    if packing is None:
        return placement
    return pack_leaflets(
        placement, ensemble, packing_geometry(field, offset_a), packing
    )


def canonical_wxyz(rotation: np.ndarray) -> np.ndarray:
    """Return the canonical unit quaternion of a rotation matrix.

    Args:
        rotation (np.ndarray): ``(3, 3)`` rotation matrix.

    Returns:
        np.ndarray: ``(4,)`` unit quaternion ``(w, x, y, z)`` with
        ``w >= 0``.
    """
    q = np.asarray(
        rot_to_quat(np.asarray(rotation, dtype=np.float64)), dtype=np.float64
    )
    if q[0] < 0.0:
        q = -q
    return q


def canonical_wxyz_rows(rotations: np.ndarray) -> np.ndarray:
    """Return the canonical unit quaternions of a stack of rotation matrices.

    Row by row what :func:`canonical_wxyz` gives, bit for bit; measured on
    100 k packed lipids, 100 times faster than the row loop.

    Args:
        rotations (np.ndarray): ``(N, 3, 3)`` rotation matrices.

    Returns:
        np.ndarray: ``(N, 4)`` unit quaternions ``(w, x, y, z)`` with
        ``w >= 0``; ``(0, 4)`` without matrices.
    """
    matrices = np.asarray(rotations, dtype=np.float64).reshape(-1, 3, 3)
    if len(matrices) == 0:
        return np.empty((0, 4), dtype=np.float64)
    # one scipy ``Rotation.from_matrix`` over the stack runs on each matrix
    # the conversion ``rot_to_quat`` runs on one
    xyzw = Rotation.from_matrix(matrices).as_quat().reshape(-1, 4)
    wxyz = np.stack(
        [xyzw[:, 3], xyzw[:, 0], xyzw[:, 1], xyzw[:, 2]], axis=1
    ).astype(np.float64, copy=False)
    return np.where(wxyz[:, :1] < 0.0, -wxyz, wxyz)


def to_motifs(
    placement: BilayerPlacement,
    *,
    label: int,
    bg_voi: np.ndarray,
    v_size: float,
) -> tuple[np.ndarray, int]:
    """Return the ``MOTIF_DTYPE`` rows of a placed bilayer, one entity.

    Row semantics for ``kind = "lipid"`` (``motifs/table.py``):

    * ``label``: the membrane's entity id, the same in every row;
    * ``polymer``: leaflet, ``0`` = outer (the ``d > 0`` side),
      ``1`` = inner;
    * ``monomer``: conformer reference, 1-based = MODEL number of the
      ensemble = ``model`` of the registry entry
      ``templates[monomer - 1]``;
    * ``x, y, z``: the phosphorus, in A, VOI frame;
    * ``q1..q4``: unit quaternion ``(w, x, y, z)``, active, canonical
      (``w >= 0``).

    With the template's phosphorus at the local origin,
    ``render.density.transform_atoms``'s ``xyz = R . a + t`` reproduces the
    placement's ``placed = anchor + R . (template - P)``.

    Args:
        placement (BilayerPlacement): The placed bilayer.
        label (int): Entity id of the membrane.
        bg_voi (np.ndarray): ``(nx, ny, nz)`` bool placement domain, the VOI
            minus the ``voi_offset`` border.
        v_size (float): Voxel size in A.

    Returns:
        tuple[np.ndarray, int]: ``(motifs, n_dropped)``: the rows, outer
        leaflet first, then inner, in placement order (the table writer
        re-sorts by ``(z, y, x)``), and the number of lipids dropped because
        the nearest voxel of their anchor is outside ``bg_voi``.
    """
    # the rows come from the leaflets' arrays (anchor, rotation, conformer),
    # never from posed atoms: the rounding to the nearest voxel and the
    # quaternion are the per-row statements applied to the whole column
    shape = np.asarray(bg_voi.shape)
    parts = []
    n_dropped = 0
    for leaflet_id, leaflet in (
        (LEAFLET_OUTER, placement.outer),
        (LEAFLET_INNER, placement.inner),
    ):
        if len(leaflet) == 0:
            continue
        points = np.asarray(leaflet.anchors, dtype=np.float64).reshape(-1, 3)
        idx = np.round(points / v_size).astype(np.int64)
        inside = np.all(idx >= 0, axis=1) & np.all(idx < shape, axis=1)
        keep = inside.copy()
        keep[inside] = bg_voi[idx[inside, 0], idx[inside, 1], idx[inside, 2]]
        n_dropped += int((~keep).sum())
        if not keep.any():
            continue
        q = canonical_wxyz_rows(leaflet.rotations[keep])
        rows = np.empty(int(keep.sum()), dtype=MOTIF_DTYPE)
        rows["label"] = int(label)
        rows["polymer"] = int(leaflet_id)
        rows["monomer"] = leaflet.conformer[keep] + 1
        rows["x"], rows["y"], rows["z"] = (
            points[keep, 0],
            points[keep, 1],
            points[keep, 2],
        )
        rows["q1"], rows["q2"], rows["q3"], rows["q4"] = (
            q[:, 0],
            q[:, 1],
            q[:, 2],
            q[:, 3],
        )
        parts.append(rows)
    if not parts:
        return np.empty(0, dtype=MOTIF_DTYPE), n_dropped
    return np.concatenate(parts), n_dropped


# ------------------------------------------------------------ bookkeeping
def template_codes(
    prefix: str, n_conformers: int, registry: Registry
) -> list[str]:
    """Return the template codes ``prefix001, ...`` of an ensemble, checked.

    Args:
        prefix (str): Prefix of the codes.
        n_conformers (int): Number of conformers of the ensemble.
        registry (Registry): The template registry.

    Returns:
        list[str]: One code per conformer: ``prefix`` and the 1-based conformer
        number, zero-padded to three digits.

    Raises:
        KeyError: If a code is not registered.
        ValueError: If a registered entry's ``model`` is not the conformer
            number the code stands for.
    """
    codes = []
    for k in range(1, int(n_conformers) + 1):
        code = f"{prefix}{k:03d}"
        entry = registry[code]
        if entry.model != k:
            raise ValueError(
                f"{code}: registry model {entry.model!r} is not conformer {k}"
            )
        codes.append(code)
    return codes


def tiling_record(tiling: dict) -> dict:
    """``BilayerPlacement.tiling`` without what differs between two runs.

    Args:
        tiling (dict): The record of a placement by blocks.

    Returns:
        dict: A copy without ``wall_s`` and ``device_used_gib_max``, and
        without the ``wall_s`` of each entry of ``stages``, so that a seed
        writes one table.
    """
    record = {
        k: v
        for k, v in tiling.items()
        if k not in ("wall_s", "device_used_gib_max")
    }
    record["stages"] = [
        {k: v for k, v in stage.items() if k != "wall_s"}
        for stage in tiling.get("stages", [])
    ]
    return record


def lipid_registry_entry(
    *,
    label: int,
    code: str,
    templates: list[str],
    d_max_a: float,
    d_max_apriori_a: float,
    envelope_a: float,
    n_components: int,
    placement: BilayerPlacement,
    n_rows: int,
    n_dropped: int,
    geometry: dict,
    params: dict,
    ensemble_path: str | os.PathLike,
    v_size: float,
    seeds: list[int] | None,
) -> dict:
    """Return the ``label_registry`` entry of a lipid membrane (schema 3.2).

    ``kind``, ``templates`` and ``band`` are what the render reads; the
    ``lipid`` block is provenance and is ignored by the render. A packed
    placement adds its ``packing`` record (parameters, statistics before and
    after, iterations) to the ``lipid`` block, without its wall time, which
    goes to the log, and one placed by blocks its ``tiling`` record
    (:func:`tiling_record`), so that two runs of one seed write one and the
    same table. An unpacked placement adds nothing.

    Args:
        label (int): Entity id of the membrane.
        code (str): Code of the entry.
        templates (list[str]): Template codes of the
            conformers (:func:`template_codes`).
        d_max_a (float): Half width ``d_max`` of the band, in A.
        d_max_apriori_a (float): The a-priori half width
            (:func:`d_max_from_ensemble`), in A.
        envelope_a (float): Largest ``|d|`` of a placed atom
            (:func:`max_abs_d`), in A.
        n_components (int): Connected components of the
            band (:func:`band_components`).
        placement (BilayerPlacement): The placed bilayer.
        n_rows (int): Rows written to the motif table.
        n_dropped (int): Lipids dropped at the border (:func:`to_motifs`).
        geometry (dict): The sidecar's ``geometry`` block of the
            band (:func:`field_geometry`).
        params (dict): ``ensemble``, ``offset_a`` and ``area_per_lipid_a2``,
            and optionally ``species`` (``POPC`` when absent) and
            ``sampling_depth_a`` (absent or ``None``: the phosphate plane).
        ensemble_path (str | os.PathLike): The ensemble PDB, hashed as
            ``ensemble_sha256``.
        v_size (float): Voxel size in A.
        seeds (list[int] | None): What the generator was seeded
            with (:func:`seed_list`).

    Returns:
        dict: The entry: ``label``, ``type = "membrane"``, ``code``,
        ``kind = "lipid"``, ``templates``, ``band`` and ``lipid``.

    Raises:
        KeyError: If ``params`` lacks ``ensemble``, ``offset_a`` or
            ``area_per_lipid_a2``, or if ``geometry`` lacks ``construction``
            or that block its ``edge_A`` or ``bound_A``.
        OSError: If ``ensemble_path`` cannot be read.
    """
    depth = params.get("sampling_depth_a")
    packing = {}
    if placement.packing is not None:
        packing = {
            "packing": {
                k: v for k, v in placement.packing.items() if k != "wall_s"
            }
        }
    if placement.tiling is not None:
        packing["tiling"] = tiling_record(placement.tiling)
    return {
        "label": int(label),
        "type": "membrane",
        "code": code,
        "kind": LIPID_KIND,
        "templates": list(templates),
        "band": {
            "d_max_A": float(d_max_a),
            "d_max_apriori_A": float(d_max_apriori_a),
            "envelope_A": float(envelope_a),
            "source": "heavy_atoms",
            "n_components": int(n_components),
        },
        "lipid": {
            "species": params.get("species", "POPC"),
            "ensemble": params["ensemble"],
            "ensemble_sha256": hashlib.sha256(
                Path(ensemble_path).read_bytes()
            ).hexdigest(),
            "n_conformers": int(len(templates)),
            "offset_A": float(params["offset_a"]),
            "sampling_depth_A": None if depth is None else float(depth),
            "sampling_plane": "phosphate" if depth is None else "pivotal",
            "area_per_lipid_A2": float(params["area_per_lipid_a2"]),
            "distance_field": {
                "spacing_A": float(v_size),
                "construction": MESH_DISTANCE_CONSTRUCTION,
                "edge_A": float(geometry["construction"]["edge_A"]),
                "bound_A": float(geometry["construction"]["bound_A"]),
                "sign": "negative_inside",
            },
            "geometry": geometry,
            "n_outer": int(len(placement.outer)),
            "n_inner": int(len(placement.inner)),
            "n_rows": int(n_rows),
            "n_dropped_border": int(n_dropped),
            "n_skipped_normals": int(
                placement.outer.n_skipped + placement.inner.n_skipped
            ),
            "outer_mesh_area_A2": float(placement.outer_mesh_area_a2),
            "inner_mesh_area_A2": float(placement.inner_mesh_area_a2),
            "seed": seeds,
            **packing,
        },
    }
