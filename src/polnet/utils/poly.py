"""``vtkPolyData`` helpers.

Contains geometric queries (closest point, volume, closedness,
surface area, diameter, centre of mass), random sampling on a surface, point-
and cell-data annotation from a scalar field or a label, masking,
decimation, and the merge of two polys with padded
arrays (:func:`merge_polys`).
"""

import math
from collections.abc import Sequence

import numpy as np
import vtk
from scipy import stats

from ..logging_conf import _LOGGER as logger
from .affine import (
    angle_axis_to_quat,
    quat_mult,
    rot_to_quat,
    vect_to_zmat,
)
from .utils import (
    nn_iterp,
    points_distance,
    poly_record_volume,
    poly_recorded_volume,
    trilin_interp,
)

GTRUTH_VTP_LBLS = "gt_labels"


def find_point_on_poly(
    point: Sequence[float], poly: vtk.vtkPolyData
) -> tuple[np.ndarray, np.ndarray]:
    """Find the closest point of a vtkPolyData to a reference point.

    The search is over the points of the dataset: the answer is its
    nearest vertex, not the nearest position on a cell.

    Args:
        point (Sequence[float]): Reference 3-D coordinate.
        poly (vtk.vtkPolyData): Surface to search; it must carry
            point normals.

    Returns:
        tuple[np.ndarray, np.ndarray]: A pair
        (closest_point, normal) both as 3-element arrays.

    Raises:
        ValueError: If point does not have exactly 3 elements.
        AttributeError: If poly has no point normals.
    """
    if not hasattr(point, "__len__") or len(point) != 3:
        raise ValueError("point must have exactly 3 elements.")

    point_tree = vtk.vtkKdTreePointLocator()
    point_tree.SetDataSet(poly)
    point_tree.BuildLocator()
    cpoint_id = point_tree.FindClosestPoint(point)
    normals = poly.GetPointData().GetNormals()
    return np.asarray(poly.GetPoint(cpoint_id)), np.asarray(
        normals.GetTuple(cpoint_id)
    )


def gen_rand_quaternion_on_vector(
    vect: Sequence[float] | np.ndarray,
) -> np.ndarray:
    """Generate a unit quaternion aligning Z-axis to a vector.

    Combines a rotation from the Z-axis to vect with a uniform
    random spin around vect (one draw from the NumPy global
    generator), producing an orientation compatible with placing a
    molecule on a membrane normal.

    Args:
        vect (Sequence[float] | np.ndarray): Reference direction as a 3-element
            vector; it need not be unit.

    Returns:
        np.ndarray: A unit quaternion (w, x, y, z). Its rotation
        (:func:`~polnet.utils.affine.quat_to_mat`) takes the Z-axis
        onto the direction of vect, to float32 rounding.

    Raises:
        ValueError: If vect does not have exactly 3 elements.
    """
    if not hasattr(vect, "__len__") or len(vect) != 3:
        raise ValueError("vect must have exactly 3 elements.")

    rnd_ang = 360.0 * np.random.random() - 180.0
    q1 = angle_axis_to_quat(rnd_ang, vect[0], vect[1], vect[2])
    M = vect_to_zmat(np.asarray(vect), mode="passive")
    q = rot_to_quat(M)
    return quat_mult(q, q1)


def gen_uni_s2_sample_on_poly(
    center: np.ndarray, rad: float, thick: float, poly: vtk.vtkPolyData
) -> tuple[float, float, float] | None:
    """Sample a random point on a hollow-sphere / PolyData intersection.

    Finds all PolyData points within ``rad + thick/2`` of center,
    draws as many of them as there are, uniformly with replacement
    (NumPy global generator), and returns the first one farther than
    ``rad - thick/2``.

    Args:
        center (np.ndarray): Sphere centre as a 3-element array.
        rad (float): Sphere radius, in the length unit of the
            coordinates of poly.
        thick (float): Shell thickness, in the same unit.
        poly (vtk.vtkPolyData): Surface to sample from.

    Returns:
        tuple[float, float, float] | None: The coordinates of a point
        of poly in the shell, or None if no draw falls in it, which
        includes a poly with no point within ``rad + thick/2``.

    Raises:
        ValueError: If center does not have exactly 3 elements, or
            rad or thick is <= 0.
        TypeError: If poly is not a vtkPolyData instance.
    """
    if not hasattr(center, "__len__") or len(center) != 3:
        raise ValueError("center must have exactly 3 elements.")
    if rad <= 0 or thick <= 0:
        raise ValueError("rad and thick must be > 0.")
    if not isinstance(poly, vtk.vtkPolyData):
        raise TypeError("poly must be a vtkPolyData instance.")

    # Find poly points within rad+thick
    kdtree = vtk.vtkKdTreePointLocator()
    kdtree.SetDataSet(poly)
    kdtree.BuildLocator()
    pids = vtk.vtkIdList()
    kdtree.FindPointsWithinRadius(rad + 0.5 * thick, center, pids)

    min_dst, n_pts = rad - 0.5 * thick, pids.GetNumberOfIds()
    for i in np.random.randint(0, n_pts, n_pts):
        pt = poly.GetPoint(pids.GetId(i))
        hold = center - pt
        if math.sqrt((hold * hold).sum()) > min_dst:
            return pt
    return None


def poly_reverse_normals(poly: vtk.vtkPolyData) -> vtk.vtkPolyData:
    """Reverse the outward normals of a vtkPolyData surface.

    Args:
        poly (vtk.vtkPolyData): Input polygon dataset; not modified.

    Returns:
        vtk.vtkPolyData: Copy of the input with its point normals
        flipped and the order of the points of every cell reversed.

    Raises:
        TypeError: If poly is not a vtkPolyData instance.
    """
    if not isinstance(poly, vtk.vtkPolyData):
        raise TypeError("poly must be a vtkPolyData instance.")
    reverse = vtk.vtkReverseSense()
    reverse.SetInputData(poly)
    reverse.ReverseNormalsOn()
    reverse.Update()
    return reverse.GetOutput()


def poly_volume(poly: vtk.vtkPolyData) -> float:
    """Compute the enclosed volume of a closed vtkPolyData surface.

    It is the volume of the mesh as it stands: a volume recorded on
    the surface (:func:`~polnet.utils.utils.poly_recorded_volume`) is
    not read. The value is the surface's volume only if the surface
    is closed (:func:`poly_is_closed`). On an open one, such as a
    monomer surface after :func:`poly_decimate`, it comes out biased
    and changes with the surface's position and orientation.

    Args:
        poly (vtk.vtkPolyData): Closed triangle mesh. Only triangles
            are measured: a cube of quads gives 0.0.

    Returns:
        float: Enclosed volume, in the cubed length unit of the
        surface's coordinates; 0.0 for a dataset with no cells.

    Raises:
        TypeError: If poly is not a vtkPolyData instance.
    """
    if not isinstance(poly, vtk.vtkPolyData):
        raise TypeError("poly must be a vtkPolyData instance.")
    mass = vtk.vtkMassProperties()
    mass.SetInputData(poly)
    return mass.GetVolume()


def poly_is_closed(poly: vtk.vtkPolyData) -> bool:
    """Return whether a triangle surface is closed.

    Edges are matched by point ids, so two cells that meet at
    coincident but distinct points leave a boundary there (the output
    of ``vtkCubeSource``, with 24 points, is not closed). A surface
    made of several closed pieces is closed. So is, having no edges, a
    dataset with only vertex or line cells.

    Args:
        poly (vtk.vtkPolyData): Polygon dataset.

    Returns:
        bool: True if the surface has cells and every edge is shared
        by exactly two of them (no boundary edge, no non-manifold
        edge); False for a dataset with no cells.
    """
    if poly.GetNumberOfCells() == 0:
        return False
    edges = vtk.vtkFeatureEdges()
    edges.SetInputData(poly)
    edges.BoundaryEdgesOn()
    edges.NonManifoldEdgesOn()
    edges.FeatureEdgesOff()
    edges.ManifoldEdgesOff()
    edges.Update()
    return edges.GetOutput().GetNumberOfCells() == 0


def poly_surface_area(poly: vtk.vtkPolyData) -> float:
    """Compute the surface area of a vtkPolyData mesh.

    Args:
        poly (vtk.vtkPolyData): Triangle mesh. Only triangles are
            measured: a cube of quads gives 0.0.

    Returns:
        float: Surface area, in the squared length unit of the
        surface's coordinates.

    Raises:
        TypeError: If poly is not a vtkPolyData instance.
    """
    if not isinstance(poly, vtk.vtkPolyData):
        raise TypeError("poly must be a vtkPolyData instance.")
    mass = vtk.vtkMassProperties()
    mass.SetInputData(poly)
    return mass.GetSurfaceArea()


def add_sfield_to_poly(
    poly: vtk.vtkPolyData,
    sfield: np.ndarray,
    name: str,
    dtype: str = "float",
    interp: str = "NN",
    mode: str = "points",
) -> None:
    """Sample a 3-D scalar field onto vtkPolyData point/cell data.

    The coordinates of a point are read as voxel indices of the
    field, X along axis 0. Each point is mapped to its scalar-field
    value via the chosen interpolation method; a cell takes the most
    frequent value over its own points (the smallest of them when
    none repeats). The values are stored as a named array on the
    poly, replacing one of the same name.

    Args:
        poly (vtk.vtkPolyData): Dataset to annotate, in place.
        sfield (np.ndarray): Input 3-D scalar field.
        name (str): Name for the new scalar array.
        dtype (str): Output data type: 'float' (default) or
            'int', which truncates the values towards zero.
        interp (str): Interpolation strategy: 'NN' (default,
            nearest-neighbour) or 'trilin' (trilinear).
        mode (str): What to annotate, 'points' (default) or 'cells'.

    Raises:
        TypeError: If sfield is not a numpy array or name is not
            a string; also, when poly has points to sample, if
            sfield is not 3-D.
        ValueError: If dtype, interp, or mode is invalid, or a
            sampled point of poly lies outside
            sfield (:func:`~polnet.utils.utils.trilin_interp`).
    """
    if not isinstance(sfield, np.ndarray):
        raise TypeError("sfield must be a numpy array.")
    if not isinstance(name, str):
        raise TypeError("name must be a string.")
    if dtype not in ("float", "int"):
        raise ValueError("dtype must be 'float' or 'int'.")
    if interp not in ("NN", "trilin"):
        raise ValueError("interp must be 'NN' or 'trilin'.")
    if interp == "trilin":
        interp_func = trilin_interp
    else:
        interp_func = nn_iterp
    if mode not in ("points", "cells"):
        raise ValueError("mode must be 'points' or 'cells'.")

    cast = int if dtype == "int" else float

    if mode == "points":
        n_points = poly.GetNumberOfPoints()
        if dtype == "int":
            arr = vtk.vtkIntArray()
        else:
            arr = vtk.vtkFloatArray()
        arr.SetName(name)
        arr.SetNumberOfComponents(1)
        arr.SetNumberOfValues(n_points)
        for i in range(n_points):
            x, y, z = poly.GetPoint(i)
            arr.SetValue(i, cast(interp_func(x, y, z, sfield)))
        poly.GetPointData().AddArray(arr)
    else:
        if dtype == "int":
            arr = vtk.vtkIntArray()
        else:
            arr = vtk.vtkFloatArray()
        n_cells = poly.GetNumberOfCells()
        arr.SetName(name)
        arr.SetNumberOfComponents(1)
        arr.SetNumberOfValues(n_cells)
        for i in range(n_cells):
            cell = vtk.vtkGenericCell()
            poly.GetCell(i, cell)
            pts = cell.GetPoints()
            n_pts = pts.GetNumberOfPoints()
            if dtype == "int":
                values = np.zeros(shape=n_pts, dtype=int)
            else:
                values = np.zeros(shape=n_pts, dtype=float)
            for j in range(n_pts):
                x, y, z = pts.GetPoint(j)
                values[j] = interp_func(x, y, z, sfield)
            arr.SetValue(i, cast(stats.mode(values, keepdims=False).mode))
        poly.GetCellData().AddArray(arr)


def poly_mask(poly: vtk.vtkPolyData, mask: np.ndarray) -> vtk.vtkPolyData:
    """Remove vtkPolyData cells whose vertices fall outside a mask.

    Any cell with at least one vertex at a False (or out-of-bounds)
    voxel is removed. The voxel of a vertex is its coordinates
    rounded with Python's ``round`` (halves go to the even integer).

    Args:
        poly (vtk.vtkPolyData): Input polygon dataset; not modified.
        mask (np.ndarray): 3-D boolean mask array.

    Returns:
        vtk.vtkPolyData: Filtered dataset with masked cells
        removed; all the points of the input are kept.

    Raises:
        TypeError: If mask dtype is not bool.
        ValueError: If mask is not 3-D.
    """
    if mask.dtype != bool:
        raise TypeError("mask must be boolean.")
    m_x, m_y, m_z = mask.shape
    del_cell_ids = vtk.vtkIdTypeArray()
    for i in range(poly.GetNumberOfCells()):
        cell = vtk.vtkGenericCell()
        poly.GetCell(i, cell)
        pts = cell.GetPoints()
        for j in range(pts.GetNumberOfPoints()):
            x, y, z = pts.GetPoint(j)
            x, y, z = int(round(x)), int(round(y)), int(round(z))
            if (
                x < 0
                or x >= m_x
                or y < 0
                or y >= m_y
                or z < 0
                or z >= m_z
                or not mask[x, y, z]
            ):
                del_cell_ids.InsertNextValue(i)
                break
    rm_filter = vtk.vtkRemovePolyData()
    rm_filter.AddInputData(poly)
    rm_filter.SetCellIds(del_cell_ids)
    rm_filter.Update()
    return rm_filter.GetOutput()


#: Sentinel used by :func:`merge_polys` to pad a signed integer
#: array on the side that does not define it. Unsigned integer
#: arrays are padded with the array's own type maximum instead,
#: since -1 does not fit. Consumers must treat MERGE_FILL_INT (or
#: NaN, for float/double arrays) as "array not defined for this
#: element", distinct from any real label, including a genuine 0.
MERGE_FILL_INT = -1

#: vtkDataArray type ids padded with NaN by :func:`merge_polys`.
_MERGE_FLOAT_VTK_TYPES = frozenset((vtk.VTK_FLOAT, vtk.VTK_DOUBLE))

#: vtkDataArray type ids padded with MERGE_FILL_INT (or, if
#: unsigned, the type maximum) by :func:`merge_polys`.
_MERGE_INT_VTK_TYPES = frozenset(
    (
        vtk.VTK_CHAR,
        vtk.VTK_SIGNED_CHAR,
        vtk.VTK_UNSIGNED_CHAR,
        vtk.VTK_SHORT,
        vtk.VTK_UNSIGNED_SHORT,
        vtk.VTK_INT,
        vtk.VTK_UNSIGNED_INT,
        vtk.VTK_LONG,
        vtk.VTK_UNSIGNED_LONG,
        vtk.VTK_LONG_LONG,
        vtk.VTK_UNSIGNED_LONG_LONG,
        vtk.VTK_ID_TYPE,
    )
)


def _merge_arrays_by_name(
    field_data: vtk.vtkFieldData,
) -> dict[str, vtk.vtkDataArray | None]:
    """Map array name to array for a vtkPointData/vtkCellData.

    Args:
        field_data (vtk.vtkFieldData): Point-data or
            cell-data container.

    Returns:
        dict[str, vtk.vtkDataArray | None]: Array name to array; to
        None for an array that is not a vtkDataArray (a
        vtkStringArray, for one).
    """
    return {
        field_data.GetArrayName(i): field_data.GetArray(i)
        for i in range(field_data.GetNumberOfArrays())
    }


def _merge_padding_array(
    template: vtk.vtkDataArray, n_elems: int
) -> vtk.vtkDataArray:
    """Build a padding array with the same class as template.

    Args:
        template (vtk.vtkDataArray): Array whose VTK class and
            component count the padding array copies.
        n_elems (int): Number of tuples to fill.

    Returns:
        vtk.vtkDataArray: New array, named like template, with
        n_elems tuples set to the merge sentinel.
    """
    vtk_type = template.GetDataType()
    arr = vtk.vtkDataArray.CreateDataArray(vtk_type)
    arr.SetName(template.GetName())
    arr.SetNumberOfComponents(template.GetNumberOfComponents())
    arr.SetNumberOfTuples(n_elems)
    if vtk_type in _MERGE_FLOAT_VTK_TYPES:
        fill = float("nan")
    elif vtk.vtkDataArray.GetDataTypeMin(vtk_type) < 0:
        fill = MERGE_FILL_INT
    else:
        fill = vtk.vtkDataArray.GetDataTypeMax(vtk_type)
    arr.Fill(fill)
    return arr


def _merge_pad_field_data(
    data_1: vtk.vtkFieldData,
    data_2: vtk.vtkFieldData,
    n_1: int,
    n_2: int,
    skip_1: bool,
    skip_2: bool,
) -> None:
    """Pad each side's field data with arrays only the other defines.

    For every array name present on exactly one side, adds a
    same-class, sentinel-filled array of that name to the side that
    lacks it, so the union of names survives vtkAppendPolyData. An
    array present, under the same name, on both sides is left
    untouched when its type and component count match; when they do
    not match, or when a name-only-on-one-side array has a numeric
    type :func:`merge_polys` does not know how to pad (for example
    vtkBitArray), the mismatch is logged and left for
    vtkAppendPolyData to silently drop. An array that is not a
    vtkDataArray (for example vtkStringArray) reads as missing: on
    a side that is padded, the padding of its name replaces it when
    the other side has a paddable array of that name, and
    AttributeError is raised when the other side has no numeric
    array of that name.

    Args:
        data_1 (vtk.vtkFieldData): First poly's point-data or
            cell-data container; mutated in place.
        data_2 (vtk.vtkFieldData): Second poly's point-data or
            cell-data container; mutated in place.
        n_1 (int): Number of tuples (points or cells) on the
            first poly.
        n_2 (int): Number of tuples on the second poly.
        skip_1 (bool): True when the first poly has zero points and
            zero cells overall, so padding it is pointless.
        skip_2 (bool): Same as skip_1, for the second poly.
    """
    arrays_1 = _merge_arrays_by_name(data_1)
    arrays_2 = _merge_arrays_by_name(data_2)
    for name in set(arrays_1) | set(arrays_2):
        arr_1, arr_2 = arrays_1.get(name), arrays_2.get(name)
        if arr_1 is not None and arr_2 is not None:
            if (
                arr_1.GetDataType() != arr_2.GetDataType()
                or arr_1.GetNumberOfComponents()
                != arr_2.GetNumberOfComponents()
            ):
                logger.warning(
                    "merge_polys: array '%s' differs in type or "
                    "component count between the two inputs; "
                    "vtkAppendPolyData will drop it.",
                    name,
                )
            continue
        template = arr_1 if arr_1 is not None else arr_2
        vtk_type = template.GetDataType()
        if (
            vtk_type not in _MERGE_FLOAT_VTK_TYPES
            and vtk_type not in _MERGE_INT_VTK_TYPES
        ):
            logger.warning(
                "merge_polys: array '%s' has a type merge_polys "
                "cannot pad; vtkAppendPolyData will drop it.",
                name,
            )
            continue
        if arr_1 is None and not skip_1:
            data_1.AddArray(_merge_padding_array(template, n_1))
        elif arr_2 is None and not skip_2:
            data_2.AddArray(_merge_padding_array(template, n_2))


def merge_polys(
    poly_1: vtk.vtkPolyData, poly_2: vtk.vtkPolyData
) -> vtk.vtkPolyData:
    """Merge two vtkPolyData objects into a single dataset.

    ``vtkAppendPolyData`` on its own keeps only the point- and
    cell-data arrays present on both inputs. Here an array that only
    one input defines is first padded on the other, so the union of
    the arrays survives: with NaN for float and double arrays, with
    MERGE_FILL_INT (-1) for signed integers and with the maximum of
    the type for unsigned ones. Consumers must treat those values as
    "array not defined for this element", distinct from any real
    label, including a genuine 0.

    A numeric array of a type that is not padded (vtkBitArray), or
    one whose name is on both sides with a different data type or
    component count, is dropped, and a warning names it. An input
    with no points and no cells is not padded. Neither input is
    mutated; the field data of the result are those of ``poly_1``.

    Args:
        poly_1 (vtk.vtkPolyData): First polygon dataset.
        poly_2 (vtk.vtkPolyData): Second polygon dataset.

    Returns:
        vtk.vtkPolyData: Combined dataset, ``poly_1`` first.

    Raises:
        TypeError: If either argument is not a vtkPolyData.
        AttributeError: If the point or cell data of an input hold an
            array that is not a vtkDataArray (a vtkStringArray, say)
            whose name no numeric array of the other input bears.
    """
    if not isinstance(poly_1, vtk.vtkPolyData) or not isinstance(
        poly_2, vtk.vtkPolyData
    ):
        raise TypeError("Both inputs must be vtkPolyData.")

    poly_1c = vtk.vtkPolyData()
    poly_1c.ShallowCopy(poly_1)
    poly_2c = vtk.vtkPolyData()
    poly_2c.ShallowCopy(poly_2)

    skip_1 = (
        poly_1c.GetNumberOfPoints() == 0 and poly_1c.GetNumberOfCells() == 0
    )
    skip_2 = (
        poly_2c.GetNumberOfPoints() == 0 and poly_2c.GetNumberOfCells() == 0
    )

    _merge_pad_field_data(
        poly_1c.GetPointData(),
        poly_2c.GetPointData(),
        poly_1c.GetNumberOfPoints(),
        poly_2c.GetNumberOfPoints(),
        skip_1,
        skip_2,
    )
    _merge_pad_field_data(
        poly_1c.GetCellData(),
        poly_2c.GetCellData(),
        poly_1c.GetNumberOfCells(),
        poly_2c.GetNumberOfCells(),
        skip_1,
        skip_2,
    )

    app_flt = vtk.vtkAppendPolyData()
    app_flt.AddInputData(poly_1c)
    app_flt.AddInputData(poly_2c)
    app_flt.Update()
    return app_flt.GetOutput()


def add_label_to_poly(
    poly: vtk.vtkPolyData, lbl: int, p_name: str, mode: str = "cell"
) -> None:
    """Assign a uniform integer label to all elements of a poly.

    Creates (or overwrites) a named integer scalar array on the
    poly's cell data, point data, or both.

    Args:
        poly (vtk.vtkPolyData): Dataset to annotate, in place.
        lbl (int): Label value to assign.
        p_name (str): Name of the scalar array.
        mode (str): Target: 'cell' (default), 'point', or 'both'.

    Raises:
        ValueError: If mode is not 'cell', 'point', or 'both'.
        TypeError: If poly is not a vtkPolyData instance.
    """
    if mode not in ("cell", "point", "both"):
        raise ValueError("mode must be 'cell', 'point' or 'both'.")
    if not isinstance(poly, vtk.vtkPolyData):
        raise TypeError("poly must be a vtkPolyData instance.")
    lbl, p_name = int(lbl), str(p_name)

    if mode in ("cell", "both"):
        arr = vtk.vtkIntArray()
        n_cells = poly.GetNumberOfCells()
        arr.SetName(p_name)
        arr.SetNumberOfComponents(1)
        arr.SetNumberOfValues(n_cells)
        for i in range(n_cells):
            arr.SetValue(i, lbl)
        poly.GetCellData().AddArray(arr)
    if mode in ("point", "both"):
        arr = vtk.vtkIntArray()
        n_points = poly.GetNumberOfPoints()
        arr.SetName(p_name)
        arr.SetNumberOfComponents(1)
        arr.SetNumberOfValues(n_points)
        for i in range(n_points):
            arr.SetValue(i, lbl)
        poly.GetPointData().AddArray(arr)


def points_to_poly_spheres(
    points: Sequence[Sequence[float]], rad: float
) -> vtk.vtkPolyData:
    """Build a vtkPolyData with one sphere surface per input point.

    Useful for visualising particle positions as spherical glyphs.

    Args:
        points (Sequence[Sequence[float]]): Sequence of N 3-D
            coordinates with shape ``(N, 3)``.
        rad (float): Sphere radius, in the length unit of the points.

    Returns:
        vtk.vtkPolyData: Merged polygon dataset containing one
        sphere per point.

    Raises:
        ValueError: If points is not a non-empty sequence, or its
            first coordinate does not have 3 elements (the others
            are not checked).
    """
    if (
        not hasattr(points, "__len__")
        or len(points) == 0
        or len(points[0]) != 3
    ):
        raise ValueError(
            "points must be a non-empty sequence of 3-element coordinates."
        )
    rad = float(rad)
    app_flt = vtk.vtkAppendPolyData()

    for center in points:
        vtp_source = vtk.vtkSphereSource()
        vtp_source.SetCenter(center[0], center[1], center[2])
        vtp_source.SetRadius(rad)
        vtp_source.Update()
        app_flt.AddInputData(vtp_source.GetOutput())

    app_flt.Update()
    return app_flt.GetOutput()


def poly_diam(vtp: vtk.vtkPolyData) -> float:
    """Approximate the diameter of a vtkPolyData mesh.

    The diameter is estimated as twice the maximum vertex distance
    from the centre of mass (:func:`poly_center_mass`): an O(N) upper
    bound of the maximum pairwise vertex distance, which costs O(N²)
    to compute exactly.

    Args:
        vtp (vtk.vtkPolyData): Input polygon dataset.

    Returns:
        float: Approximate diameter; 0 if <= 1 vertex.
    """
    if vtp.GetNumberOfPoints() <= 1:
        return 0
    mx = 0
    ref_p = poly_center_mass(vtp)
    for i in range(0, vtp.GetNumberOfPoints()):
        hold_p = np.asarray(vtp.GetPoint(i))
        hold_mx = points_distance(ref_p, hold_p)
        mx = max(mx, hold_mx)
    return 2.0 * mx


def poly_center_mass(poly: vtk.vtkPolyData) -> np.ndarray:
    """Compute the centre of mass of the points of a vtkPolyData.

    Every point weighs the same, whether or not a cell uses it; the
    area of the cells plays no part.

    Args:
        poly (vtk.vtkPolyData): Input polygon dataset.

    Returns:
        np.ndarray: Centre of mass as a 3-element array; zeros for a
        dataset with no points.
    """
    cm_flt = vtk.vtkCenterOfMass()
    cm_flt.SetInputData(poly)
    cm_flt.Update()
    return np.asarray(cm_flt.GetCenter())


def poly_decimate(poly: vtk.vtkPolyData, dec: float) -> vtk.vtkPolyData:
    """Reduce the polygon count of a vtkPolyData mesh.

    ``vtkDecimatePro`` splits the mesh to reach the target, so the
    output of a closed surface is in general open (at 0.9, in
    several pieces) and :func:`poly_volume` of it is not the volume
    the input enclosed. That volume is therefore taken from the
    input and recorded on the output, as the field-data array
    ``enclosed_volume`` of
    :func:`~polnet.utils.utils.poly_record_volume`, where
    :class:`~polnet.sample.polymers.monomer.Monomer` reads it when it
    is built. An input that already carries a recorded volume passes
    it on as it is, closed or not. Otherwise a closed input
    (:func:`poly_is_closed`) is measured with :func:`poly_volume`, on
    the mesh as it comes in. Otherwise nothing is recorded, and a
    warning is logged unless the input has no cells: a ``Monomer``
    built from that output with no volume given returns
    :func:`poly_volume` of its surface at each read of its ``vol``.

    Args:
        poly (vtk.vtkPolyData): Triangle mesh to reduce; not modified.
        dec (float): Target reduction fraction in [0, 1). For
            example 0.9 reduces the mesh to roughly 10 % of its
            original polygon count.

    Returns:
        vtk.vtkPolyData: Decimated polygon dataset, with the recorded
        volume described above when there is one.
    """
    tr_dec = vtk.vtkDecimatePro()
    tr_dec.SetInputData(poly)
    tr_dec.SetTargetReduction(dec)
    tr_dec.Update()
    out_poly = tr_dec.GetOutput()
    vol = poly_recorded_volume(poly)
    if vol is None and poly_is_closed(poly):
        vol = poly_volume(poly)
    if vol is not None:
        poly_record_volume(out_poly, vol)
    elif poly.GetNumberOfCells() > 0:
        logger.warning(
            "poly_decimate: the surface to decimate is not closed, "
            "so no enclosed volume is recorded on the result; a "
            "volume read from it is that of the decimated mesh."
        )
    return out_poly
