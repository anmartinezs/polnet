"""General numeric, volume and VTK helpers.

Contains isosurface extraction and ``vtkPolyData`` filtering
(:func:`iso_surface`, :func:`poly_filter_triangles`,
:func:`poly_threshold`, :func:`point_to_poly`), the enclosed
volume a surface carries as field data
(:func:`poly_record_volume`, :func:`poly_recorded_volume`,
:func:`poly_forget_volume`), sub-volume
insertion (:func:`insert_svol_tomo`), volume helpers
(:func:`lin_map`, :func:`vol_cube`, :func:`numpy_to_vti`), point
interpolation (:func:`trilin_interp`, :func:`nn_iterp`), random
draws (:func:`gen_uni_s2_sample`, :func:`gen_bounded_exp`), angle
wrapping (:func:`wrap_angle`) and file-system helpers
(:func:`git_sha`, :func:`clean_dir`).
"""

import errno
import math
import os
import shutil
import stat
import subprocess
from collections.abc import Sequence

import numpy as np
import vtk
from vtkmodules.util import numpy_support

from ..logging_conf import _LOGGER as logger

PI_2 = 2 * np.pi
VTK_RAY_TOLERANCE = 0.000001
# Field-data array (one value) with the volume a surface encloses,
# kept when the mesh itself no longer gives it: poly_decimate opens
# the closed surface it reduces.
ENCLOSED_VOL_FIELD_STR = "enclosed_volume"
# Attribute of the surface's Python object that caches the read of
# that array, as (modification time of the surface, value).
_ENCLOSED_VOL_CACHE = "_polnet_enclosed_volume"


def git_sha(package_dir: str | os.PathLike) -> str:
    """Return the current git commit SHA, or "unknown" on failure.

    Args:
        package_dir (str | os.PathLike): Directory to run
            ``git rev-parse HEAD`` from.

    Returns:
        str: The current commit SHA, or "unknown" if it cannot be
        determined (e.g. not a git checkout, or a folder that does
        not exist).
    """
    try:
        result = subprocess.run(
            ["git", "rev-parse", "HEAD"],
            cwd=package_dir,
            capture_output=True,
            text=True,
            check=True,
        )
        return result.stdout.strip()
    except (subprocess.CalledProcessError, OSError):
        return "unknown"


def gen_uni_s2_sample(
    center: Sequence[float] | np.ndarray, rad: float
) -> np.ndarray:
    """Generate a coordinate drawn uniformly from a sphere surface.

    The direction is a normalised draw of three standard normals from
    the NumPy global generator (``np.random``).

    Args:
        center (Sequence[float] | np.ndarray): Sphere centre as a
            3-element vector.
        rad (float): Sphere radius.

    Returns:
        np.ndarray: A 3-D coordinate on the sphere surface.
    """
    X = np.random.randn(1, 3)[0]
    norm = rad / np.linalg.norm(X)
    X *= norm
    return X + center


def points_distance(a: np.ndarray, b: np.ndarray) -> float:
    """Compute the Euclidean distance between two points.

    Args:
        a (np.ndarray): First point as a 3-element array.
        b (np.ndarray): Second point as a 3-element array.

    Returns:
        float: The Euclidean distance d(a, b).
    """
    hold = b - a
    return math.sqrt((hold * hold).sum())


def iso_surface(
    tomo: np.ndarray,
    th: float,
    flp: int | None = None,
    closed: bool = False,
    normals: str | None = None,
) -> vtk.vtkPolyData:
    """Extract an isosurface from a 3-D volume via Marching Cubes.

    Args:
        tomo (np.ndarray): Input 3-D volume. The surface comes out in
            its voxel coordinates, X along axis 0.
        th (float): Isovalue threshold.
        flp (int | None): Axis along which the volume is flipped
            before extraction (0, 1, or 2). None (default) flips
            nothing, and neither does a value below 0 or above 3.
        closed (bool): Must be False (default). The surface is the
            one marching cubes extracts, open wherever the
            isosurface reaches the edge of the volume; closing it
            there is not implemented.
        normals (str | None): Orientation ``vtkPolyDataNormals`` gives
            the normals: 'inwards', or outwards for 'outwards' and
            any other value that is not None. None (default) keeps
            the normals of marching cubes, which point towards the
            lower values of the volume.

    Returns:
        vtk.vtkPolyData: A triangle-only polygon dataset; an empty one
        if the volume does not cross ``th``.

    Raises:
        NotImplementedError: If closed is true.
        TypeError: If tomo is not a numpy array.
        ValueError: If tomo is not 3-D.
    """

    if closed:
        raise NotImplementedError(
            "iso_surface(closed=True) is not implemented: the surface "
            "is left open where the isosurface reaches the edge of the "
            "volume. Call it with closed=False."
        )

    march = vtk.vtkMarchingCubes()
    tomo_vtk = numpy_to_vti(tomo)

    if flp is not None:
        flp_i = int(flp)
        if 0 <= flp_i <= 3:
            fliper = vtk.vtkImageFlip()
            fliper.SetFilteredAxis(flp_i)
            fliper.SetInputData(tomo_vtk)
            fliper.Update()
            tomo_vtk = fliper.GetOutput()

    march.SetInputData(tomo_vtk)
    march.SetValue(0, th)
    march.Update()
    hold_poly = march.GetOutput()

    hold_poly = poly_filter_triangles(hold_poly)

    if normals is not None:
        orienter = vtk.vtkPolyDataNormals()
        orienter.SetInputData(hold_poly)
        orienter.AutoOrientNormalsOn()
        if normals == "inwards":
            orienter.FlipNormalsOn()
        orienter.Update()
        hold_poly = orienter.GetOutput()

    return hold_poly


def poly_record_volume(poly: vtk.vtkPolyData, vol: float) -> None:
    """Record on a surface the volume it encloses.

    The value is stored as the one-value field-data array
    ``ENCLOSED_VOL_FIELD_STR`` (``"enclosed_volume"``, a
    ``vtkDoubleArray``), replacing a previous one. ``DeepCopy`` and
    ``vtkTransformPolyDataFilter`` pass field data on, so the value
    follows the surface through rotations and translations;
    :func:`~polnet.utils.affine.poly_scale` rescales it, and
    :func:`~polnet.utils.poly.merge_polys` keeps that of its first
    input only.

    Args:
        poly (vtk.vtkPolyData): Surface to annotate, in place.
        vol (float): Enclosed volume, in the cubed length unit of
            the surface's coordinates.
    """
    array = vtk.vtkDoubleArray()
    array.SetName(ENCLOSED_VOL_FIELD_STR)
    array.SetNumberOfTuples(1)
    array.SetValue(0, float(vol))
    poly.GetFieldData().AddArray(array)
    setattr(poly, _ENCLOSED_VOL_CACHE, (poly.GetMTime(), float(vol)))


def poly_recorded_volume(poly: vtk.vtkPolyData) -> float | None:
    """Return the enclosed volume recorded on a surface.

    The answer is cached on the Python object of the surface and
    reused while the surface is not modified (its ``GetMTime``):
    a monomer is built from its template's surface for every
    placement attempt, and reaching the array through VTK each time
    costs far more than the lookup itself in a scene with many
    surfaces alive (about 150 microseconds a read with the 4 000
    units of a microtubule scene, 20 % of its build).

    Args:
        poly (vtk.vtkPolyData): Surface to read.

    Returns:
        float | None: The value :func:`poly_record_volume` stored, in
        the cubed length unit of the surface's coordinates; None
        if the surface carries none.
    """
    mtime = poly.GetMTime()
    cached = getattr(poly, _ENCLOSED_VOL_CACHE, None)
    if cached is not None and cached[0] == mtime:
        return cached[1]
    array = poly.GetFieldData().GetArray(ENCLOSED_VOL_FIELD_STR)
    if array is None or array.GetNumberOfTuples() < 1:
        vol = None
    else:
        vol = float(array.GetValue(0))
    setattr(poly, _ENCLOSED_VOL_CACHE, (mtime, vol))
    return vol


def poly_forget_volume(poly: vtk.vtkPolyData) -> None:
    """Remove from a surface the enclosed volume recorded on it.

    For a surface that is about to be written: the value describes
    one monomer, not the merge of many. A surface with no recorded
    volume is left as it is.

    Args:
        poly (vtk.vtkPolyData): Surface to clear, in place.
    """
    poly.GetFieldData().RemoveArray(ENCLOSED_VOL_FIELD_STR)


def poly_filter_triangles(poly: vtk.vtkPolyData) -> vtk.vtkPolyData:
    """Filter a vtkPolyData to retain only triangle cells.

    Polygons are split into triangles (``vtkTriangleFilter``); vertex
    and line cells are dropped.

    Args:
        poly (vtk.vtkPolyData): Input polygon dataset; not modified.

    Returns:
        vtk.vtkPolyData: A new dataset containing only triangles.
    """
    cut_tr = vtk.vtkTriangleFilter()
    cut_tr.SetInputData(poly)
    cut_tr.PassVertsOff()
    cut_tr.PassLinesOff()
    cut_tr.Update()
    return cut_tr.GetOutput()


def numpy_to_vti(
    array: np.ndarray, spacing: Sequence[float] | None = None
) -> vtk.vtkImageData:
    """Convert a 3-D numpy array to a vtkImageData object.

    Args:
        array (np.ndarray): Input 3-D array. ``array[i, j, k]`` becomes
            the scalar of point ``(i, j, k)``, copied as float32.
        spacing (Sequence[float] | None): Voxel spacing for each axis
            (default ``[1, 1, 1]``).

    Returns:
        vtk.vtkImageData: The resulting VTK image object.

    Raises:
        TypeError: If array is not a numpy array.
        ValueError: If array is not 3-D.
    """
    if spacing is None:
        spacing = [1, 1, 1]
    if not isinstance(array, np.ndarray):
        raise TypeError("Input array must be a 3-D numpy array.")

    array_1d = numpy_support.numpy_to_vtk(
        num_array=np.reshape(array, -1, order="F"),
        deep=True,
        array_type=vtk.VTK_FLOAT,
    )

    nx, ny, nz = array.shape
    image = vtk.vtkImageData()
    image.SetSpacing(spacing)
    image.SetDimensions(nx, ny, nz)
    image.AllocateScalars(vtk.VTK_FLOAT, 1)
    image.GetPointData().SetScalars(array_1d)

    return image


def insert_svol_tomo(
    svol: np.ndarray,
    tomo: np.ndarray,
    sub_pt: Sequence[float] | np.ndarray,
    merge: str = "max",
) -> None:
    """Stamp a sub-volume into a target tomogram at a given centre.

    Along an axis where ``svol`` has ``n`` voxels, the block written
    is ``2 * (n // 2)`` voxels long and starts at
    ``round(c) - n // 2``, ``c`` being the centre coordinate: voxel
    ``n // 2`` of ``svol`` lands on the rounded centre, and for an odd
    ``n`` the last plane of ``svol`` is left out (a side of one voxel
    stamps nothing). Voxels that fall outside the tomogram bounds are
    silently clipped, and the last plane of the tomogram along every
    axis (index ``shape - 1``) is never written.

    Args:
        svol (np.ndarray): Input 3-D sub-volume to stamp.
        tomo (np.ndarray): Target 3-D tomogram, modified in place.
        sub_pt (Sequence[float] | np.ndarray): Centre voxel of the insertion
            point (x, y, z); each coordinate is rounded with Python's ``round``
            (halves go to the even integer).
        merge (str): Blending strategy: 'max' (default), 'min',
            'sum', 'insert', or 'and'. With any other value nothing
            is written.
    """

    sub_shape = svol.shape
    nx, ny, nz = sub_shape[0], sub_shape[1], sub_shape[2]
    mx, my, mz = tomo.shape[0], tomo.shape[1], tomo.shape[2]
    mx1, my1, mz1 = mx - 1, my - 1, mz - 1
    hl_x, hl_y, hl_z = int(nx * 0.5), int(ny * 0.5), int(nz * 0.5)
    x, y, z = (
        int(round(sub_pt[0])),
        int(round(sub_pt[1])),
        int(round(sub_pt[2])),
    )

    # Compute bounding restriction
    off_l_x, off_l_y, off_l_z = x - hl_x, y - hl_y, z - hl_z
    off_h_x, off_h_y, off_h_z = x + hl_x, y + hl_y, z + hl_z
    dif_l_x, dif_l_y, dif_l_z = 0, 0, 0
    dif_h_x, dif_h_y, dif_h_z = nx, ny, nz
    if off_l_x < 0:
        dif_l_x = abs(off_l_x)
        off_l_x = 0
    if off_l_y < 0:
        dif_l_y = abs(off_l_y)
        off_l_y = 0
    if off_l_z < 0:
        dif_l_z = abs(off_l_z)
        off_l_z = 0
    if off_h_x >= mx:
        dif_h_x = nx - off_h_x + mx1
        off_h_x = mx1
    if off_h_y >= my:
        dif_h_y = ny - off_h_y + my1
        off_h_y = my1
    if off_h_z >= mz:
        dif_h_z = nz - off_h_z + mz1
        off_h_z = mz1
    off_h_x = max(off_h_x, off_l_x)
    off_h_y = max(off_h_y, off_l_y)
    off_h_z = max(off_h_z, off_l_z)
    dif_h_x = max(dif_h_x, dif_l_x)
    dif_h_y = max(dif_h_y, dif_l_y)
    dif_h_z = max(dif_h_z, dif_l_z)
    sz_svol = [dif_h_x - dif_l_x, dif_h_y - dif_l_y, dif_h_z - dif_l_z]
    sz_off = [off_h_x - off_l_x, off_h_y - off_l_y, off_h_z - off_l_z]
    if (sz_svol[0] > sz_off[0]) and (sz_svol[0] > 1):
        dif_h_x -= 1
    if (sz_svol[1] > sz_off[1]) and (sz_svol[1] > 1):
        dif_h_y -= 1
    if (sz_svol[2] > sz_off[2]) and (sz_svol[2] > 1):
        dif_h_z -= 1

    # Modify the input tomogram
    if merge == "insert":
        tomo[off_l_x:off_h_x, off_l_y:off_h_y, off_l_z:off_h_z] = svol[
            dif_l_x:dif_h_x, dif_l_y:dif_h_y, dif_l_z:dif_h_z
        ]
    elif merge == "sum":
        tomo[off_l_x:off_h_x, off_l_y:off_h_y, off_l_z:off_h_z] += svol[
            dif_l_x:dif_h_x, dif_l_y:dif_h_y, dif_l_z:dif_h_z
        ]
    elif merge == "min":
        tomo[off_l_x:off_h_x, off_l_y:off_h_y, off_l_z:off_h_z] = np.minimum(
            svol[dif_l_x:dif_h_x, dif_l_y:dif_h_y, dif_l_z:dif_h_z],
            tomo[off_l_x:off_h_x, off_l_y:off_h_y, off_l_z:off_h_z],
        )
    elif merge == "max":
        tomo[off_l_x:off_h_x, off_l_y:off_h_y, off_l_z:off_h_z] = np.maximum(
            svol[dif_l_x:dif_h_x, dif_l_y:dif_h_y, dif_l_z:dif_h_z],
            tomo[off_l_x:off_h_x, off_l_y:off_h_y, off_l_z:off_h_z],
        )
    elif merge == "and":
        tomo[off_l_x:off_h_x, off_l_y:off_h_y, off_l_z:off_h_z] = (
            np.logical_and(
                svol[dif_l_x:dif_h_x, dif_l_y:dif_h_y, dif_l_z:dif_h_z],
                tomo[off_l_x:off_h_x, off_l_y:off_h_y, off_l_z:off_h_z],
            )
        )


def lin_map(array: np.ndarray, lb: float = 0, ub: float = 1) -> np.ndarray:
    """Linearly rescales an array to the range [lb, ub].

    Args:
        array (np.ndarray): Input array to remap.
        lb (float): Value the minimum of array goes to (default 0).
        ub (float): Value the maximum of array goes to (default 1).

    Returns:
        np.ndarray: A new array in which the minimum of array is lb
        and its maximum ub, to rounding: a value can fall outside
        [lb, ub] by a rounding error. For an array whose values are
        all equal, array itself (the same object, not rescaled).

    Raises:
        ValueError: If array is empty.
    """
    a = np.max(array)
    i = np.min(array)
    den = a - i
    if den == 0:
        return array
    m = (ub - lb) / den
    c = ub - m * a
    return m * array + c


def wrap_angle(
    ang: float | np.ndarray, deg: bool = True
) -> float | np.ndarray:
    """Wrap an angle to the range (-180, 180] or (-pi, pi].

    Args:
        ang (float | np.ndarray): Input angle, or an array
            of angles.
        deg (bool): If True (default), ang is in degrees;
            otherwise in radians.

    Returns:
        float | np.ndarray: Wrapped angle(s) in the same units
        as the input.
    """
    if deg:
        phase = ((-ang + 180.0) % (2.0 * 180.0) - 180.0) * -1.0
    else:
        phase = ((-ang + np.pi) % (2.0 * np.pi) - np.pi) * -1.0
    return phase


def point_to_poly(
    point: Sequence[float] | np.ndarray,
    normal: Sequence[float] | None = None,
    n_name: str = "n_normal",
) -> vtk.vtkPolyData:
    """Convert a single 3-D point into a one-vertex vtkPolyData.

    Args:
        point (Sequence[float] | np.ndarray): Point coordinates as a
            3-element vector.
        normal (Sequence[float] | None): 3-tuple with the surface
            normal, stored as a point-data array (it is not made the
            active normals). None (default) stores nothing.
        n_name (str): Name for the normal array
            (default 'n_normal').

    Returns:
        vtk.vtkPolyData: A vtkPolyData containing a single vertex.
    """
    poly = vtk.vtkPolyData()
    p_points = vtk.vtkPoints()
    p_cells = vtk.vtkCellArray()
    p_points.InsertNextPoint(point)
    p_cells.InsertNextCell(1)
    p_cells.InsertCellPoint(0)
    poly.SetPoints(p_points)
    poly.SetVerts(p_cells)
    if normal is not None:
        p_norm = vtk.vtkFloatArray()
        p_norm.SetName(n_name)
        p_norm.SetNumberOfComponents(3)
        p_norm.InsertTuple(0, normal)
        poly.GetPointData().AddArray(p_norm)
    return poly


def trilin_interp(x: float, y: float, z: float, tomogram: np.ndarray) -> float:
    """Trilinear interpolation of a scalar field at a sub-voxel point.

    Args:
        x (float): X coordinate, in voxels along axis 0.
        y (float): Y coordinate, in voxels along axis 1.
        z (float): Z coordinate, in voxels along axis 2.
        tomogram (np.ndarray): Input 3-D scalar field.

    Returns:
        float: Interpolated value at (x, y, z).

    Raises:
        TypeError: If tomogram is not a 3-D numpy array.
        ValueError: If a coordinate is outside ``[0, n - 1]``, ``n``
            being the length of its axis, or is NaN.
    """

    if not isinstance(tomogram, np.ndarray) or tomogram.ndim != 3:
        raise TypeError("tomogram must be a 3-D numpy array.")
    xc = int(math.ceil(x))
    yc = int(math.ceil(y))
    zc = int(math.ceil(z))
    xf = int(math.floor(x))
    yf = int(math.floor(y))
    zf = int(math.floor(z))
    if (
        xc >= tomogram.shape[0]
        or yc >= tomogram.shape[1]
        or zc >= tomogram.shape[2]
        or xf < 0
        or yf < 0
        or zf < 0
    ):
        raise ValueError("Coordinates are out of tomogram bounds.")

    v000 = float(tomogram[xf, yf, zf])
    v100 = float(tomogram[xc, yf, zf])
    v010 = float(tomogram[xf, yc, zf])
    v001 = float(tomogram[xf, yf, zc])
    v101 = float(tomogram[xc, yf, zc])
    v011 = float(tomogram[xf, yc, zc])
    v110 = float(tomogram[xc, yc, zf])
    v111 = float(tomogram[xc, yc, zc])

    xn = x - xf
    yn = y - yf
    zn = z - zf
    x1 = 1 - xn
    y1 = 1 - yn
    z1 = 1 - zn

    return (
        (v000 * x1 * y1 * z1)
        + (v100 * xn * y1 * z1)
        + (v010 * x1 * yn * z1)
        + (v001 * x1 * y1 * zn)
        + (v101 * xn * y1 * zn)
        + (v011 * x1 * yn * zn)
        + (v110 * xn * yn * z1)
        + (v111 * xn * yn * zn)
    )


def nn_iterp(x: float, y: float, z: float, tomogram: np.ndarray) -> np.generic:
    """Nearest-neighbour interpolation of a scalar field at a point.

    Args:
        x (float): X coordinate, in voxels along axis 0.
        y (float): Y coordinate, in voxels along axis 1.
        z (float): Z coordinate, in voxels along axis 2.
        tomogram (np.ndarray): Input 3-D scalar field.

    Returns:
        np.generic: The value of the voxel nearest to (x, y, z), a
        NumPy scalar of the dtype of tomogram. A coordinate half way
        between two voxels goes to the lower one.

    Raises:
        TypeError: If tomogram is not a 3-D numpy array.
        ValueError: If a coordinate is outside ``[0, n - 1]``, ``n``
            being the length of its axis, or is NaN.
    """

    if not isinstance(tomogram, np.ndarray) or tomogram.ndim != 3:
        raise TypeError("tomogram must be a 3-D numpy array.")
    xc = int(math.ceil(x))
    yc = int(math.ceil(y))
    zc = int(math.ceil(z))
    xf = int(math.floor(x))
    yf = int(math.floor(y))
    zf = int(math.floor(z))
    if (
        xc >= tomogram.shape[0]
        or yc >= tomogram.shape[1]
        or zc >= tomogram.shape[2]
        or xf < 0
        or yf < 0
        or zf < 0
    ):
        raise ValueError("Coordinates are out of tomogram bounds.")

    point = np.asarray((x, y, z))
    X, Y, Z = np.meshgrid(
        range(xf, xc + 1), range(yf, yc + 1), range(zf, zc + 1), indexing="ij"
    )
    X, Y, Z = X.flatten(), Y.flatten(), Z.flatten()
    min_point = np.asarray((X[0], Y[0], Z[0]))
    hold = point - min_point
    min_dist = np.sqrt((hold * hold).sum())
    for i in range(1, len(X)):
        hold_point = np.asarray((X[i], Y[i], Z[i]))
        hold = point - hold_point
        hold_dist = np.sqrt((hold * hold).sum())
        if hold_dist < min_dist:
            min_point = hold_point
            min_dist = hold_dist

    return tomogram[min_point[0], min_point[1], min_point[2]]


def poly_threshold(
    poly: vtk.vtkPolyData,
    p_name: str,
    mode: str = "points",
    low_th: float | None = None,
    hi_th: float | None = None,
) -> vtk.vtkPolyData:
    """Threshold a vtkPolyData by the values of a named property.

    Cells are kept or dropped whole. With a point property, a cell is
    kept when at least one of its points has a value in
    ``[low_th, hi_th]``, bounds included.

    Args:
        poly (vtk.vtkPolyData): Input polygon dataset; not modified.
        p_name (str): Name of the scalar property to threshold on.
        mode (str): Whether the property belongs to 'points'
            (default) or 'cells'.
        low_th (float | None): Lower threshold bound. None (default)
            takes the property minimum.
        hi_th (float | None): Upper threshold bound. None (default)
            takes the property maximum.

    Returns:
        vtk.vtkPolyData: Thresholded polygon dataset.

    Raises:
        ValueError: If mode is invalid, or p_name is not an array
            of the point data of poly (of its cell data, when mode
            is 'cells').
    """

    prop = None
    if mode not in ("points", "cells"):
        raise ValueError("mode must be 'points' or 'cells'.")
    if mode == "points":
        n_arrays = poly.GetPointData().GetNumberOfArrays()
        for i in range(n_arrays):
            if p_name == poly.GetPointData().GetArrayName(i):
                prop = poly.GetPointData().GetArray(p_name)
                break
    else:
        n_arrays = poly.GetCellData().GetNumberOfArrays()
        for i in range(n_arrays):
            if p_name == poly.GetCellData().GetArrayName(i):
                prop = poly.GetCellData().GetArray(p_name)
                break
    if prop is None:
        raise ValueError(f"Property '{p_name}' not found in poly.")
    rg_low, rg_hi = None, None
    if (low_th is None) or (hi_th is None):
        rg_low, rg_hi = prop.GetRange()
    if low_th is None:
        low_th = rg_low
    if hi_th is None:
        hi_th = rg_hi

    th_flt = vtk.vtkThreshold()
    th_flt.SetInputData(poly)
    if mode == "cells":
        th_flt.SetInputArrayToProcess(
            0, 0, 0, vtk.vtkDataObject.FIELD_ASSOCIATION_CELLS, p_name
        )
    else:
        th_flt.SetInputArrayToProcess(
            0, 0, 0, vtk.vtkDataObject.FIELD_ASSOCIATION_POINTS, p_name
        )
    th_flt.SetLowerThreshold(low_th)
    th_flt.SetUpperThreshold(hi_th)
    th_flt.AllScalarsOff()
    th_flt.Update()

    surf_flt = vtk.vtkDataSetSurfaceFilter()
    surf_flt.SetInputData(th_flt.GetOutput())
    surf_flt.Update()

    return surf_flt.GetOutput()


def clean_dir(dir_path: str | os.PathLike[str]) -> None:
    """Remove the contents of a directory while preserving it.

    Files are unlinked and sub-directories removed with what they
    hold. An entry whose removal fails as busy (``EBUSY``) is left in
    place; after any other failure the entry is given the mode
    ``S_IWRITE`` and removed with ``os.remove``. A symbolic link to a
    directory goes that way: the link is removed and the mode of the
    directory it points to is changed. A path that is not an existing
    directory is ignored.

    Args:
        dir_path (str | os.PathLike[str]): Path to the directory to clean.

    Raises:
        OSError: If that second attempt fails too, as it does for a
            sub-directory that is not a link: ``os.remove`` does not
            remove directories.
    """
    for root, dirs, files in os.walk(dir_path):
        for f in files:
            f_name = os.path.join(root, f)
            try:
                os.unlink(f_name)
            except OSError as err:
                logger.debug("Error deleting file %s: %s", f_name, err)
                if err.errno != errno.EBUSY:
                    os.chmod(f_name, stat.S_IWRITE)
                    os.remove(f_name)
        for d in dirs:
            d_name = os.path.join(root, d)
            try:
                shutil.rmtree(d_name)
            except OSError as err:
                logger.debug("Error deleting directory %s: %s", d_name, err)
                if err.errno != errno.EBUSY:
                    os.chmod(d_name, stat.S_IWRITE)
                    os.remove(d_name)


def vol_cube(vol: np.ndarray, off: int = 0) -> np.ndarray:
    """Embed a 3-D volume in a cubic array padded to its max side.

    The shorter axes are centred in the cube, an odd voxel left over
    going to the high side.

    Args:
        vol (np.ndarray): Input 3-D array; not modified.
        off (int): Extra side length, voxels (default 0); the
            cube starts at index ``off // 2`` of the output.

    Returns:
        np.ndarray: A new cubic array of side ``max(vol.shape) + off``
        and of the dtype of vol, zero outside it.

    Raises:
        TypeError: If vol is not a 3-D numpy array.
        ValueError: If off is negative.
    """
    if not isinstance(vol, np.ndarray) or vol.ndim != 3:
        raise TypeError("vol must be a 3-D numpy array.")
    if off < 0:
        raise ValueError("off must be >= 0.")
    dim_max = np.argmax(vol.shape)
    cube_dim = vol.shape[dim_max]
    out_vol = np.zeros(shape=(cube_dim, cube_dim, cube_dim), dtype=vol.dtype)
    if dim_max == 0:
        off_ly, off_lz = (cube_dim - vol.shape[1]) // 2, (
            cube_dim - vol.shape[2]
        ) // 2
        off_hy, off_hz = off_ly + vol.shape[1], off_lz + vol.shape[2]
        out_vol[:, off_ly:off_hy, off_lz:off_hz] = vol
    elif dim_max == 1:
        off_lx, off_lz = (cube_dim - vol.shape[0]) // 2, (
            cube_dim - vol.shape[2]
        ) // 2
        off_hx, off_hz = off_lx + vol.shape[0], off_lz + vol.shape[2]
        out_vol[off_lx:off_hx, :, off_lz:off_hz] = vol
    else:
        off_lx, off_ly = (cube_dim - vol.shape[0]) // 2, (
            cube_dim - vol.shape[1]
        ) // 2
        off_hx, off_hy = off_lx + vol.shape[0], off_ly + vol.shape[1]
        out_vol[off_lx:off_hx, off_ly:off_hy, :] = vol
    if off > 0:
        off_2 = off // 2
        off_vol = np.zeros(
            shape=(cube_dim + off, cube_dim + off, cube_dim + off),
            dtype=vol.dtype,
        )
        off_vol[
            off_2 : off_2 + cube_dim,
            off_2 : off_2 + cube_dim,
            off_2 : off_2 + cube_dim,
        ] = out_vol
        out_vol = off_vol
    return out_vol


MAX_TRIES_EXP = int(1e6)


def gen_bounded_exp(mean: float, lb: float, ub: float) -> float:
    """Draw a random number from a bounded exponential distribution.

    Draws from the NumPy global generator (``np.random``) are repeated
    until one falls within the bounds.

    Args:
        mean (float): Mean of the underlying exponential
            distribution (1/lambda).
        lb (float): Lower bound for acceptance, included.
        ub (float): Upper bound for acceptance, included.

    Returns:
        float: A sampled value in [lb, ub].

    Raises:
        RuntimeError: If none of the first
            ``MAX_TRIES_EXP - 1`` draws falls in [lb, ub]
            (``MAX_TRIES_EXP`` is 10**6). One more draw is then made,
            and it is not accepted whatever its value.
    """
    hold = np.random.exponential(scale=mean)
    count = 1
    while ((hold < lb) or (hold > ub)) and (count < MAX_TRIES_EXP):
        hold = np.random.exponential(scale=mean)
        count += 1
    if count >= MAX_TRIES_EXP:
        raise RuntimeError(
            f"the exponential of mean {mean} has no accepted draw in "
            f"[{lb}, {ub}] after {MAX_TRIES_EXP} draws"
        )
    return hold
