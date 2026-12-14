"""Rotation, quaternion and rigid-transform helpers.

Quaternion arguments are ``(w, x, y, z)``. Contains quaternion
construction and conversion (:func:`gen_rand_unit_quaternion`,
:func:`angle_axis_to_quat`, :func:`quat_to_angle_axis`,
:func:`quat_to_mat`, :func:`rot_to_quat`, :func:`quat_mult`,
:func:`quat_two_vectors`),
ZY'Z'' Euler matrices (:func:`rot_mat_zyz`, :func:`vect_to_zmat`),
vector rotation (:func:`rot_vect_quat`, :func:`vect_rotate`), and
rigid transforms of ``vtkPolyData`` (:func:`poly_rotate_wxyz`,
:func:`poly_translate`, :func:`poly_scale`) and of
volumes (:func:`tomo_rotate`).
"""

import math
import random
from collections.abc import Sequence

import numpy as np
import vtk
from scipy import ndimage as spnd
from scipy.spatial.transform import Rotation as spR

from .utils import (
    poly_record_volume,
    poly_recorded_volume,
    wrap_angle,
)

PI_2 = 2 * np.pi
LOW_VALUE = 0.000001


def vector_module(v: np.ndarray) -> float:
    r"""Compute the Euclidean module (L2 norm) of a vector.

    Args:
        v (np.ndarray): One-dimensional input vector.

    Returns:
        float: The computed module \|v\|.
    """
    return math.sqrt((v * v).sum())


def poly_rotate_wxyz(
    in_vtp: vtk.vtkPolyData, w: float, x: float, y: float, z: float
) -> vtk.vtkPolyData:
    """Apply a rigid rotation to a vtkPolyData from angle-axis input.

    The rotation is about the origin of coordinates.

    Args:
        in_vtp (vtk.vtkPolyData): Input polygon dataset; not modified.
        w (float): Rotation angle in degrees.
        x (float): Rotation axis X component.
        y (float): Rotation axis Y component.
        z (float): Rotation axis Z component.

    Returns:
        vtk.vtkPolyData: The rotated polygon dataset, a new one.
    """
    rot_tf = vtk.vtkTransform()
    rot_tf.RotateWXYZ(w, x, y, z)
    tf_rot = vtk.vtkTransformPolyDataFilter()
    tf_rot.SetInputData(in_vtp)
    tf_rot.SetTransform(rot_tf)
    tf_rot.Update()
    return tf_rot.GetOutput()


def poly_translate(
    in_vtp: vtk.vtkPolyData, t: Sequence[float] | np.ndarray
) -> vtk.vtkPolyData:
    """Apply a rigid translation to a vtkPolyData.

    Args:
        in_vtp (vtk.vtkPolyData): Input polygon dataset; not modified.
        t (Sequence[float] | np.ndarray): Translation vector ``(tx, ty, tz)``.

    Returns:
        vtk.vtkPolyData: The translated polygon dataset, a new one.

    Raises:
        ValueError: If t does not have exactly 3 elements.
    """

    if not hasattr(t, "__len__") or len(t) != 3:
        raise ValueError("Translation vector t must have 3 elements.")

    box_tr = vtk.vtkTransform()
    box_tr.Translate(t[0], t[1], t[2])
    tr_box = vtk.vtkTransformPolyDataFilter()
    tr_box.SetInputData(in_vtp)
    tr_box.SetTransform(box_tr)
    tr_box.Update()
    return tr_box.GetOutput()


def poly_scale(in_vtp: vtk.vtkPolyData, s: float) -> vtk.vtkPolyData:
    """Apply a uniform scaling transformation to a vtkPolyData.

    The scaling is about the origin of coordinates. An enclosed volume
    recorded on the surface
    (:func:`~polnet.utils.utils.poly_record_volume`) is scaled with
    it, by ``|s|**3``.

    Args:
        in_vtp (vtk.vtkPolyData): Input polygon dataset; not modified.
        s (float): Uniform scaling factor applied to all axes.

    Returns:
        vtk.vtkPolyData: The scaled polygon dataset, a new one.
    """
    box_sc = vtk.vtkTransform()
    box_sc.Scale(s, s, s)
    tr_box = vtk.vtkTransformPolyDataFilter()
    tr_box.SetInputData(in_vtp)
    tr_box.SetTransform(box_sc)
    tr_box.Update()
    out_vtp = tr_box.GetOutput()
    vol = poly_recorded_volume(in_vtp)
    if vol is not None:
        poly_record_volume(out_vtp, vol * abs(s) ** 3)
    return out_vtp


def gen_rand_unit_quaternion() -> np.ndarray:
    """Generate a uniformly random unit quaternion on SO(3).

    Uses the Kuffner (2004) method for uniform SO(3) sampling, with
    three draws from the standard-library ``random`` generator.

    Returns:
        np.ndarray: Unit quaternion of shape ``(4,)`` as
        (w, x, y, z) = (cos(θ/2), vx·sin(θ/2), vy·sin(θ/2),
        vz·sin(θ/2)), where (vx, vy, vz) is the rotation axis
        and θ is the angle.

    References:
        Kuffner, J.J. (2004). Effective sampling and distance metrics
        for 3D rigid body path planning. ICRA 2004.
    """
    s = random.random()
    sigma_1, sigma_2 = math.sqrt(1 - s), math.sqrt(s)
    theta_1, theta_2 = PI_2 * random.random(), PI_2 * random.random()
    w = math.cos(theta_2) * sigma_2
    x = math.sin(theta_1) * sigma_1
    y = math.cos(theta_1) * sigma_1
    z = math.sin(theta_2) * sigma_2
    return np.asarray((w, x, y, z))


def quat_to_angle_axis(
    qw: float, qx: float, qy: float, qz: float, deg: bool = True
) -> tuple[float, np.ndarray]:
    """Convert a unit quaternion to angle-axis representation.

    Args:
        qw (float): Quaternion real part w.
        qx (float): Quaternion imaginary part x.
        qy (float): Quaternion imaginary part y.
        qz (float): Quaternion imaginary part z.
        deg (bool): If True (default), the returned angle is in
            degrees; otherwise in radians.

    Returns:
        tuple[float, np.ndarray]: The pair ``(angle, axis)``. The angle
        is ``2 * atan2(|(qx, qy, qz)|, qw)``, from 0 to a full turn: it
        is not wrapped to a signed range. The axis has shape ``(3,)``
        and the norm of the quaternion, so it is unit for a unit
        quaternion. ``(0, zero vector)`` when the imaginary part
        is zero.
    """
    x = np.asarray((qx, qy, qz))
    norm = vector_module(x)
    if norm <= 0:
        return 0, np.asarray((0.0, 0.0, 0.0))
    if deg:
        ang_rad = 2.0 * math.atan2(norm, qw)
        ang = math.degrees(ang_rad)
        return ang, x / math.sin(0.5 * ang_rad)
    ang = 2.0 * math.atan2(norm, qw)
    return ang, x / math.sin(0.5 * ang)


def angle_axis_to_quat(
    ang: float, x: float, y: float, z: float, deg: bool = True
) -> np.ndarray:
    """Convert an angle-axis representation to a unit quaternion.

    Args:
        ang (float): Rotation angle. It is wrapped to half a turn
            either way (:func:`~polnet.utils.utils.wrap_angle`) before
            it is halved, so the ``w`` returned is not negative.
        x (float): Rotation axis X component. The axis need not be
            unit: it is normalised here.
        y (float): Rotation axis Y component.
        z (float): Rotation axis Z component.
        deg (bool): If True (default), ang is in degrees;
            otherwise in radians.

    Returns:
        np.ndarray: Unit quaternion of shape ``(4,)`` as
        (w, x, y, z), float64.
    """
    ax = np.asarray((x, y, z), dtype=float)
    ax /= vector_module(ax)
    hold_ang = 0.5 * wrap_angle(ang, deg=deg)
    if deg:
        hold_ang = math.radians(hold_ang)
    ca, sa = math.cos(hold_ang), math.sin(hold_ang)
    return np.asarray((ca, ax[0] * sa, ax[1] * sa, ax[2] * sa), dtype=float)


def rot_vect_quat(
    v: Sequence[float] | np.ndarray, q: Sequence[float] | np.ndarray
) -> np.ndarray:
    """Rotate a vector by a quaternion using Rodrigues' formula.

    Args:
        v (Sequence[float] | np.ndarray): Input 3-D vector.
        q (Sequence[float] | np.ndarray): Quaternion of shape ``(4,)`` as
            (w, x, y, z). It need not be unit: the angle and the axis
            are taken from it whatever its norm.

    Returns:
        np.ndarray: The vector under the active rotation of ``q``, the
        one :func:`quat_to_mat` gives for the unit quaternion; ``v``
        itself, the same object, when the quaternion's imaginary part
        is zero.
    """

    ang, ax = quat_to_angle_axis(q[0], q[1], q[2], q[3], deg=False)

    k = np.asarray((ax[0], ax[1], ax[2]))
    mod_k = math.sqrt((k * k).sum())
    if mod_k > 0:
        k /= mod_k
        vc = np.asarray(v)

        # Rodrigues formula
        cos_ang, sin_ang = math.cos(ang), math.sin(ang)
        return (
            vc * cos_ang
            + np.cross(k, vc) * sin_ang
            + k * np.dot(k, vc) * (1.0 - cos_ang)
        )
    return v


def quat_to_mat(q: Sequence[float] | np.ndarray) -> np.ndarray:
    """Convert a unit quaternion to a 3x3 rotation matrix.

    Args:
        q (Sequence[float] | np.ndarray): Quaternion of shape ``(4,)`` as
            (w, x, y, z). It is not normalised here: the matrix is a
            rotation only for a unit quaternion.

    Returns:
        np.ndarray: A ``(3, 3)`` rotation matrix that converts a
        point from the local reference frame to the global
        reference frame (the active rotation of ``q``).
    """
    q0, q1, q2, q3 = q[0], q[1], q[2], q[3]

    r00 = 2 * (q0 * q0 + q1 * q1) - 1
    r01 = 2 * (q1 * q2 - q0 * q3)
    r02 = 2 * (q1 * q3 + q0 * q2)

    r10 = 2 * (q1 * q2 + q0 * q3)
    r11 = 2 * (q0 * q0 + q2 * q2) - 1
    r12 = 2 * (q2 * q3 - q0 * q1)

    r20 = 2 * (q1 * q3 - q0 * q2)
    r21 = 2 * (q2 * q3 + q0 * q1)
    r22 = 2 * (q0 * q0 + q3 * q3) - 1

    return np.array([[r00, r01, r02], [r10, r11, r12], [r20, r21, r22]])


def tomo_rotate(
    tomo: np.ndarray,
    q: np.ndarray,
    center: np.ndarray | None = None,
    active: bool = True,
    order: int = 3,
    mode: str = "constant",
    cval: float = 0.0,
    prefilter: bool = True,
) -> np.ndarray:
    """Apply a quaternion-encoded rotation to a 3-D volume.

    Args:
        tomo (np.ndarray): Input 3-D volume.
        q (np.ndarray): Float quaternion of shape ``(4,)`` as
            (w, x, y, z) encoding the rotation; it is normalised
            in place.
        center (np.ndarray | None): Centre of rotation as a
            3-element array, in voxels. None (default) takes
            ``(shape - 1) / 2``, the centre of the voxel grid.
        active (bool): If True (default), the content of the volume
            is turned by ``q`` about the centre (an active rotation);
            otherwise by the inverse rotation (passive).
        order (int): Interpolation spline order for
            scipy.ndimage.affine_transform (default 3).
        mode (str): Border mode for
            scipy.ndimage.affine_transform (default 'constant').
        cval (float): Fill value for mode='constant' (default 0.0).
        prefilter (bool): Pre-filter flag for
            scipy.ndimage.affine_transform (default True).

    Returns:
        np.ndarray: The rotated volume, with the shape and dtype of tomo.

    Raises:
        TypeError: If tomo is not a 3-D numpy array, or q has 4
            elements but is a list, a tuple or an integer array, which
            cannot be normalised in place.
        ValueError: If q does not have 4 elements, or center is given
            and is not a numpy array with 3 elements.
    """

    if not isinstance(tomo, np.ndarray) or tomo.ndim != 3:
        raise TypeError("tomo must be a 3-D numpy array.")
    if not hasattr(q, "__len__") or len(q) != 4:
        raise ValueError("Quaternion q must have 4 elements.")
    if center is None:
        center = 0.5 * (np.asarray(tomo.shape, dtype=np.float32) - 1)
    else:
        if not isinstance(center, np.ndarray) or len(center) != 3:
            raise ValueError("center must be a numpy array with 3 elements.")

    q /= vector_module(q)
    R = quat_to_mat(q)
    if not active:
        R = R.T

    matrix = R.T
    offset = center - matrix @ center
    return spnd.affine_transform(
        tomo,
        matrix,
        offset=offset,
        order=order,
        mode=mode,
        cval=cval,
        prefilter=prefilter,
        output_shape=tomo.shape,
    )


def vect_rotate(
    vect: np.ndarray, q: np.ndarray, active: bool = True
) -> np.ndarray:
    """Apply a quaternion-encoded rotation to a 3-D vector.

    Args:
        vect (np.ndarray): Input vector of shape ``(3,)``.
        q (np.ndarray): Float quaternion of shape ``(4,)`` as
            (w, x, y, z); normalised in place.
        active (bool): If True (default), applies an active
            rotation; otherwise a passive (inverse) rotation.

    Returns:
        np.ndarray: The rotated vector of shape ``(3,)``.

    Raises:
        TypeError: If vect is not a numpy array with 3 elements, or q
            has 4 elements but is a list, a tuple or an integer array,
            which cannot be normalised in place.
        ValueError: If q does not have exactly 4 elements.
    """

    if not isinstance(vect, np.ndarray) or len(vect) != 3:
        raise TypeError("vect must be a numpy array with 3 elements.")
    if not hasattr(q, "__len__") or len(q) != 4:
        raise ValueError("Quaternion q must have 4 elements.")

    q /= vector_module(q)
    R = quat_to_mat(q)
    if not active:
        R = R.T

    return np.matmul(R, vect)


def quat_mult(
    q1: Sequence[float] | np.ndarray, q2: Sequence[float] | np.ndarray
) -> np.ndarray:
    """Compose two rotations given as quaternions, q1 first.

    The result rotates by ``q1`` and then by ``q2``. In the textbook
    Hamilton convention this is the product ``q2 * q1``, not
    ``q1 * q2``: the arguments are in order of application, which is
    the reverse of the order of the factors.

    Args:
        q1 (Sequence[float] | np.ndarray): First quaternion of shape ``(4,)``
            as (w, x, y, z).
        q2 (Sequence[float] | np.ndarray): Second quaternion of shape ``(4,)``
            as (w, x, y, z).

    Returns:
        np.ndarray: Resulting quaternion of shape ``(4,)`` as float64.
        It is not normalised: its norm is the product of the norms.
    """
    w0, x0, y0, z0 = q1
    w1, x1, y1, z1 = q2
    hold_q = np.array(
        [
            -x1 * x0 - y1 * y0 - z1 * z0 + w1 * w0,
            x1 * w0 + y1 * z0 - z1 * y0 + w1 * x0,
            -x1 * z0 + y1 * w0 + z1 * x0 + w1 * y0,
            x1 * y0 - y1 * x0 + z1 * w0 + w1 * z0,
        ],
        dtype=np.float64,
    )
    return hold_q


def quat_two_vectors(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    """Compute the shortest-arc quaternion rotating vector a onto b.

    Half-angle construction on the unit vectors ``u = a / |a|``,
    ``v = b / |b|``: ``w = 1 + dot(u, v)``, ``xyz = cross(u, v)``,
    normalised to a unit quaternion; the antiparallel case
    (``|u + v| < 1e-6``, where that construction is singular) instead
    returns a 180-degree rotation about an arbitrary axis orthogonal
    to ``u``. Under this module's active wxyz convention, the result
    satisfies, to rounding,
    ``quat_to_mat(quat_two_vectors(a, b)) @ u == v``.

    Args:
        a (np.ndarray): Origin 3-D vector; it need not be unit.
        b (np.ndarray): Destination 3-D vector; it need not be unit.

    Returns:
        np.ndarray: Unit quaternion of shape ``(4,)`` as (w, x, y, z)
        encoding the rotation from a to b.
    """
    u, v = a / vector_module(a), b / vector_module(b)
    if vector_module(u + v) < LOW_VALUE:
        ax = ortho_vector(u)
        ax_n = ax / vector_module(ax)
        return np.asarray((0.0, ax_n[0], ax_n[1], ax_n[2]))
    w, ax = 1.0 + np.dot(u, v), np.cross(u, v)
    q = np.asarray((w, ax[0], ax[1], ax[2]))
    return q / vector_module(q)


def ortho_vector(v: Sequence[float] | np.ndarray) -> np.ndarray:
    """Return any vector orthogonal to the input.

    Cross-multiplies v with the most orthogonal standard basis
    vector to avoid numerical degeneracy. Every comparison is on
    the magnitude of the components, so the sign of v plays no role
    in the choice. For a v along a coordinate axis (its other two
    components below 1e-6 in magnitude, the zero vector included) a
    basis vector is returned as it is.

    Args:
        v (Sequence[float] | np.ndarray): Input 3-D vector.

    Returns:
        np.ndarray: A vector perpendicular to v (not
        necessarily unit-length).
    """
    v_abs = np.abs(v)
    # Handle input is a basis
    if (v_abs[0] < LOW_VALUE) and (v_abs[1] < LOW_VALUE):
        return np.asarray((1.0, 0.0, 0.0))
    if (v_abs[0] < LOW_VALUE) and (v_abs[2] < LOW_VALUE):
        return np.asarray((1.0, 0.0, 0.0))
    if (v_abs[1] < LOW_VALUE) and (v_abs[2] < LOW_VALUE):
        return np.asarray((0.0, 1.0, 0.0))
    # Search for the most orthogonal basis vector
    if v_abs[0] < v_abs[1]:
        if v_abs[0] < v_abs[2]:
            other = np.asarray((1.0, 0.0, 0.0))
        else:
            other = np.asarray((0.0, 0.0, 1.0))
    else:
        if v_abs[1] < v_abs[2]:
            other = np.asarray((0.0, 1.0, 0.0))
        else:
            other = np.asarray((0.0, 0.0, 1.0))
    return np.cross(v, other)


def vect_to_zmat(v_in: np.ndarray, mode: str = "active") -> np.matrix:
    """Compute the rotation matrix between the Z-axis and a vector.

    With ``n = v_in / |v_in|`` and ``z = (0, 0, 1)``, the default mode
    returns the matrix ``M`` that takes the vector onto the Z-axis,
    ``M @ n = z``, and ``"passive"`` its transpose, which takes the
    Z-axis onto the vector, ``M.T @ z = n``; both to float32 rounding.
    Angles are computed in the extrinsic ZYZ system and converted
    to the Relion intrinsic ZY'Z'' convention (:func:`rot_mat_zyz`).

    Args:
        v_in (np.ndarray): Target 3-D vector; it need not be unit.
        mode (str): ``"passive"`` returns the transpose; any other
            value is taken as ``"active"`` (default).

    Returns:
        np.matrix: A ``(3, 3)`` rotation matrix (float32).
    """

    n = v_in / vector_module(v_in)

    # Computing angles in Extrinsic ZYZ system
    alpha = np.arccos(n[2])
    beta = np.arctan2(n[1], n[0])

    # Transform to Relion system (intrinsic ZY'Z'' where rho is free)
    rot, tilt, psi = (
        0.0,
        wrap_angle(math.degrees(alpha), deg=True),
        wrap_angle(180.0 - math.degrees(beta), deg=True),
    )

    M = rot_mat_zyz(rot, tilt, psi, deg=True)

    if mode == "passive":
        M = M.T

    return M


def rot_mat_zyz(
    rot: float, tilt: float, psi: float, deg: bool = True
) -> np.matrix:
    """Build a rotation matrix from ZY'Z'' Euler angles.

    The matrix is ``Rz(rot) @ Ry(tilt) @ Rz(psi)``, the active rotation
    of the intrinsic sequence: to float32 rounding, the one
    ``scipy.spatial.transform.Rotation.from_euler("ZYZ", ...)`` gives
    for the same three angles. Compatible with Relion and XMIPP
    conventions. Translated from the Relion C++ source (euler.cpp).

    Args:
        rot (float): First Euler angle Z.
        tilt (float): Second Euler angle Y'.
        psi (float): Third Euler angle Z''.
        deg (bool): If True (default), angles are in degrees;
            otherwise in radians.

    Returns:
        np.matrix: A ``(3, 3)`` rotation matrix (float32).
    """

    # XMIPP doc
    if deg:
        rot, tilt, psi = (
            math.radians(rot),
            math.radians(tilt),
            math.radians(psi),
        )
    mt = np.zeros(shape=(3, 3), dtype=np.float32)
    ca, sa = math.cos(rot), math.sin(rot)
    cb, sb = math.cos(tilt), math.sin(tilt)
    cg, sg = math.cos(psi), math.sin(psi)
    cc, cs = cb * ca, cb * sa
    sc, ss = sb * ca, sb * sa

    # XMIPP doc inverted
    mt[0][0] = cg * cc - sg * sa
    mt[1][0] = cg * cs + sg * ca
    mt[2][0] = -cg * sb
    mt[0][1] = -sg * cc - cg * sa
    mt[1][1] = -sg * cs + cg * ca
    mt[2][1] = sg * sb
    mt[0][2] = sc
    mt[1][2] = ss
    mt[2][2] = cb

    return np.asmatrix(mt)


def rot_to_quat(rot: np.ndarray | np.matrix) -> np.ndarray:
    """Convert a rotation matrix to a unit quaternion.

    Args:
        rot (np.ndarray | np.matrix): A ``(3, 3)`` rotation matrix.

    Returns:
        np.ndarray: Unit quaternion of shape ``(4,)`` as (w, x, y, z),
        float64. Of the two quaternions of a rotation it is the one
        scipy returns: ``w`` can be negative.
    """
    r = spR.from_matrix(rot)
    hold_q = r.as_quat()
    return np.asarray(
        (hold_q[3], hold_q[0], hold_q[1], hold_q[2]), dtype=float
    )
