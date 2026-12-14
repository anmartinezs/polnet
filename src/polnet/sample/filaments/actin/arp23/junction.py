"""Arp2/3 branch-junction pose assembly, pure.

Contains the mother subunit's canonical world frame S
(:func:`mother_frame`), and the closed-form composition that places
the Arp2/3 complex and the daughter's seed from an assembly tilt
(:func:`assemble_junction`, returning a :class:`JunctionPose`).
The tilt is not drawn here: the caller passes ``tilt_deg`` and
``tilt_phi`` already sampled, so this module is deterministic.

Pure module: only ``numpy``, ``math``, ``polnet.utils.affine``,
``.geom`` and ``..frames`` are imported. No VTK, no
:class:`~polnet.sample.polymers.Polymer`, and no
:mod:`~polnet.sample.filaments.actin.network`.
"""

import math
from dataclasses import dataclass

import numpy as np

from .....utils.affine import (
    angle_axis_to_quat,
    quat_mult,
    quat_to_mat,
    rot_to_quat,
    rot_vect_quat,
)
from .. import frames
from .geom import (
    ACT_LOCAL_AZIMUTH,
    ARP_POSE_Q,
    ARP_POSE_T,
    DAUGHTER_AXIS,
    DAUGHTER_RADIAL,
    DAUGHTER_SEED,
)

# Rotation about z by ACT_LOCAL_AZIMUTH, from the actin template's own
# frame L to the canonical subunit frame S. It is the same for every
# mother subunit, so it is built once here.
_RZ_ACT_LOCAL_AZIMUTH = quat_to_mat(
    angle_axis_to_quat(ACT_LOCAL_AZIMUTH, 0.0, 0.0, 1.0)
)


@dataclass(frozen=True)
class JunctionPose:
    """Assembled Arp2/3 junction pose.

    Attributes:
        arp_r (np.ndarray): World translation of the Arp2/3
            complex.
        arp_q (np.ndarray): World rotation quaternion of the
            Arp2/3 complex.
        seed_p (np.ndarray): Daughter subunit-3 on-axis point.
        seed_v (np.ndarray): Daughter growth direction.
        az0 (float): Initial azimuthal state for the daughter
            ``HelixFiber``.
    """

    arp_r: np.ndarray
    arp_q: np.ndarray
    seed_p: np.ndarray
    seed_v: np.ndarray
    az0: float


def mother_frame(q_mmer: np.ndarray) -> np.ndarray:
    """World matrix of the mother subunit's canonical frame S.

    S has +z along the mother's helical axis (direction of positive
    rise) and +x radially outward through the subunit. It maps
    S-coordinates to world.

    Args:
        q_mmer (np.ndarray): World rotation quaternion of the
            mother subunit, as stored by the polymer.

    Returns:
        np.ndarray: 3x3 world matrix ``R(q_mmer) . Rz(ACT_LOCAL_AZIMUTH)``.
    """
    return quat_to_mat(q_mmer) @ _RZ_ACT_LOCAL_AZIMUTH


def assemble_junction(
    anchor: np.ndarray, frame: np.ndarray, tilt_deg: float, tilt_phi: float
) -> JunctionPose:
    """Place the Arp2/3 complex and the daughter's seed.

    The assembly tilt J is a rotation of magnitude ``tilt_deg`` about
    an axis in the plane perpendicular to the mother's helical axis
    (the mother subunit's equatorial plane), at the azimuth
    ``tilt_phi``. Both are drawn by the caller, so the composition is
    deterministic.

    Args:
        anchor (np.ndarray): On-axis world point of the mother
            subunit, not its surface centroid.
        frame (np.ndarray): World matrix of the mother subunit's
            canonical frame S, e.g. from :func:`mother_frame`.
        tilt_deg (float): Assembly tilt magnitude, in degrees.
        tilt_phi (float): Assembly tilt axis azimuth within the
            mother's equatorial plane, in radians.

    Returns:
        JunctionPose: The Arp2/3 complex's world pose and the daughter's seed
        coordinate, growth direction and initial azimuth.
    """
    q_m = rot_to_quat(frame)

    q_j = angle_axis_to_quat(
        tilt_deg, math.cos(tilt_phi), math.sin(tilt_phi), 0.0
    )

    # quat_mult(a, b) composes as R(b) @ R(a) -- a is applied
    # first -- so M . J . ARP_POSE_Q is built by passing each factor
    # before the one that follows it. Getting this backwards applies
    # the tilt in world space after the frame, which also puts its
    # axis outside S's equatorial plane. A component of the axis
    # along z_S would spin the assembly around the mother and move
    # the contact off the mother subunit's face.
    q_mj = quat_mult(q_j, q_m)
    q_arp = quat_mult(ARP_POSE_Q, q_mj)

    arp_r = anchor + rot_vect_quat(ARP_POSE_T, q_mj)
    p_seed = anchor + rot_vect_quat(DAUGHTER_SEED, q_mj)
    v_seed = rot_vect_quat(DAUGHTER_AXIS, q_mj)
    radial = rot_vect_quat(DAUGHTER_RADIAL, q_mj)

    az0 = frames.seed_azimuth_for_radial(v_seed, radial, ACT_LOCAL_AZIMUTH)

    return JunctionPose(
        arp_r=arp_r, arp_q=q_arp, seed_p=p_seed, seed_v=v_seed, az0=az0
    )
