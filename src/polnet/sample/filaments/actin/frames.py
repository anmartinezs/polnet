"""Placement recurrence for helical filaments.

Contains the quaternion compositions that orient each subunit: the
azimuthal step from the helix period (:func:`spin_step_deg`), the
orientation from a tangent (:func:`place_frame`), the parallel
transport and the spin of the worm-like-chain walk
(:func:`transport_quat`, :func:`spin_frame`), and the closed-form
solve for a branch daughter's seed azimuth
(:func:`seed_azimuth_for_radial`).

The filament carries a reference quaternion along the walk with
:func:`transport_quat` and spins it with :func:`spin_frame`, so the
azimuth is measured against a frame carried along the walk.
:func:`place_frame` instead derives the orientation from the tangent
alone, with ``vect_to_zmat``, an Euler chart whose spin about the
tangent depends on the tangent's azimuth about world ``z`` and jumps
180 deg at the pole (tangent along ``z``). It is therefore used only
where there is no walk, to stamp a straight pair of units in
:func:`~polnet.sample.filaments.actin.rules.intra_overlap_floor`.

Pure module: only ``numpy``, ``math`` and
``polnet.utils.affine`` are imported. No VTK, no
:class:`~polnet.sample.polymers.Polymer`, and no other ``actin``
submodule.
"""

import math

import numpy as np

from ....utils.affine import (
    angle_axis_to_quat,
    quat_mult,
    quat_two_vectors,
    rot_to_quat,
    rot_vect_quat,
    vect_to_zmat,
)


def spin_step_deg(mz_len: float, hp_len: float) -> float:
    """Azimuthal advance per subunit, from the helical period.

    Args:
        mz_len (float): Axial rise per subunit.
        hp_len (float): Helix period length (rise for one full
            360 deg turn).

    Returns:
        float: The azimuthal step in degrees, ``360 * mz_len / hp_len``.
    """
    return (360.0 * mz_len) / hp_len


def place_frame(t: np.ndarray, zeta_deg: float) -> np.ndarray:
    """Compose a subunit's world orientation from its tangent.

    The result is the alignment of local +z onto ``t`` followed by
    the spin ``zeta_deg`` about ``t``, so it includes the
    accumulated helical spin and not only the alignment.

    Args:
        t (np.ndarray): Tangent vector (3 elements); its
            direction, not its length, is used.
        zeta_deg (float): Spin angle about ``t``, in degrees.

    Returns:
        np.ndarray: Unit quaternion (w, x, y, z).
    """
    q1 = angle_axis_to_quat(zeta_deg, t[0], t[1], t[2])
    M = vect_to_zmat(t, mode="passive")
    q = rot_to_quat(M)
    return quat_mult(q, q1)


def seed_azimuth_for_radial(
    v_seed: np.ndarray, radial: np.ndarray, local_azimuth_deg: float
) -> float:
    """Solve the ``HelixFiber`` az0 that places the seed's radial.

    The seed monomer's world orientation is a spin by ``az0`` about
    the growth axis ``v_seed`` composed with the alignment of local
    +z onto ``v_seed``. For any fixed local vector, the image of
    that vector traces a circle as ``az0`` varies, and this function
    solves for the point of the circle closest to ``radial``, in
    closed form. The vector is the actin template's own local +x
    axis rotated by ``local_azimuth_deg`` about local +z, which is
    the physical outward-radial direction of the subunit.

    Args:
        v_seed (np.ndarray): Daughter growth direction (any
            nonzero length).
        radial (np.ndarray): Desired world-space outward-radial
            direction for the seed monomer.
        local_azimuth_deg (float): Azimuth, about the template's
            local +z, of its own outward-radial direction from its
            local +x axis (``ACT_LOCAL_AZIMUTH`` for actin).

    Returns:
        float: az0 in degrees.
    """
    # The spin turns about local +z before the alignment is applied,
    # so the circle is decomposed against z in the local frame, where
    # local_radial lives.
    z = np.asarray((0.0, 0.0, 1.0))
    local_radial = rot_vect_quat(
        np.asarray((1.0, 0.0, 0.0)),
        angle_axis_to_quat(local_azimuth_deg, 0.0, 0.0, 1.0),
    )
    q_align = rot_to_quat(vect_to_zmat(v_seed, mode="passive"))

    off = z * np.dot(z, local_radial)
    cos_term = rot_vect_quat(local_radial - off, q_align)
    sin_term = rot_vect_quat(np.cross(z, local_radial), q_align)
    const_term = rot_vect_quat(off, q_align)

    r2 = np.dot(cos_term, cos_term)
    d = radial - const_term
    return math.degrees(
        math.atan2(np.dot(d, sin_term) / r2, np.dot(d, cos_term) / r2)
    )


def transport_quat(t_from: np.ndarray, t_to: np.ndarray) -> np.ndarray:
    """Minimal, spin-free rotation carrying one tangent onto another.

    The parallel-transport step of the worm-like-chain walk: the
    rotation about ``t_from x t_to`` by the angle between them, with
    no component about either tangent. It is the shortest-arc
    rotation of :func:`~polnet.utils.affine.quat_two_vectors`, which
    takes no inverse cosine and so suits the nearly parallel
    tangents of a stiff filament. For antiparallel tangents it is a
    180 deg turn about an axis normal to ``t_from``.

    Args:
        t_from (np.ndarray): Tangent before the step (3
            elements); need not be normalised.
        t_to (np.ndarray): Tangent after the step (3 elements);
            need not be normalised.

    Returns:
        np.ndarray: Unit quaternion (w, x, y, z).
    """
    return quat_two_vectors(t_from, t_to)


def spin_frame(
    q_ref: np.ndarray, t: np.ndarray, zeta_deg: float
) -> np.ndarray:
    """Spin a transported reference about the tangent it carries.

    The worm-like-chain analogue of :func:`place_frame`: the caller
    keeps a reference quaternion ``q_ref`` parallel-transported from
    step to step with :func:`transport_quat`, and this function
    applies the per-unit helical spin about the current tangent
    ``t`` on top of it.

    Args:
        q_ref (np.ndarray): Transported reference quaternion
            (unit quaternion, w, x, y, z) mapping local +z onto
            ``t``.
        t (np.ndarray): Current tangent vector (3 elements); its
            direction, not its length, is used.
        zeta_deg (float): Spin angle about ``t``, in degrees.

    Returns:
        np.ndarray: Unit quaternion (w, x, y, z).
    """
    q_spin = angle_axis_to_quat(zeta_deg, t[0], t[1], t[2])
    return quat_mult(q_ref, q_spin)
