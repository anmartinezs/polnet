"""Membrane-protein frame on a lipid membrane's signed distance field.

A membrane-protein template has its transmembrane axis along local
``+z`` and the bilayer centre at its local origin
(``templates/align_membrane.py``). Posing it on an atomistic lipid
membrane takes three things from that membrane's signed distance field
``d`` (negative inside):

* :func:`surface_frame` -- the anchor on the level set ``d = s * depth``
  and the unit normal ``grad d / |grad d|`` there;
* :func:`protein_pose` -- the rotation that sends the template's ``+z`` to
  ``s * n``, spun by an azimuth about that axis;
* :func:`membrane_domain_mask` -- which points lie in the band
  ``|d| <= d_max`` the membrane carves out of the VOI.

``s`` is the side the template's ``+z`` points to (``PMER_SIDE``,
:func:`side_sign`): ``+1`` for ``outer`` (toward ``d > 0``), ``-1`` for
``inner``. Field values and normals are the trilinear interpolants
``lipids.field_values_at`` and ``field.gradient_normals_local``.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np

from .field import ScalarField, gradient_normals_local
from .lipids import canonical_wxyz, field_values_at
from .placement import pose_rotation

if TYPE_CHECKING:  # annotations only
    import numpy.typing as npt

#: ``PMER_SIDE`` values and the sign ``s`` each one stands for.
SIDE_SIGNS = {"outer": 1.0, "inner": -1.0}

#: Most Newton steps of :func:`surface_frame`, which stops once every anchor
#: is within :data:`FRAME_TOL_A` of its level set. ``|grad d| ~ 1`` on a
#: distance field, so each step shrinks the residual by the mismatch
#: between the interpolated gradient and the interpolant's own (about 1e-2
#: at 10 A spacing): a mesh vertex taken to ``d = 0`` needs at most one
#: step, a few A of depth three or four.
FRAME_MAX_STEPS = 8

#: Residual ``|d - s * depth|`` at which :func:`surface_frame` stops, in A.
FRAME_TOL_A = 1e-6

_E_Z = np.array([0.0, 0.0, 1.0])


def side_sign(side: str) -> float:
    """Return the sign ``s`` of a membrane side.

    Args:
        side (str): ``"outer"`` or ``"inner"``, case-insensitive.

    Returns:
        float: ``+1.0`` for ``"outer"``, ``-1.0`` for ``"inner"``.

    Raises:
        ValueError: For any other value.
    """
    try:
        return SIDE_SIGNS[str(side).strip().lower()]
    except KeyError:
        raise ValueError(
            f"membrane side must be 'outer' or 'inner', got {side!r}"
        ) from None


def surface_frame(
    field: ScalarField,
    points: npt.ArrayLike,
    side: str,
    depth_a: float = 0.0,
    *,
    max_steps: int = FRAME_MAX_STEPS,
    tol_a: float = FRAME_TOL_A,
) -> tuple[np.ndarray, np.ndarray]:
    """Anchors on the level set ``d = s * depth_a`` and the normals there.

    Each point is moved along the field normal by Newton steps on the field
    values, ``p <- p - (d(p) - s * depth_a) * n(p)``, which needs no
    ``|grad d|`` because ``d`` is a distance, until every residual is below
    ``tol_a`` (or ``max_steps`` are spent). The anchor is therefore on the
    level set of the interpolated field itself, not on a mesh vertex or a
    chord of the mesh.

    Args:
        field (ScalarField): The membrane's signed distance field.
        points (npt.ArrayLike): ``(P, 3)`` (or ``(3,)``) candidate points in A,
            near the membrane.
        side (str): ``"outer"`` or ``"inner"``.
        depth_a (float): Height of the anchor above the mid-surface
            along the template's ``+z``, in A (``0`` = bilayer centre
            on the mid-surface).
        max_steps (int): Newton steps at most.
        tol_a (float): Residual in A below which the steps stop.

    Returns:
        tuple[np.ndarray, np.ndarray]: ``(anchors, normals)``, both ``(P, 3)``
        float64. ``normals`` are the unit outward ``grad d`` at the anchors
        (:func:`~polnet.sample.membranes.field.gradient_normals_local`), not
        multiplied by ``s``. Where the gradient vanishes the normal is NaN
        (and so is the anchor if it had to move): callers check the normal.

    Raises:
        ValueError: If ``side`` is neither ``"outer"`` nor ``"inner"``.
    """
    target = side_sign(side) * float(depth_a)
    anchors = np.array(points, dtype=np.float64).reshape(-1, 3)
    with np.errstate(invalid="ignore", divide="ignore"):
        for _ in range(int(max_steps)):
            residual = field_values_at(field, anchors) - target
            # NaN rows (no gradient) compare False and stop nothing
            if not np.any(np.abs(residual) > tol_a):
                break
            # the gradient at the few nodes each query reads: bit for bit
            # the cached full-volume gradient's, without building that
            # 24 B-per-node array of the whole tomogram for one candidate
            # at a time
            anchors = anchors - residual[:, None] * gradient_normals_local(
                field, anchors
            )
        normals = gradient_normals_local(field, anchors)
    return anchors, normals


def protein_pose(
    normal: npt.ArrayLike, azimuth: float, side: str
) -> np.ndarray:
    """Rotation of a template whose transmembrane axis is local ``+z``.

    ``R = R_spin(s n, azimuth) . R_align(e_z -> s n)``: the shortest rotation
    taking ``+z`` onto ``s * n``, then a spin by ``azimuth`` about that axis,
    so ``R e_z = s n`` whatever the azimuth.

    Args:
        normal (npt.ArrayLike): ``(3,)`` outward membrane normal
            (normalised here).
        azimuth (float): Spin about the axis, in radians.
        side (str): ``"outer"`` or ``"inner"``.

    Returns:
        np.ndarray: ``(4,)`` unit quaternion ``(w, x, y, z)``, active,
        canonical (``w >= 0``), as the motif table stores it.

    Raises:
        ValueError: If ``side`` is neither ``"outer"`` nor ``"inner"``.
    """
    axis = side_sign(side) * np.asarray(normal, dtype=np.float64).reshape(3)
    axis = axis / np.linalg.norm(axis)
    return canonical_wxyz(pose_rotation(_E_Z, axis, azimuth))


def membrane_domain_mask(
    field: ScalarField, vertices_xyz: npt.ArrayLike, d_max: float
) -> np.ndarray:
    """Which points lie in the membrane's band, ``|d| <= d_max``.

    The band is what the lipid membrane carved out of the VOI, so a protein's
    collision vertices there sit in the membrane they cross, not in anything
    else; the membrane-protein path excludes them from the VOI check.

    Args:
        field (ScalarField): The membrane's signed distance field.
        vertices_xyz (npt.ArrayLike): ``(P, 3)`` points in A.
        d_max (float): The membrane's band half-width in A.

    Returns:
        np.ndarray: ``(P,)`` bool, True inside the band.
    """
    return np.abs(field_values_at(field, vertices_xyz)) <= float(d_max)
