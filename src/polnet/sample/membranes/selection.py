"""Step 1 of the lipid packing: in-context conformer selection.

What ``placement.place_leaflet`` needs when the packing is on (the overview
is the :mod:`~polnet.sample.membranes.packing` docstring): the ensemble as
regular heavy-atom arrays (:func:`ensemble_arrays`), the vectorised
rotations that pose a candidate (:func:`rotations_align`,
:func:`candidate_rotations`, :func:`pose`), what a site sees of the lipids
already placed (:class:`PlacedContext`) and the choice of the lowest-overlap
candidate (:func:`select_candidate`). Sequential in the sampler's order, no
random draw of its own: deterministic for a seed.

All lengths are in A.
"""

from __future__ import annotations

from collections.abc import Sequence

import numpy as np
from scipy.spatial import cKDTree
from scipy.spatial.transform import Rotation

from .lipid import Lipid, anchor, head_tail_axis, heavy_mask
from .overlap import overlap_energy

#: Below this, a head-tail axis and a tail direction are treated as
#: collinear (same test as ``placement._COLLINEAR_SIN``).
_COLLINEAR_SIN = 1e-12


def ensemble_arrays(
    ensemble: Sequence[Lipid],
) -> tuple[np.ndarray, np.ndarray]:
    """Heavy-atom coordinates about the phosphorus and head-tail axes.

    Args:
        ensemble (Sequence[Lipid]): The conformers.

    Returns:
        tuple[np.ndarray, np.ndarray]: ``(local, axes)``: ``local`` is
        ``(C, H, 3)``, conformer by conformer the heavy atoms relative to
        the phosphorus, in A; ``axes`` is ``(C, 3)``, each conformer's unit
        head-tail axis.

    Raises:
        ValueError: If the conformers do not share one heavy-atom count
            (the packing poses them as one regular array).
    """
    masks = [heavy_mask(lipid.elements) for lipid in ensemble]
    counts = {int(mask.sum()) for mask in masks}
    if len(counts) != 1:
        raise ValueError(
            "lipid packing needs conformers with one heavy-atom count, got "
            f"{sorted(counts)}"
        )
    local = np.stack(
        [
            (lipid.positions - anchor(lipid))[mask]
            for lipid, mask in zip(ensemble, masks)
        ]
    )
    axes = np.stack([head_tail_axis(lipid) for lipid in ensemble])
    return np.ascontiguousarray(local, dtype=np.float64), np.ascontiguousarray(
        axes, dtype=np.float64
    )


def _any_perpendicular(vectors: np.ndarray) -> np.ndarray:
    """Return ``(N, 3)`` unit vectors orthogonal to the rows of ``vectors``.

    The vectorised ``placement._any_perpendicular``.
    """
    seed = np.zeros_like(vectors)
    seed[np.arange(len(vectors)), np.argmin(np.abs(vectors), axis=1)] = 1.0
    perpendicular = np.cross(vectors, seed)
    return perpendicular / np.linalg.norm(perpendicular, axis=1, keepdims=True)


def rotations_align(e_from: np.ndarray, e_to: np.ndarray) -> np.ndarray:
    """Shortest rotations taking unit vectors onto unit vectors.

    The vectorised twin of ``placement.rotation_align``, with the same two
    collinear branches: identity when parallel, a half turn about a
    perpendicular axis (``_any_perpendicular``) when antiparallel.

    Args:
        e_from (np.ndarray): ``(N, 3)`` unit vectors to rotate.
        e_to (np.ndarray): ``(N, 3)`` unit vectors to reach.

    Returns:
        np.ndarray: ``(N, 3, 3)`` rotation matrices; row by row, the matrix
        takes ``e_from`` onto ``e_to``.
    """
    start = np.asarray(e_from, dtype=np.float64).reshape(-1, 3)
    end = np.asarray(e_to, dtype=np.float64).reshape(-1, 3)
    axis = np.cross(start, end)
    sin_angle = np.linalg.norm(axis, axis=1)
    cos_angle = np.einsum("ni,ni->n", start, end)
    collinear = sin_angle < _COLLINEAR_SIN
    angle = np.arctan2(sin_angle, cos_angle)
    unit_axis = axis / np.maximum(sin_angle, _COLLINEAR_SIN)[:, None]
    if collinear.any():
        flip = collinear & (cos_angle < 0.0)
        unit_axis[collinear] = 0.0
        angle[collinear] = 0.0
        if flip.any():
            unit_axis[flip] = _any_perpendicular(start[flip])
            angle[flip] = np.pi
    return Rotation.from_rotvec(unit_axis * angle[:, None]).as_matrix()


def candidate_rotations(
    axes_from: np.ndarray, tail: np.ndarray, azimuths: np.ndarray
) -> np.ndarray:
    """Rotations that pose each candidate conformer at a site.

    Each one is ``spin(tail, azimuth) @ align(axis -> tail)``, as
    ``placement.pose_rotation`` composes them.

    Args:
        axes_from (np.ndarray): ``(K, 3)`` head-tail axis of each
            candidate's conformer.
        tail (np.ndarray): ``(3,)`` tail direction of the site;
            normalised here.
        azimuths (np.ndarray): ``(K,)`` spin of each candidate about ``tail``,
            in radians.

    Returns:
        np.ndarray: ``(K, 3, 3)`` rotation matrices.
    """
    tail = np.asarray(tail, dtype=np.float64).reshape(3)
    tail = tail / np.linalg.norm(tail)
    spins = Rotation.from_rotvec(
        np.outer(np.asarray(azimuths, dtype=np.float64), tail)
    ).as_matrix()
    aligns = rotations_align(
        axes_from, np.broadcast_to(tail, (len(axes_from), 3))
    )
    return spins @ aligns


def pose(
    local: np.ndarray,
    conformer: np.ndarray,
    rotations: np.ndarray,
    anchors: np.ndarray,
) -> np.ndarray:
    """Heavy atoms of posed lipids.

    Args:
        local (np.ndarray): ``(C, H, 3)`` heavy atoms per conformer about
            the phosphorus, in A.
        conformer (np.ndarray): ``(N,)`` conformer index per lipid.
        rotations (np.ndarray): ``(N, 3, 3)`` rotation per lipid about
            its phosphorus.
        anchors (np.ndarray): ``(N, 3)`` phosphorus positions in A.

    Returns:
        np.ndarray: ``(N, H, 3)`` positions in A: lipid ``i`` is conformer
        ``conformer[i]`` under ``rotations[i]`` about ``anchors[i]``.
    """
    return (
        np.einsum("nij,nhj->nhi", rotations, local[conformer])
        + anchors[:, None, :]
    )


class PlacedContext:
    """What a site sees: the heavy atoms of the lipids already placed near it.

    Built once per leaflet by ``place_leaflet``: a KD-tree over the
    leaflet's own insertion points (so "placed before me" is an index
    comparison) and, when the other leaflet is already placed, a KD-tree
    over its anchors and its posed heavy atoms.

    Args:
        points (np.ndarray): ``(N, 3)`` this leaflet's insertion points, in
            placement order, in A.
        n_heavy (int): Heavy atoms per lipid.
        radius (float): Context radius in A.
        other_anchors (np.ndarray | None): ``(N', 3)`` anchors of the other
            leaflet, or ``None``.
        other_xyz (np.ndarray | None): ``(N', H, 3)`` its posed heavy atoms,
            or ``None``.
    """

    def __init__(
        self,
        points: np.ndarray,
        n_heavy: int,
        radius: float,
        other_anchors: np.ndarray | None = None,
        other_xyz: np.ndarray | None = None,
    ) -> None:
        self.radius = float(radius)
        self._own_tree = cKDTree(points) if len(points) else None
        self._own_xyz = np.zeros((len(points), n_heavy, 3), dtype=np.float64)
        self._other_tree = (
            cKDTree(other_anchors)
            if other_anchors is not None and len(other_anchors)
            else None
        )
        self._other_xyz = other_xyz

    def neighbours(self, index: int, point: np.ndarray) -> np.ndarray:
        """Heavy atoms of the context of a site.

        Args:
            index (int): The site, as its row in ``points``; of this leaflet,
                only the lipids placed at earlier rows count.
            point (np.ndarray): ``(3,)`` the site's position, in A.

        Returns:
            np.ndarray: ``(n, 3)`` heavy atoms of the lipids of this leaflet
            placed before the site, and of the other leaflet, whose insertion
            point or anchor lies within the context radius of ``point``. Empty
            when there is none.
        """
        parts = []
        if self._own_tree is not None:
            own = np.asarray(
                self._own_tree.query_ball_point(point, self.radius),
                dtype=np.int64,
            )
            own = own[own < index]
            if own.size:
                parts.append(self._own_xyz[own].reshape(-1, 3))
        if self._other_tree is not None:
            other = self._other_tree.query_ball_point(point, self.radius)
            if other:
                parts.append(
                    self._other_xyz[np.asarray(other, dtype=np.int64)].reshape(
                        -1, 3
                    )
                )
        if not parts:
            return np.empty((0, 3), dtype=np.float64)
        return np.concatenate(parts, axis=0)

    def add(self, index: int, heavy_xyz: np.ndarray) -> None:
        """Record the heavy atoms of the lipid placed at a site.

        Args:
            index (int): The site, as its row in ``points``.
            heavy_xyz (np.ndarray): ``(H, 3)`` posed heavy atoms of its lipid,
                in A.
        """
        self._own_xyz[index] = heavy_xyz


def select_candidate(
    local: np.ndarray,
    axes: np.ndarray,
    conformers: np.ndarray,
    azimuths: np.ndarray,
    point: np.ndarray,
    tail: np.ndarray,
    neighbours: np.ndarray,
    cutoff: float,
    workers: int = 1,
) -> int:
    """Index of the lowest-overlap (conformer, azimuth) candidate at a site.

    Without neighbours every candidate scores zero and the **first** one is
    returned, which is the plain placement's own draw: a site with no
    context is placed exactly as it would be without packing.

    Args:
        local (np.ndarray): ``(C, H, 3)`` heavy atoms per conformer about
            the phosphorus, in A.
        axes (np.ndarray): ``(C, 3)`` head-tail axis per conformer.
        conformers (np.ndarray): ``(K,)`` candidate conformer indices.
        azimuths (np.ndarray): ``(K,)`` candidate azimuths in radians.
        point (np.ndarray): ``(3,)`` the site, where the phosphorus goes.
        tail (np.ndarray): ``(3,)`` the site's tail direction.
        neighbours (np.ndarray): ``(n, 3)`` heavy atoms of the context.
        cutoff (float): Overlap cut-off in A.
        workers (int): Threads of the scoring query
            (:func:`~polnet.sample.membranes.overlap.overlap_energy`); no
            effect on the choice.

    Returns:
        int: The candidate's index in ``conformers``: the first of the
        lowest when several tie, and ``0`` for a lone candidate.
    """
    if len(neighbours) == 0 or len(conformers) == 1:
        return 0
    rotations = candidate_rotations(axes[conformers], tail, azimuths)
    candidates = pose(
        local,
        conformers,
        rotations,
        np.broadcast_to(point, (len(conformers), 3)),
    )
    energies = overlap_energy(candidates, neighbours, cutoff, workers)
    return int(np.argmin(energies))
