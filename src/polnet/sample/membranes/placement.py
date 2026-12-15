"""Lipid placement: pose a lipid, place a leaflet, place a bilayer on a field.

* :func:`rotation_about_axis`, :func:`rotation_align`,
  :func:`pose_rotation`, :func:`orient_lipid`: the rigid motion that
  aligns a lipid's head-tail axis onto a direction, spins it by an
  azimuth and pins its phosphorus on an anchor point.
* :func:`place_leaflet`: one lipid per insertion point of one leaflet, by
  a blind draw or, with ``packing``, by selection in context.
* :func:`place_bilayer_on_field`: both leaflets on the level sets
  ``d = +/-offset`` of a signed distance field, each sampled independently
  at the target area per lipid.
* :class:`PlacedLipid`, :class:`LeafletPlacement`,
  :class:`BilayerPlacement`: the records of a placement (anchor, rotation
  and conformer per lipid, held as arrays); :func:`posed_atoms` rebuilds
  the atoms from them.

Positions and lengths are in A, azimuths in radians.
"""

from __future__ import annotations

import hashlib
import logging
from collections.abc import Iterator, Sequence
from dataclasses import dataclass, field
from typing import TYPE_CHECKING

import numpy as np
from .field import ScalarField, gradient_normals_at, marching_cubes
from .lipid import DEFAULT_OFFSET_A, Lipid, anchor, head_tail_axis
from .sampling import (
    DEFAULT_AREA_PER_LIPID_A2,
    PoissonDiskSampler,
    mesh_area,
    spacing_from_area_per_lipid,
)
from .selection import PlacedContext, ensemble_arrays, select_candidate

if TYPE_CHECKING:  # annotations only: packing imports this module
    import numpy.typing as npt

    from .packing import PackingParams

logger = logging.getLogger("polnet")

# ======================================================================
# orientation of one lipid
# ======================================================================
# Pure geometry in global coordinates, every operation a **rigid motion**
# (the lipid's internal distances are invariant): align the head-tail axis
# onto a target direction, spin about it by an azimuth, translate so the
# phosphorus lands on an anchor point. Nothing here reads the field; the
# direction arrives as an argument. The template is never modified
# (``Lipid.positions`` is frozen read-only because one template is
# instantiated many times over): every call returns a fresh :class:`Lipid`.
# Positions in A; axes are unit vectors, azimuths radians.

# Below this a target direction has nothing left to normalise. Dimensionless:
# the target axis is a direction, not a length. Same floor as the head-tail
# axis guard in ``polnet.sample.membranes.lipid``.
_MIN_TARGET_NORM = 1e-9

# |e_from x e_to| below this counts as collinear. The cross product is the
# rotation axis, and normalising a vector that short would amplify float noise
# into a meaningless direction. Both collinear cases have an exact answer that
# needs no cross product at all, so they are branched on instead.
_COLLINEAR_SIN = 1e-12


def rotation_about_axis(axis: np.ndarray, theta: float) -> np.ndarray:
    """Build the rotation by ``theta`` radians about a unit ``axis``.

    Rodrigues' formula, ``R = I + sin(t) K + (1 - cos(t)) K^2``, with ``K``
    the cross-product matrix of the axis. Right-handed about the axis.

    Args:
        axis (np.ndarray): ``(3,)`` rotation axis, **assumed unit length**
            and not checked: a non-unit axis silently scales the result.
            :func:`orient_lipid` normalises before calling.
        theta (float): Rotation angle in radians.

    Returns:
        np.ndarray: A ``(3, 3)`` float64 rotation matrix.
    """
    unit = np.asarray(axis, dtype=np.float64).reshape(3)
    cross_matrix = np.array(
        [
            [0.0, -unit[2], unit[1]],
            [unit[2], 0.0, -unit[0]],
            [-unit[1], unit[0], 0.0],
        ]
    )
    return (
        np.eye(3)
        + np.sin(theta) * cross_matrix
        + (1.0 - np.cos(theta)) * (cross_matrix @ cross_matrix)
    )


def _any_perpendicular(vector: np.ndarray) -> np.ndarray:
    """Return some unit vector perpendicular to a unit ``vector``.

    Crossed against whichever cardinal axis the input leans on least. The
    smallest component of a unit vector is at most ``1/sqrt(3)``, so that axis
    is never closer than ~55 degrees and the cross product never comes out
    shorter than ~0.8 -- far from the degeneracy this function exists to dodge.

    *Which* perpendicular is returned does not matter: it is used for a half
    turn, and every axis perpendicular to ``vector`` maps it onto ``-vector``.

    Args:
        vector (np.ndarray): ``(3,)`` unit vector.

    Returns:
        np.ndarray: A ``(3,)`` float64 unit vector orthogonal to ``vector``.
    """
    seed = np.zeros(3, dtype=np.float64)
    seed[int(np.argmin(np.abs(vector)))] = 1.0
    perpendicular = np.cross(vector, seed)
    return perpendicular / np.linalg.norm(perpendicular)


def rotation_align(e_from: np.ndarray, e_to: np.ndarray) -> np.ndarray:
    """Build the shortest rotation taking unit ``e_from`` onto unit ``e_to``.

    The axis is ``e_from x e_to`` normalised and the angle
    ``arccos(clip(e_from . e_to, -1, 1))``. The two collinear cases have no
    axis and are branched on: ``e_to = +e_from`` gives the identity and
    ``e_to = -e_from`` a half turn about some axis perpendicular to
    ``e_from``. Antiparallel is what the outer leaflet asks for, its lipids
    pointing back against the surface normal.

    Args:
        e_from (np.ndarray): ``(3,)`` unit vector to rotate.
        e_to (np.ndarray): ``(3,)`` unit vector to rotate onto.

    Returns:
        np.ndarray: A ``(3, 3)`` float64 rotation matrix ``R`` with
        ``R @ e_from`` equal to ``e_to`` up to floating-point accuracy.
    """
    start = np.asarray(e_from, dtype=np.float64).reshape(3)
    end = np.asarray(e_to, dtype=np.float64).reshape(3)

    axis = np.cross(start, end)
    sin_angle = float(np.linalg.norm(axis))
    if sin_angle < _COLLINEAR_SIN:
        if float(np.dot(start, end)) > 0.0:
            return np.eye(3)
        return rotation_about_axis(_any_perpendicular(start), np.pi)

    # clipped before ``arccos``: two unit vectors can dot to 1 + 1e-16
    # after rounding, and ``arccos`` answers that with a NaN that would
    # poison every atom downstream
    angle = float(np.arccos(np.clip(np.dot(start, end), -1.0, 1.0)))
    return rotation_about_axis(axis / sin_angle, angle)


def pose_rotation(
    axis_from: np.ndarray, direction: np.ndarray, azimuth: float
) -> np.ndarray:
    """Build a rotation: align an axis onto a direction, then spin about it.

    ``spin(direction, azimuth) @ align(axis_from -> direction)``, the one
    composition every pose uses: :func:`orient_lipid` for a lipid's
    head-tail axis, the membrane-protein frame for its template's ``+z``
    and the packing's candidates, vectorised
    in ``selection.candidate_rotations``.

    Args:
        axis_from (np.ndarray): ``(3,)`` unit vector to align, the head-tail
            axis of a lipid.
        direction (np.ndarray): ``(3,)`` unit target direction, which is
            also the spin axis.
        azimuth (float): Spin about ``direction`` in radians, applied after
            the alignment.

    Returns:
        np.ndarray: A ``(3, 3)`` float64 rotation matrix.
    """
    return rotation_about_axis(direction, float(azimuth)) @ rotation_align(
        axis_from, direction
    )


def orient_lipid(
    lipid: Lipid,
    target_axis: np.ndarray,
    anchor_point: np.ndarray,
    azimuth: float,
) -> Lipid:
    """Place a copy of ``lipid`` along ``target_axis``, P on ``anchor_point``.

    One rigid motion: the head-tail axis
    (:func:`~polnet.sample.membranes.lipid.head_tail_axis`) is rotated onto
    ``target_axis``, the result spun by ``azimuth`` about it, and the lipid
    translated so that its phosphorus
    (:func:`~polnet.sample.membranes.lipid.anchor`) lands on
    ``anchor_point``. The phosphorus maps onto ``anchor_point`` **exactly**,
    not to within a tolerance: the rotation is applied in the frame centred
    on it.

    Args:
        lipid (Lipid): The template to place. Not modified.
        target_axis (np.ndarray): ``(3,)`` direction the head-tail axis ends
            up pointing along. Any finite non-zero length works: it is
            normalised here, since callers pass interpolated field gradients,
            unit only up to interpolation error. A NaN or infinite component
            is not caught (its norm is not below the floor) and gives a
            lipid of NaN coordinates without raising.
        anchor_point (np.ndarray): ``(3,)`` position in A for the phosphorus.
        azimuth (float): Spin about ``target_axis`` in radians, applied after
            the alignment.

    Returns:
        Lipid: A new lipid in global coordinates, with the same ``elements``
        and ``head_index`` as the template.

    Raises:
        ValueError: If ``target_axis`` is too short to normalise (norm under
            1e-9), or if the lipid has no head-tail axis to
            align (:func:`~polnet.sample.membranes.lipid.head_tail_axis`).
    """
    direction = np.asarray(target_axis, dtype=np.float64).reshape(3)
    norm = float(np.linalg.norm(direction))
    if norm < _MIN_TARGET_NORM:
        raise ValueError(
            f"target_axis has no direction to align to (|target_axis| = "
            f"{norm:.3e}, below the {_MIN_TARGET_NORM:.0e} floor)"
        )
    direction = direction / norm

    rotation = pose_rotation(head_tail_axis(lipid), direction, azimuth)

    # Row-vector form of ``R @ x`` applied to every atom at once, in the frame
    # centred on the P.
    local = lipid.positions - anchor(lipid)
    point = np.asarray(anchor_point, dtype=np.float64).reshape(3)
    return Lipid(
        positions=point + local @ rotation.T,
        elements=lipid.elements,
        head_index=lipid.head_index,
    )


# ======================================================================
# shared helpers: usable normals and the conformer stream
# ======================================================================
# Both serve the per-leaflet placement below.
#
# The template may be one lipid or an ensemble of conformers, each slot
# filled by a conformer drawn from a stream of its own, spawned from the
# caller's generator, so the conformer draws never shift the azimuths.
# (One rigid conformer repeated
# everywhere stacks every terminal methyl on the same two planes and fills
# the core the bilayer signature needs faint.)
#
# All lengths are in A.

# ``DEFAULT_OFFSET_A`` is imported, not defined here: the monolayer offset
# is a property of the species and lives in :mod:`.lipid`. It is bound
# here so that ``placement.DEFAULT_OFFSET_A`` resolves.

# How far a normal's norm may sit from 1 and still count as unit. Loose enough
# for the rounding of a trilinearly interpolated gradient normal, tight enough
# that anything not meant to be a direction fails it.
DEFAULT_UNIT_ATOL = 1e-6


def finite_normal_mask(
    normals: np.ndarray, atol: float = DEFAULT_UNIT_ATOL
) -> np.ndarray:
    """Mark the normals a lipid can be placed on.

    A row passes if every component is finite **and** the row is unit length
    to within ``atol``. The production normal is the normalised field
    gradient, which is NaN where ``grad f`` vanishes (a flat spot, a
    phase-field plateau, the centre of a sphere); a finite row that is not
    unit is refused rather than normalised. :func:`place_leaflet` skips the
    points that fail.

    Args:
        normals (np.ndarray): ``(N, 3)`` candidate normals.
        atol (float): How far ``|n|`` may sit from 1 and still count as unit.

    Returns:
        np.ndarray: ``(N,)`` bool, True where the row is usable.

    Raises:
        ValueError: If ``normals`` is not ``(N, 3)``.
    """
    rows = np.asarray(normals, dtype=np.float64)
    if rows.ndim != 2 or rows.shape[1] != 3:
        raise ValueError(f"normals must be (N, 3), got shape {rows.shape}")

    finite = np.isfinite(rows).all(axis=1)
    # A NaN or infinite norm compares False against 1.0, so the norm needs no
    # masking of its own; ``finite`` is there for a row like (nan, 0, 1),
    # whose norm is NaN anyway, and for symmetry with the docstring.
    unit = np.isclose(np.linalg.norm(rows, axis=1), 1.0, rtol=0.0, atol=atol)
    return finite & unit


def _conformer_generator(
    generator: np.random.Generator,
) -> np.random.Generator:
    """Return a stream for the conformer draws, independent of ``generator``.

    :func:`place_leaflet` draws two things per placed lipid -- an azimuth and,
    from an ensemble, a conformer -- and they must not share a stream. If they
    did, each conformer draw would shift the azimuths after it, and the
    azimuths of a seeded run would depend on the ensemble's draws.

    ``Generator.spawn`` is exactly the tool for that. It derives a child from
    the parent's **seed sequence**, not from its position in the stream, so
    the parent goes on emitting the numbers it would have emitted had nothing
    ever been spawned from it. The child is still a deterministic function of
    the caller's seed -- ``default_rng(s).spawn(1)[0]`` is fixed by ``s`` --
    so a whole run, conformers included, stays reproducible from that seed
    alone. The one thing spawning does touch is the parent's spawn counter: a
    caller that spawns children of its own *after* calling here gets different
    ones than it would get without this call.

    The fallback covers a bit generator with no seed sequence to spawn from.
    ``default_rng`` never builds one, but a hand-assembled or unpickled
    generator can be one, and a caller passing one is not thereby asking for
    an exception on a feature it may not even be using. Hashing that
    generator's state is as deterministic and as non-consuming as spawning is.

    Args:
        generator (np.random.Generator): The caller's generator, the source of
            the azimuths. Not drawn from here, only spawned from.

    Returns:
        np.random.Generator: A generator whose stream is independent of
        ``generator``'s own.
    """
    try:
        return generator.spawn(1)[0]
    except TypeError:
        state = repr(generator.bit_generator.state).encode("utf-8")
        return np.random.default_rng(
            int.from_bytes(hashlib.sha256(state).digest(), "little")
        )


# ======================================================================
# per-leaflet placement on the level sets of a distance field
# ======================================================================
# A symmetric pair about the mid-plane (two lipids stepped off one sample
# of the mid-surface) is
# exact on a plane and wrong on anything curved: the two monolayers are
# forced to carry the *same number of lipids over
# different areas*. Measured on a sphere of r = 200 A, the pair gives 52 A^2
# per lipid on the concave leaflet against 77 A^2 on the convex one; at the
# tip of an ellipsoid the split is 40 against 98. A membrane whose phosphorus
# areal density swings by a factor of 2.4 with curvature is not a membrane.
#
# Here each leaflet is **its own two-dimensional fluid**. The input is a
# *signed distance field* ``d`` (negative inside, :mod:`.field`); the two
# leaflets are the level sets ``d = +offset`` (outer) and ``d = -offset``
# (inner), the true parallel surfaces; each is meshed, sampled independently
# at the target area per lipid, and populated. Neither leaflet knows the
# other's count, so both land on 64 A^2 per lipid whatever the curvature.
#
# * :func:`place_leaflet` -- one lipid per point, given per-point tail axes
#   already signed; it does geometry, not differential geometry.
# * :func:`place_bilayer_on_field` -- from a distance field to both leaflets:
#   iso-surfaces, independent sampling, per-point tail axis, two
#   :func:`place_leaflet` calls.
#
# **The tail sign, once, explicitly.** A tail must point toward the membrane's
# skeleton, i.e. toward ``d = 0``. With ``d`` negative inside that is
# ``-grad d`` on the **outer** leaflet and ``+grad d`` on the **inner** one; in
# one expression, ``-sign(d) * grad d`` normalised. The half-statement "tails
# point along ``-grad d``" inverts the inner leaflet wholesale and is the one
# sign error in this module that would still look plausible in a render.
# :func:`place_bilayer_on_field` applies it and the tests pin it in both
# directions.
#
# **Which surface sets the count** -- the phosphate plane ``d = +/-offset``
# by default, the pivotal plane when ``sampling_depth_a`` is given -- is
# argued once, in :func:`place_bilayer_on_field`.
#
# All lengths are in A.

# Upper bound of the seeds drawn for the two samplers.
# ``PoissonDiskSampler.sample`` takes an ``int`` seed rather than a
# ``Generator``, so the orchestrator has to hand it a number; these are drawn
# from a stream spawned off the caller's generator, which keeps the whole run
# reproducible from one seed without the sampler draws displacing the azimuths.
_SEED_RANGE = 2**63


def posed_atoms(
    local: np.ndarray,
    conformer: np.ndarray,
    rotations: np.ndarray,
    anchors: np.ndarray,
) -> np.ndarray:
    """Atoms of many lipids from their conformer, rotation and anchor.

    The statement of :func:`orient_lipid`, ``anchor + local @ rotation.T``,
    for many lipids at once: the coordinates are **bit for bit** those of
    the lipids posed one by one. Posing a subset of the atoms (the heavy
    ones) gives the same bits for them as posing every atom and selecting,
    since each row is independent.

    Args:
        local (np.ndarray): ``(C, M, 3)`` atoms of each conformer about its
            phosphorus, in A.
        conformer (np.ndarray): ``(N,)`` conformer index per lipid.
        rotations (np.ndarray): ``(N, 3, 3)`` rotation per lipid.
        anchors (np.ndarray): ``(N, 3)`` phosphorus position per lipid, in A.

    Returns:
        np.ndarray: ``(N, M, 3)`` atoms in A, lipid ``i`` being conformer
        ``conformer[i]`` under ``rotations[i]`` about ``anchors[i]``.
    """
    # a stacked ``np.matmul`` runs the per-row arithmetic of the
    # ``(M, 3) @ (3, 3)`` product of one lipid, hence the same bits;
    # ``np.einsum`` does not (``selection.pose`` uses it for the packing's
    # own arithmetic, which is not a record)
    return anchors[:, None, :] + np.matmul(
        local[conformer], np.transpose(rotations, (0, 2, 1))
    )


@dataclass(frozen=True)
class PlacedLipid:
    """One placed lipid, with the motion that produced it kept explicit.

    A record holds what a scene description needs: which conformer was used,
    where it was put and how it was turned. The placed :attr:`lipid` in
    global coordinates is **rebuilt on demand** from them, never stored:
    a scene of millions of lipids would otherwise hold every atom in host
    memory (3.2 kB per POPC lipid), where a record is a few hundred bytes
    and the leaflet keeps it as arrays (:class:`LeafletPlacement`).

    The reconstruction is exact, for every record::

        lipid.positions == anchor
            + (template.positions - P_template) @ rotation.T

    It is the statement :func:`orient_lipid` poses a lipid by, so for a
    record as :func:`place_leaflet` emits it, blind or selected in context,
    the lipid read back is bit for bit the one ``orient_lipid`` returns for
    the point's tail axis and :attr:`azimuth`
    (``tests/unit/test_engine_place_leaflet.py`` pins the blind case). Not
    after :func:`~polnet.sample.membranes.packing.pack_leaflets`: the
    rotation is then the relaxed one, which ``orient_lipid`` at the recorded
    azimuth does not reproduce.

    Attributes:
        template (Lipid): The conformer placed, ``ensemble[conformer_index]``;
            never modified.
        conformer_index (int): Index into the ensemble passed to
            :func:`place_leaflet`. Always ``0`` for a lone lipid.
        anchor (np.ndarray): ``(3,)`` position in A where the phosphorus was
            pinned, i.e. the insertion point.
        rotation (np.ndarray): ``(3, 3)`` rotation matrix applied about the
            phosphorus: alignment then azimuthal spin as placed, the relaxed
            rotation after the packing.
        azimuth (float): The spin drawn about the tail axis in radians, in
            ``[0, 2 pi)``, the one random draw of the placement. Redundant
            with :attr:`rotation` as :func:`place_leaflet` emits the record;
            the packing's relaxation changes the rotation (and may swap the
            conformer) and leaves this draw as it was.
        point_index (int): Index of this lipid's insertion point in the
            ``points`` array handed to :func:`place_leaflet`, **before** any
            skipping, so that a placed lipid can be traced back to its point.
    """

    template: Lipid
    conformer_index: int
    anchor: np.ndarray
    rotation: np.ndarray
    azimuth: float
    point_index: int

    @property
    def lipid(self) -> Lipid:
        """The placed lipid in global coordinates, a fresh object each time."""
        local = self.template.positions - anchor(self.template)
        return Lipid(
            positions=self.anchor + local @ self.rotation.T,
            elements=self.template.elements,
            head_index=self.template.head_index,
        )


def _empty_rows(*shape: int, dtype: npt.DTypeLike = np.float64) -> np.ndarray:
    """Return an empty ``(0, *shape)`` array of ``dtype``."""
    return np.empty((0, *shape), dtype=dtype)


@dataclass(frozen=True)
class LeafletPlacement:
    """The lipids of one leaflet as arrays, with the count of points skipped.

    One row per placed lipid, in the order of the surviving insertion
    points, holding what a :class:`PlacedLipid` records. Iterating, indexing
    or taking the length walks the lipids as :class:`PlacedLipid` views
    built on the fly. No posed atoms are held: :attr:`lipids` and
    :meth:`posed_heavy` rebuild them when asked, by the placement's own
    statement (:func:`posed_atoms`).

    Attributes:
        anchors (np.ndarray): ``(N, 3)`` phosphorus positions in A, in
            placement order.
        rotations (np.ndarray): ``(N, 3, 3)`` rotation of each lipid about
            its phosphorus.
        conformer (np.ndarray): ``(N,)`` index of each lipid's conformer
            in :attr:`ensemble`.
        azimuths (np.ndarray): ``(N,)`` spin drawn for each lipid, in radians.
        point_index (np.ndarray): ``(N,)`` index of each lipid's insertion
            point in the ``points`` handed to :func:`place_leaflet`, before
            any skipping.
        ensemble (tuple[Lipid, ...]): The conformers the indices refer to.
        n_skipped (int): How many insertion points were dropped because their
            tail axis was not a usable direction
            (:func:`finite_normal_mask`). Reported rather than raised: one
            degenerate query point out of a hundred thousand should cost one
            insertion site, not the whole leaflet.
        selection_backend (str | None): Which backend chose the conformers
            in context when :func:`place_leaflet` ran with ``packing``. It
            is ``"cpu"`` for the sequence of
            :func:`~polnet.sample.membranes.selection.select_candidate` and
            ``"gpu"`` for that of
            :func:`~polnet.sample.membranes.packing_gpu.select_in_context_gpu`.
            ``None`` for a plain placement, which is what this module sets.

    Raises:
        ValueError: If the arrays disagree in length.
    """

    anchors: np.ndarray = field(default_factory=lambda: _empty_rows(3))
    rotations: np.ndarray = field(default_factory=lambda: _empty_rows(3, 3))
    conformer: np.ndarray = field(
        default_factory=lambda: _empty_rows(dtype=np.int64)
    )
    azimuths: np.ndarray = field(default_factory=_empty_rows)
    point_index: np.ndarray = field(
        default_factory=lambda: _empty_rows(dtype=np.int64)
    )
    ensemble: tuple[Lipid, ...] = ()
    n_skipped: int = 0
    selection_backend: str | None = None

    def __post_init__(self) -> None:
        """Normalise the arrays' dtypes and shapes and check their lengths.

        Raises:
            ValueError: If the arrays disagree in length.
        """
        anchors = np.ascontiguousarray(self.anchors, dtype=np.float64).reshape(
            -1, 3
        )
        rotations = np.ascontiguousarray(
            self.rotations, dtype=np.float64
        ).reshape(-1, 3, 3)
        conformer = np.ascontiguousarray(
            self.conformer, dtype=np.int64
        ).reshape(-1)
        azimuths = np.ascontiguousarray(
            self.azimuths, dtype=np.float64
        ).reshape(-1)
        point_index = np.ascontiguousarray(
            self.point_index, dtype=np.int64
        ).reshape(-1)
        lengths = {
            len(anchors),
            len(rotations),
            len(conformer),
            len(azimuths),
            len(point_index),
        }
        if len(lengths) != 1:
            raise ValueError(
                f"leaflet arrays disagree in length: {sorted(lengths)}"
            )
        for name, value in (
            ("anchors", anchors),
            ("rotations", rotations),
            ("conformer", conformer),
            ("azimuths", azimuths),
            ("point_index", point_index),
        ):
            object.__setattr__(self, name, value)
        object.__setattr__(self, "ensemble", tuple(self.ensemble))

    def __len__(self) -> int:
        """Return the number of placed lipids.

        Returns:
            int: The rows of the arrays.
        """
        return len(self.anchors)

    def record(self, index: int) -> PlacedLipid:
        """Return the :class:`PlacedLipid` view of one lipid.

        Args:
            index (int): Row of the lipid.

        Returns:
            PlacedLipid: The record; its ``anchor`` and ``rotation`` are rows
            of the arrays, not copies.
        """
        conformer_index = int(self.conformer[index])
        return PlacedLipid(
            template=self.ensemble[conformer_index],
            conformer_index=conformer_index,
            anchor=self.anchors[index],
            rotation=self.rotations[index],
            azimuth=float(self.azimuths[index]),
            point_index=int(self.point_index[index]),
        )

    def __iter__(self) -> Iterator[PlacedLipid]:
        """Iterate the placed lipids as records, built one at a time."""
        for index in range(len(self)):
            yield self.record(index)

    def __getitem__(
        self, index: int | slice
    ) -> PlacedLipid | tuple[PlacedLipid, ...]:
        """Index or slice the placed lipids, as a tuple of records would.

        Args:
            index (int | slice): A row, negative ones counting from the end, or
                a slice of rows.

        Returns:
            PlacedLipid | tuple[PlacedLipid, ...]: The record of the row, or
            the records of the slice.

        Raises:
            IndexError: If ``index`` is an integer out of range.
        """
        if isinstance(index, slice):
            return tuple(
                self.record(i) for i in range(*index.indices(len(self)))
            )
        n = len(self)
        if not -n <= index < n:
            raise IndexError(
                f"lipid index {index} out of range for {n} lipids"
            )
        return self.record(index % n)

    @property
    def placed(self) -> tuple[PlacedLipid, ...]:
        """The records as a tuple, built on request."""
        return tuple(self)

    @property
    def lipids(self) -> list[Lipid]:
        """The placed lipids, every atom of each, rebuilt on request."""
        return [record.lipid for record in self]

    def posed_heavy(self, local: np.ndarray) -> np.ndarray:
        """Heavy atoms of the placed lipids, the bits of :attr:`lipids`.

        Args:
            local (np.ndarray): ``(C, H, 3)`` heavy atoms of each conformer
                about its phosphorus, the ``local`` that
                :func:`~polnet.sample.membranes.selection.ensemble_arrays`
                gives for :attr:`ensemble`.

        Returns:
            np.ndarray: ``(N, H, 3)`` posed heavy atoms, in A.
        """
        return posed_atoms(local, self.conformer, self.rotations, self.anchors)


@dataclass(frozen=True)
class BilayerPlacement:
    """Both leaflets of a bilayer placed independently on a distance field.

    Attributes:
        outer (LeafletPlacement): The leaflet at ``d = +offset``, outside
            the surface.
        inner (LeafletPlacement): The leaflet at ``d = -offset``, inside it.
        offset (float): The monolayer offset, in A, at which the leaflets
            were contoured.
        area_per_lipid_a2 (float): The target area per lipid in A^2 both
            leaflets were sampled at. A *target*: the realised area per
            lipid carries the marching-cubes area bias, which is a few
            percent on a binarised field and ~0.1 % on an analytic one.
        outer_mesh_area_a2 (float): Area in A^2 of the outer leaflet's
            **sampled** iso-surface mesh, the area the lipid count was
            derived from: ``d = +offset`` by default and
            ``d = +sampling_depth_a`` under pivotal sampling. Zero when that
            iso-surface is empty.
        inner_mesh_area_a2 (float): The same for the inner leaflet,
            ``d = -offset`` or ``d = -sampling_depth_a``. Zero when that
            iso-surface is empty, which is the normal answer for a component
            thinner than ``2 * offset``, not an error.
        sampling_depth_a (float | None): The depth ``|d|`` in A at which the
            leaflets were sampled, or ``None`` for the default phosphate
            plane (``offset``). ``None`` and ``offset`` describe the same
            placement; they are kept apart so that a scene records that
            pivotal sampling was asked for.
        packing (dict | None): The record of the lipid packing
            (:func:`~polnet.sample.membranes.packing.pack_leaflets`:
            parameters, statistics before and after, cost), or ``None`` when
            the placement was not packed, the only value this module sets.
        tiling (dict | None): The record of the placement by blocks
            (:func:`~polnet.sample.membranes.tiled.place_lipids_by_blocks`:
            the plan, the seam profile, the cost), or ``None`` for the
            global placement, the only value this module sets.
    """

    outer: LeafletPlacement
    inner: LeafletPlacement
    offset: float = DEFAULT_OFFSET_A
    area_per_lipid_a2: float = DEFAULT_AREA_PER_LIPID_A2
    outer_mesh_area_a2: float = 0.0
    inner_mesh_area_a2: float = 0.0
    sampling_depth_a: float | None = None
    packing: dict | None = None
    tiling: dict | None = None

    def __len__(self) -> int:
        """Return the total number of placed lipids, both leaflets.

        Returns:
            int: The lipids of the outer leaflet plus those of the inner one.
        """
        return len(self.outer) + len(self.inner)

    @property
    def lipids(self) -> list[Lipid]:
        """Every placed lipid, outer leaflet first then inner."""
        return self.outer.lipids + self.inner.lipids


def _placement_rotation(
    lipid: Lipid, target_axis: np.ndarray, azimuth: float
) -> np.ndarray:
    """Return the rotation :func:`orient_lipid` applies, as a matrix.

    ``orient_lipid`` returns only the moved lipid; a scene record needs the
    matrix itself, so it is rebuilt here by the same :func:`pose_rotation`
    rather than recovered from the placed cloud by a Procrustes solve.
    ``tests/unit/test_engine_place_leaflet.py`` reconstructs every placed
    lipid's coordinates from this matrix and compares against what
    ``orient_lipid`` returned, so the two drifting apart is a test failure
    rather than a silent divergence in an exported scene.

    Args:
        lipid (Lipid): The conformer being placed, whose head-tail axis is the
            rotation's starting direction.
        target_axis (np.ndarray): ``(3,)`` direction the head-tail axis is
            aligned onto. Normalised here exactly as ``orient_lipid``
            normalises it.
        azimuth (float): Spin about ``target_axis`` in radians, applied after
            the alignment.

    Returns:
        np.ndarray: A ``(3, 3)`` float64 rotation matrix.
    """
    direction = np.asarray(target_axis, dtype=np.float64).reshape(3)
    direction = direction / np.linalg.norm(direction)
    return pose_rotation(head_tail_axis(lipid), direction, azimuth)


def place_leaflet(
    lipid: Lipid | Sequence[Lipid],
    points: np.ndarray,
    tail_axes: np.ndarray,
    rng: np.random.Generator | None = None,
    *,
    packing: PackingParams | None = None,
    context: LeafletPlacement | None = None,
) -> LeafletPlacement:
    """Place **one** lipid per insertion point on a single leaflet.

    The leaflet's geometry is entirely in ``points`` and ``tail_axes``:
    ``tail_axes[i]`` is where the tail of lipid ``i`` must point and arrives
    already signed (:func:`place_bilayer_on_field` signs it from a field).
    Points whose axis is not a usable direction, non-finite or not unit
    (:func:`finite_normal_mask`), are skipped: they contribute no lipid and
    no random draw and are counted in :attr:`LeafletPlacement.n_skipped`.

    Each placed lipid draws one conformer of the ensemble uniformly with
    replacement, from a stream **spawned** off ``rng``, so that ``rng``
    itself emits only the azimuths, one per placed lipid in placement
    order, and the conformers stay a function of the caller's seed.

    With ``packing``, each site draws ``packing.n_candidates`` conformers
    and as many azimuths instead of one of each, and keeps the pair with the
    least overlap against the lipids already placed within
    ``packing.context_radius_a``: this leaflet so far, in the order of the
    points, plus ``context``. A site with no neighbour keeps its first draw.
    ``packing.backend = "gpu"`` scores the sites on the GPU
    (:mod:`~polnet.sample.membranes.packing_gpu`) when it can run here and
    on the CPU otherwise. The backend that ran is in
    :attr:`LeafletPlacement.selection_backend` of the result.

    Args:
        lipid (Lipid | Sequence[Lipid]): The template to place: one lipid, or
            a non-empty sequence of conformers to draw from. Never modified.
        points (np.ndarray): ``(N, 3)`` insertion points in A. Each becomes
            the position of one lipid's phosphorus, exactly.
        tail_axes (np.ndarray): ``(N, 3)`` unit directions, one per point,
            pointing the way that lipid's tail must go.
        rng (np.random.Generator | None): Source of the azimuths, and the
            generator the conformer stream is spawned from. A fresh unseeded
            ``np.random.default_rng()`` when ``None``.
        packing (PackingParams | None): The packing parameters. ``None``
            places blind; a
            :class:`~polnet.sample.membranes.packing.PackingParams` turns the
            selection in context on.
        context (LeafletPlacement | None): The other leaflet, already placed.
            Read only with ``packing``: its lipids within the context radius
            take part in the scoring.

    Returns:
        LeafletPlacement: One row per surviving point, in the input order of
        those points, and the number of points skipped.

    Raises:
        ValueError: If ``points`` is not ``(N, 3)``, if ``tail_axes`` does
            not have the same shape, or if ``lipid`` is an empty sequence.
            If a conformer has no head-tail axis
            (:func:`~polnet.sample.membranes.lipid.head_tail_axis`): placed
            blind, only a conformer that is drawn for some point; with
            ``packing``, on the CPU or the GPU, any conformer of the
            ensemble, drawn or not and even without points, since the axes
            of the whole ensemble are computed first. With ``packing``, also
            if the conformers differ in their heavy-atom
            count (:func:`~polnet.sample.membranes.selection.ensemble_arrays`).
    """
    coordinates = np.asarray(points, dtype=np.float64)
    if coordinates.ndim != 2 or coordinates.shape[1] != 3:
        raise ValueError(
            f"points must be (N, 3), got shape {coordinates.shape}"
        )

    directions = np.asarray(tail_axes, dtype=np.float64)
    # Checked rather than zipped blind: mismatched lengths would truncate to
    # the shorter one and pair each point with the wrong axis.
    if directions.shape != coordinates.shape:
        raise ValueError(
            f"points and tail_axes must have the same shape, got "
            f"{coordinates.shape} and {directions.shape}"
        )

    ensemble = (lipid,) if isinstance(lipid, Lipid) else tuple(lipid)
    if not ensemble:
        raise ValueError(
            "lipid must be a Lipid or a non-empty sequence of Lipid, got an "
            "empty sequence"
        )

    generator = np.random.default_rng() if rng is None else rng
    usable = finite_normal_mask(directions)
    n_usable = int(usable.sum())

    if packing is not None:
        return _place_leaflet_in_context(
            ensemble,
            coordinates,
            directions,
            usable,
            generator,
            packing,
            context,
        )

    # One conformer index per placed lipid, drawn in a single call and
    # **before** the loop, off a spawned stream: not one bit of this reaches
    # ``generator``, whose next draw is still the first azimuth.
    choices = _conformer_generator(generator).integers(
        0, len(ensemble), size=n_usable
    )

    # The records as arrays: the rotation of every lipid by the statement
    # ``orient_lipid`` composes it with, and no atoms -- the leaflet rebuilds
    # them on demand (``LeafletPlacement``), bit for bit.
    point_index = np.flatnonzero(usable)
    rotations = np.empty((n_usable, 3, 3), dtype=np.float64)
    azimuths = np.empty(n_usable, dtype=np.float64)
    for index, where in enumerate(point_index.tolist()):
        azimuth = float(generator.uniform(0.0, 2.0 * np.pi))
        azimuths[index] = azimuth
        rotations[index] = _placement_rotation(
            ensemble[int(choices[index])], directions[where], azimuth
        )

    return LeafletPlacement(
        anchors=coordinates[point_index],
        rotations=rotations,
        conformer=choices,
        azimuths=azimuths,
        point_index=point_index,
        ensemble=ensemble,
        n_skipped=len(coordinates) - n_usable,
    )


def _place_leaflet_in_context(
    ensemble: tuple[Lipid, ...],
    coordinates: np.ndarray,
    directions: np.ndarray,
    usable: np.ndarray,
    generator: np.random.Generator,
    packing: PackingParams,
    context: LeafletPlacement | None,
) -> LeafletPlacement:
    """Run the packing branch of :func:`place_leaflet`: best-of-K per site.

    Same two streams as the plain branch -- the conformer candidates come
    off the spawned stream in one call before the loop (``(N, K)`` instead
    of ``(N,)``), the azimuth candidates off ``generator`` site by site
    (``K`` per site instead of one) -- so a packed leaflet is as much a
    function of the seed as a plain one. The rotation of the chosen
    candidate is built by the same :func:`_placement_rotation` as in the
    plain branch, so a record poses its lipid as :func:`orient_lipid`
    would (``tests/unit/test_engine_place_leaflet.py``).

    ``packing.backend = "gpu"`` hands the whole branch to
    :func:`~polnet.sample.membranes.packing_gpu.select_in_context_gpu` (the
    same draws, and the same records except at ties of the energy) when
    the GPU backend can run here, and falls back to the sequence below,
    with a warning, when it cannot.
    """
    if packing.backend == "gpu":
        from . import packing_gpu  # lazy: the CPU path never imports it

        reason = packing_gpu.unavailable_reason()
        if reason is None:
            return packing_gpu.select_in_context_gpu(
                ensemble,
                coordinates,
                directions,
                usable,
                generator,
                packing,
                context,
            )
        logger.warning(
            "Lipid selection in context: GPU backend unavailable (%s); "
            "using the CPU.",
            reason,
        )
    n_usable = int(usable.sum())
    n_candidates = int(packing.n_candidates)
    choices = _conformer_generator(generator).integers(
        0, len(ensemble), size=(n_usable, n_candidates)
    )
    local, axes = ensemble_arrays(ensemble)
    point_index = np.flatnonzero(usable)
    sites = coordinates[point_index]
    other_anchors = other_xyz = None
    if context is not None and len(context):
        other_anchors = context.anchors
        other_xyz = context.posed_heavy(local)
    placed_context = PlacedContext(
        sites,
        local.shape[1],
        packing.context_radius_a,
        other_anchors,
        other_xyz,
    )

    conformer = np.empty(n_usable, dtype=np.int64)
    rotations = np.empty((n_usable, 3, 3), dtype=np.float64)
    chosen_azimuths = np.empty(n_usable, dtype=np.float64)
    for index, where in enumerate(point_index.tolist()):
        point = coordinates[where]
        axis = directions[where]
        azimuths = generator.uniform(0.0, 2.0 * np.pi, size=n_candidates)
        best = select_candidate(
            local,
            axes,
            choices[index],
            azimuths,
            point,
            axis,
            placed_context.neighbours(index, point),
            packing.score_cutoff_a,
        )
        conformer_index = int(choices[index, best])
        azimuth = float(azimuths[best])
        rotation = _placement_rotation(
            ensemble[conformer_index], axis, azimuth
        )
        conformer[index] = conformer_index
        rotations[index] = rotation
        chosen_azimuths[index] = azimuth
        # the heavy atoms of the lipid just placed, the statement of
        # ``orient_lipid`` on the heavy rows alone (the same bits)
        placed_context.add(index, point + local[conformer_index] @ rotation.T)

    return LeafletPlacement(
        anchors=sites,
        rotations=rotations,
        conformer=conformer,
        azimuths=chosen_azimuths,
        point_index=point_index,
        ensemble=ensemble,
        n_skipped=len(coordinates) - n_usable,
        selection_backend="cpu",
    )


def _no_leaflet() -> tuple[np.ndarray, np.ndarray, float]:
    """Return the :func:`_sample_leaflet` triple for an absent leaflet."""
    empty = np.empty((0, 3), dtype=np.float64)
    return empty, empty.copy(), 0.0


def _sample_leaflet(
    distance_field: ScalarField,
    isovalue: float,
    sampler: PoissonDiskSampler,
    target_spacing: float,
    seed: int,
    anchor_shift: float = 0.0,
) -> tuple[np.ndarray, np.ndarray, float]:
    """Mesh one leaflet's iso-surface and sample it at the target spacing.

    The tail axis returned is already signed for this leaflet: ``-grad d``
    for a positive isovalue (outer) and ``+grad d`` for a negative one
    (inner), i.e. ``-sign(d) * grad d``, toward ``d = 0`` from either side.
    The count and the lateral arrangement come from the meshed iso-surface;
    each point is then pushed ``anchor_shift`` further out along its own
    outward normal, to ``d = isovalue + sign(isovalue) * anchor_shift``
    **exactly**, since ``d`` is a distance (``|grad d| = 1``). An empty
    iso-surface (a component thinner than the offset has no ``d = -offset``
    level set) gives empty arrays and a zero area.

    Args:
        distance_field (ScalarField): The signed distance field, negative
            inside. The **same object** for both leaflets, so the two share one
            box and one cached gradient.
        isovalue (float): The level set to sample. ``+offset`` for the outer
            leaflet and ``-offset`` for the inner one on the phosphate-plane
            path; ``+/-sampling_depth_a`` under pivotal sampling. Its **sign**
            is what identifies the leaflet.
        sampler (PoissonDiskSampler): The sampler to draw insertion points
            with.
        target_spacing (float): Nearest-neighbour spacing in A for the sampler.
        seed (int): Seed for the sampler's own draw.
        anchor_shift (float): Distance in A to push each sampled point outward
            along its own normal, away from ``d = 0``. ``0.0`` leaves the
            sampler's points untouched.

    Returns:
        tuple[np.ndarray, np.ndarray, float]: A
        ``(points, tail_axes, mesh_area)`` triple: ``(N, 3)`` anchor points in
        A (the sampled points, shifted by ``anchor_shift``), ``(N, 3)`` signed
        unit tail directions, and the meshed area of the **sampled**
        iso-surface in A^2, which is the area the count came from.
    """
    mesh = marching_cubes(distance_field, isovalue)
    area = mesh_area(mesh)
    # an empty iso-surface never reaches ``field.grid_gradient``, whose
    # evaluation is the expensive part of this function
    if not area > 0.0:
        return _no_leaflet()

    points = sampler.sample(mesh, target_spacing, seed=seed)
    if len(points) == 0:
        empty, axes, _ = _no_leaflet()
        return empty, axes, area

    normals = gradient_normals_at(distance_field, points)
    outward = np.sign(isovalue)
    # the gradient of a distance is constant along its own characteristic:
    # the shift is a translation along a straight ray, not an integration
    if anchor_shift:
        points = points + (outward * float(anchor_shift)) * normals
    return points, -outward * normals, area


def place_bilayer_on_field(
    distance_field: ScalarField,
    lipid: Lipid | Sequence[Lipid],
    *,
    offset: float = DEFAULT_OFFSET_A,
    area_per_lipid_a2: float = DEFAULT_AREA_PER_LIPID_A2,
    sampling_depth_a: float | None = None,
    sampler: PoissonDiskSampler | None = None,
    rng: np.random.Generator | None = None,
    packing: PackingParams | None = None,
) -> BilayerPlacement:
    """Place both leaflets independently on the iso-surfaces of ``d``.

    From a signed distance field ``d`` (negative inside): the level sets
    ``d = +offset`` (outer) and ``d = -offset`` (inner), the true parallel
    surfaces of the membrane, are contoured; **each mesh is sampled
    independently** at ``area_per_lipid_a2``; the tail axis at each point is
    ``-sign(d) * grad d`` normalised, from the interpolated gradient of the
    same field; and :func:`place_leaflet` places one lipid per point. A
    symmetric pair about the mid-surface would instead give both leaflets
    the same count over different areas, the concave one over-packed by the
    ratio of the parallel-surface areas: 1.48 on a sphere of r = 200 A,
    2.44 locally at an ellipsoid tip.

    By default the sampled surface is the phosphate one, ``d = +/-offset``,
    which makes the *phosphorus* areal density curvature-invariant (P-only
    asymmetry of the deposited density 0.997-1.000 down to r = 75 A). The
    area per lipid of a real monolayer is invariant under bending only at
    its **pivotal (neutral) plane**, which for a PC lipid lies a few
    A inward of the phosphate, in the carbonyl/ester zone.
    :data:`~polnet.sample.membranes.lipid.PIVOTAL_DEPTH_A` is the adopted
    estimate of it: the **carbonyl** end of the measured bracket, 15.133 A
    from the mid-surface, not the glycerol one at 16.931 A
    (:data:`~polnet.sample.membranes.lipid.PIVOTAL_DEPTH_CARBONYL_A` against
    :data:`~polnet.sample.membranes.lipid.PIVOTAL_DEPTH_GLYCEROL_A`; the
    structural argument sits beside those constants). Sampling outside it
    over-populates the convex leaflet, and the all-atom head-peak asymmetry
    that follows has the **wrong sign** against the literature: outer
    brighter where a real curved bilayer is mildly inner-brighter.

    ``sampling_depth_a`` moves the sampling to ``d = +/-depth`` and leaves
    the rest where it was: each phosphorus is still pinned at
    ``d = +/-offset``, reached by pushing the sampled point
    ``offset - depth`` further out along its own normal, and its tail still
    points at the skeleton. Only the **number and lateral arrangement** of
    the lipids change, which is the quantity the pivotal plane governs. It
    is a geometric correction of the sampling surface, with no fitted
    material parameter; the repacking of the leaflets under bending needs
    the lipids' elastic response and is out of scope.

    Both iso-surfaces and both sets of normals come from the
    ``distance_field`` passed in, never from a field rebuilt per leaflet.
    ``rng`` emits the azimuths, outer leaflet first then inner; the two
    sampler seeds and each leaflet's conformer draws come from streams
    spawned off it, so the caller's seed alone reproduces the whole run.

    Args:
        distance_field (ScalarField): Signed distance field in A, negative
            inside, from :mod:`~polnet.sample.membranes.field`. The field of
            a surface's ``f`` will **not** do: ``f`` is not a distance, so
            its ``+/-offset`` level sets are not at ``+/-offset``.
        lipid (Lipid | Sequence[Lipid]): The template to place, one lipid or
            an ensemble of conformers.
        offset (float): Mid-surface-to-phosphorus distance in A, half the
            D_PP of the species; ``19.55`` for POPC.
        area_per_lipid_a2 (float): Target area per lipid in A^2, the same
            for both leaflets, realised **on the surface that is sampled**:
            the phosphate plane by default, the pivotal plane when
            ``sampling_depth_a`` is given. Defaults to
            :data:`~polnet.sample.membranes.sampling.DEFAULT_AREA_PER_LIPID_A2`
            (the project's 64 A^2).
        sampling_depth_a (float | None): Depth ``|d|`` in A at which to
            sample the two leaflets. ``None`` samples the phosphate plane
            ``d = +/-offset``.
            :data:`~polnet.sample.membranes.lipid.PIVOTAL_DEPTH_A` is the
            measured pivotal plane of the committed POPC ensemble. Must be
            in ``(0, offset]``: the pivotal plane of a phospholipid lies at
            or inside its phosphate.
        sampler (PoissonDiskSampler | None): The sampler to use; a fresh
            :class:`~polnet.sample.membranes.sampling.PoissonDiskSampler`
            when ``None``.
        rng (np.random.Generator | None): Source of the azimuths and of the
            spawned seed and conformer streams; a fresh unseeded
            ``np.random.default_rng()`` when ``None``.
        packing (PackingParams | None): Selection in context for both
            leaflets (:func:`place_leaflet`), the inner leaflet seeing the
            outer one as context. ``None`` is the plain placement (the
            adapter's comparison mode, ``MB_LIPID_PACKING = off``). The
            rigid-body relaxation that completes the packing is a separate
            step (:func:`~polnet.sample.membranes.packing.pack_leaflets`)
            that the adapter applies to the returned placement.

    Returns:
        BilayerPlacement: Both leaflets, the offset and target area they
        were built at, and the meshed area of each sampled iso-surface. A
        leaflet whose iso-surface is empty (a component thinner than
        ``2 * offset``) comes back empty with a zero mesh area, not as an
        exception; under pivotal sampling so does a leaflet that has no
        ``d = +/-offset`` surface of its own.

    Raises:
        ValueError: If ``offset`` or ``area_per_lipid_a2`` is not strictly
            positive, or if ``sampling_depth_a`` is given and is not in
            ``(0, offset]``. From :func:`place_leaflet`: if ``lipid`` is an
            empty sequence, if a conformer has no head-tail axis (one that
            is drawn when placed blind, any of the ensemble with
            ``packing``) or, with ``packing``, if the conformers differ in
            their heavy-atom count.
    """
    distance = float(offset)
    if not distance > 0.0:
        raise ValueError(f"offset must be > 0, got {distance}")

    depth = distance if sampling_depth_a is None else float(sampling_depth_a)
    if not 0.0 < depth <= distance:
        raise ValueError(
            f"sampling_depth_a must be in (0, offset] = (0, {distance}], got "
            f"{depth}"
        )
    # Zero on the default path, so the sampled points reach ``place_leaflet``
    # untouched.
    anchor_shift = distance - depth

    target_spacing = spacing_from_area_per_lipid(area_per_lipid_a2)
    sampler = PoissonDiskSampler() if sampler is None else sampler
    generator = np.random.default_rng() if rng is None else rng

    # Spawned, not drawn: the sampler seeds must not displace the azimuths,
    # for the same reason the conformer indices must not
    # (:func:`_conformer_generator`). Two seeds from one spawned stream, so the
    # two samplers make genuinely independent draws.
    seeds = _conformer_generator(generator).integers(0, _SEED_RANGE, size=2)

    # Pivotal sampling only. The ``d = +/-depth`` surfaces outlive the
    # ``d = +/-offset`` ones: a component too thin to carry a phosphate plane
    # can still carry a pivotal one, and sampling it would put that leaflet's
    # phosphorus past the medial axis, on the far side of the membrane. A
    # leaflet with no surface of its own is an empty leaflet, not an
    # exception, here as on the phosphate-plane path. Costs one extra
    # ``marching_cubes`` per leaflet, and only under pivotal sampling.
    has_phosphate_plane = (True, True)
    if anchor_shift > 0.0:
        has_phosphate_plane = tuple(
            mesh_area(marching_cubes(distance_field, sign * distance)) > 0.0
            for sign in (+1.0, -1.0)
        )

    # one field object for both leaflets: a field rebuilt per leaflet can be
    # gridded on a different box, the two leaflets then sampled in slightly
    # different coordinates, and its cached ``grid_gradient`` computed twice
    outer_points, outer_axes, outer_area = (
        _sample_leaflet(
            distance_field,
            +depth,
            sampler,
            target_spacing,
            int(seeds[0]),
            anchor_shift,
        )
        if has_phosphate_plane[0]
        else _no_leaflet()
    )
    inner_points, inner_axes, inner_area = (
        _sample_leaflet(
            distance_field,
            -depth,
            sampler,
            target_spacing,
            int(seeds[1]),
            anchor_shift,
        )
        if has_phosphate_plane[1]
        else _no_leaflet()
    )

    # Outer first, then inner.
    outer = place_leaflet(
        lipid, outer_points, outer_axes, generator, packing=packing
    )
    inner = place_leaflet(
        lipid,
        inner_points,
        inner_axes,
        generator,
        packing=packing,
        context=outer if packing is not None else None,
    )

    return BilayerPlacement(
        outer=outer,
        inner=inner,
        offset=distance,
        area_per_lipid_a2=float(area_per_lipid_a2),
        outer_mesh_area_a2=outer_area,
        inner_mesh_area_a2=inner_area,
        sampling_depth_a=None if sampling_depth_a is None else depth,
    )
