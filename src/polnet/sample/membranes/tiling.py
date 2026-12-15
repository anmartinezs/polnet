"""Pieces of the lipid placement by blocks: slab plans, field crops, sampling.

A membrane is cut into slabs along one axis, each with a halo on both
sides. :mod:`~polnet.sample.membranes.tiled` runs the placement over the
slabs, and the GPU route of the distance field
(:func:`~polnet.sample.membranes.field_gpu.mesh_signed_distance_field_gpu`)
builds its field through :func:`distance_field_by_slabs`.

* :class:`BlockPlan`, :class:`Block`: the slabs and, per slab, the **own**
  lipids (anchor in the slab) and the **ghost** lipids (anchor in the
  halo) as global indices; :data:`DEFAULT_HALO_A` is the default halo.
* :class:`FieldCrop`, :func:`crop_distance_field`: the distance field on
  a sub-box of the grid, indexed with the global grid's arithmetic (the
  global field's values bit for bit).
* :class:`FieldSlabPlan`, :func:`distance_field_by_slabs`: the whole
  distance field built slab by slab within a device-memory budget.
* :func:`sample_by_blocks`, :func:`sample_leaflet_by_blocks`: the
  Poisson-disk sampling of a leaflet slab by slab.

All lengths are in A; node indices are ``(i, j, k)`` for ``(x, y,
z)`` and the arrays ``(nz, ny, nx)``.
"""

from __future__ import annotations

import logging
import math
import time
from collections.abc import Iterator, Sequence
from dataclasses import dataclass
from functools import cached_property
from typing import TYPE_CHECKING

import numpy as np
from scipy.spatial import cKDTree

from .field import (
    DEFAULT_MESH_BOUND_A,
    DEFAULT_MESH_EDGE_A,
    ScalarField,
    _near_mask,
    _QUERY_CHUNK,
    _subdivided_centroids,
    marching_cubes,
)
from .sampling import (
    DEFAULT_OVERSAMPLE,
    eliminate_with_prefix,
    mesh_area,
    sample_faces,
    target_count_for_spacing,
    triangle_areas,
)

if TYPE_CHECKING:  # annotations only
    from typing import Self

logger = logging.getLogger("polnet")

#: Default halo of a block on each side of its slab, in A. It is the
#: smallest halo at which an own lipid sees every global neighbour, plus
#: slack. Two own lipids of neighbouring blocks interact when a heavy atom
#: of one lies within the cut-off ``r_c`` of a heavy atom of the other,
#: which needs their anchors within ``2 reach + r_c`` of each other (the
#: conformers' reach from the phosphorus is ~25 A, the first cut-off 4 A:
#: 55 A); the selection in context and the swap sweeps look at anchors
#: within ``context_radius_a`` (45 A). 60 A covers
#: ``max(2 reach + r_c, context_radius_a)`` with a few A of slack for the
#: slides of a relaxation stage (median 2 A, p95 5 A on the 300^3
#: curvatubes scene). The ghosts need no halo of their own: a ghost's
#: force is never used, only the force it exerts.
DEFAULT_HALO_A = 60.0

#: Margin of a block's field crop beyond its halos, in A. The moves of a
#: relaxation iteration (``step_max_a`` 0.5 A, ``normal_freedom_a`` 2 A, a
#: few A of Newton re-projection) never take an own anchor's stencil out of
#: the crop.
DEFAULT_FIELD_MARGIN_A = 20.0

#: Nodes added on each side of a crop. One is for the upper corner of the
#: trilinear stencil, the other for the central difference of the gradient.
STENCIL_NODES = 2


# ======================================================================
# the plan: slabs, own and ghost lipids
# ======================================================================
@dataclass(frozen=True)
class Block:
    """One slab of a :class:`BlockPlan` and its lipids, as global indices.

    Attributes:
        index (int): Position in the plan.
        lo (float): Lower end of the slab along the plan's axis, in A.
        hi (float): Upper end of the slab, in A. The own lipids are the
            anchors with ``lo <= x < hi``; the first and the last block also
            take whatever lies before or beyond the grid.
        node_lo (int): First node of the field crop along the axis, in the
            global grid.
        node_hi (int): End of the crop's node range,
            ``node_lo <= i < node_hi``: the slab, the halos, the margin and
            the stencil nodes.
        own (np.ndarray): ``(n_own,)`` global indices of the own
            lipids, ascending.
        ghost (np.ndarray): ``(n_ghost,)`` global indices of the ghosts
            (anchor within the halo of the slab, outside it), ascending.
    """

    index: int
    lo: float
    hi: float
    node_lo: int
    node_hi: int
    own: np.ndarray
    ghost: np.ndarray

    @property
    def n_own(self) -> int:
        """Number of own lipids of the block."""
        return int(len(self.own))

    @property
    def n_ghost(self) -> int:
        """Number of ghost lipids of the block."""
        return int(len(self.ghost))

    @cached_property
    def members(self) -> np.ndarray:
        """The block's own and ghost lipids as global indices, ascending."""
        return np.sort(np.concatenate([self.own, self.ghost]).astype(np.int64))

    @cached_property
    def frozen(self) -> np.ndarray:
        """Bool mask over :attr:`members` that is ``True`` for a ghost."""
        return np.isin(self.members, self.ghost, assume_unique=True)

    def arrays(self, *arrays: np.ndarray) -> tuple[np.ndarray, ...]:
        """Return the rows of :attr:`members` of each global array.

        Args:
            *arrays (np.ndarray): Arrays with one row per lipid of
                the membrane.

        Returns:
            tuple[np.ndarray, ...]: One contiguous copy per array, its rows
            in the block's order.
        """
        return tuple(
            np.ascontiguousarray(np.asarray(a)[self.members]) for a in arrays
        )


@dataclass(frozen=True)
class BlockPlan:
    """The slabs of a VOI along one axis, with their own and ghost lipids.

    Each slab has a halo on both sides: its **own** lipids are those whose
    anchor lies in the slab, its **ghosts** those whose anchor lies in the
    halo. A plan holds indices only and moves no data.

    Attributes:
        axis (int): ``0``, ``1`` or ``2`` for ``x``, ``y``, ``z``.
        halo_a (float): The halo on each side of a slab, in A.
        field_margin_a (float): The field crop's margin beyond the halos,
            in A.
        origin (np.ndarray): ``(3,)`` the grid's origin (``x, y, z``), in A.
        spacing (float): The grid spacing, in A.
        shape (tuple[int, int, int]): ``(nz, ny, nx)`` of the grid.
        n_lipids (int): How many anchors were planned.
        blocks (tuple[Block, ...]): The slabs in order along the axis.
        open_ends (bool): Whether the first and last slab own what lies
            before and beyond the grid (``True``, a plan of slabs tiling the
            grid) or only ``lo <= x < hi`` (``False``, the strips of a
            :meth:`seam_strips` plan).
    """

    axis: int
    halo_a: float
    field_margin_a: float
    origin: np.ndarray
    spacing: float
    shape: tuple[int, int, int]
    n_lipids: int
    blocks: tuple[Block, ...]
    open_ends: bool = True

    @classmethod
    def from_grid(
        cls,
        origin: np.ndarray,
        spacing: float,
        shape: Sequence[int],
        anchors: np.ndarray | None = None,
        *,
        n_blocks: int | None = None,
        thickness_a: float | None = None,
        halo_a: float = DEFAULT_HALO_A,
        axis: int | None = None,
        field_margin_a: float = DEFAULT_FIELD_MARGIN_A,
    ) -> "BlockPlan":
        """Plan the slabs of a grid and sort the anchors into them.

        The slab boundaries lie on grid nodes (equal node counts, the
        remainder spread over the first slabs), and every anchor is own in
        exactly one block.

        Args:
            origin (np.ndarray): ``(3,)`` the grid's origin in A
                (``x, y, z``).
            spacing (float): The grid spacing in A.
            shape (Sequence[int]): ``(nz, ny, nx)`` of the grid (the
                field's ``values.shape``).
            anchors (np.ndarray | None): ``(N, 3)`` the lipids' anchors in A,
                or ``None`` for the slabs alone: the sampling by blocks plans
                the slabs before any point exists, and :meth:`with_anchors`
                fills them later.
            n_blocks (int | None): How many slabs, at most the cells along
                the axis. Give this or ``thickness_a``; ``1`` is a single
                block without ghosts.
            thickness_a (float | None): The slab thickness in A, rounded up
                to a block count.
            halo_a (float): The halo on each side of a slab, in
                A (:data:`DEFAULT_HALO_A`).
            axis (int | None): The slab axis; ``None`` takes the grid's
                longest (the first of equals).
            field_margin_a (float): The field crop's margin beyond the halos,
                in A (:data:`DEFAULT_FIELD_MARGIN_A`).

        Returns:
            BlockPlan: The plan, with its lipids when ``anchors`` is given.

        Raises:
            ValueError: If ``shape`` is not three numbers, ``axis`` is not 0,
                1 or 2, ``halo_a`` or ``field_margin_a`` is negative, both or
                neither of ``n_blocks`` and ``thickness_a`` are given, or the
                one given is not positive.
        """
        origin = np.asarray(origin, dtype=np.float64).reshape(3)
        spacing = float(spacing)
        shape = tuple(int(n) for n in shape)
        if len(shape) != 3:
            raise ValueError(f"shape must be (nz, ny, nx), got {shape}")
        n_nodes_xyz = (shape[2], shape[1], shape[0])
        if axis is None:
            axis = int(np.argmax(n_nodes_xyz))
        axis = int(axis)
        if axis not in (0, 1, 2):
            raise ValueError(f"axis must be 0, 1 or 2, got {axis}")
        if not float(halo_a) >= 0.0 or not float(field_margin_a) >= 0.0:
            raise ValueError("halo_a and field_margin_a must be >= 0")
        n_axis = n_nodes_xyz[axis]
        extent = spacing * (n_axis - 1)
        if (n_blocks is None) == (thickness_a is None):
            raise ValueError("give n_blocks or thickness_a, not both")
        if n_blocks is None:
            if not float(thickness_a) > 0.0:
                raise ValueError(f"thickness_a must be > 0, got {thickness_a}")
            n_blocks = max(1, int(math.ceil(extent / float(thickness_a))))
        n_blocks = int(n_blocks)
        if n_blocks < 1:
            raise ValueError(f"n_blocks must be >= 1, got {n_blocks}")
        n_blocks = min(n_blocks, max(1, n_axis - 1))
        # slab boundaries on nodes: n_axis - 1 cells shared out, the remainder
        # over the first slabs
        cells = np.full(n_blocks, (n_axis - 1) // n_blocks, dtype=np.int64)
        cells[: (n_axis - 1) % n_blocks] += 1
        bounds = np.concatenate([[0], np.cumsum(cells)])
        world = origin[axis] + spacing * bounds.astype(np.float64)

        halo = float(halo_a)
        pad = halo + float(field_margin_a)
        empty = np.zeros(0, dtype=np.int64)
        blocks = []
        for b in range(n_blocks):
            lo, hi = float(world[b]), float(world[b + 1])
            node_lo = int(
                max(
                    0,
                    math.floor((lo - pad - origin[axis]) / spacing)
                    - STENCIL_NODES,
                )
            )
            node_hi = int(
                min(
                    n_axis,
                    math.ceil((hi + pad - origin[axis]) / spacing)
                    + STENCIL_NODES
                    + 1,
                )
            )
            blocks.append(
                Block(
                    index=b,
                    lo=lo,
                    hi=hi,
                    node_lo=node_lo,
                    node_hi=node_hi,
                    own=empty,
                    ghost=empty,
                )
            )
        plan = cls(
            axis=axis,
            halo_a=halo,
            field_margin_a=float(field_margin_a),
            origin=origin,
            spacing=spacing,
            shape=shape,
            n_lipids=0,
            blocks=tuple(blocks),
        )
        if anchors is None:
            logger.info(
                "Block plan: %d slab(s) along %s, halo %.0f A (no "
                "lipids yet).",
                len(blocks),
                "xyz"[axis],
                halo,
            )
            return plan
        return plan.with_anchors(anchors)

    def with_anchors(
        self, anchors: np.ndarray, *, halo_a: float | None = None
    ) -> "BlockPlan":
        """Return the same slabs with the own and ghost lipids of ``anchors``.

        Own lipids have ``lo <= x < hi`` (the first and last slab take what
        lies before or beyond the grid); ghosts have ``lo - halo <= x < lo``
        or ``hi <= x < hi + halo``. The rounds of the relaxation by blocks
        re-derive the ghosts with :meth:`with_ghosts`, which keeps
        the ownership.

        Args:
            anchors (np.ndarray): ``(N, 3)`` the lipids' anchors in A.
            halo_a (float | None): The halo the ghosts are taken within, in
                A; ``None`` takes the plan's. The plan returned keeps the
                plan's own ``halo_a``.

        Returns:
            BlockPlan: A plan of the same slabs holding the ``N`` lipids.
        """
        anchors = np.asarray(anchors, dtype=np.float64).reshape(-1, 3)
        n_lipids = len(anchors)
        halo = self.halo_a if halo_a is None else float(halo_a)
        axis, n_blocks = self.axis, len(self.blocks)
        coordinate = anchors[:, axis]
        order = np.argsort(coordinate, kind="stable")
        sorted_coordinate = coordinate[order]
        blocks = []
        for b, block in enumerate(self.blocks):
            lo, hi = block.lo, block.hi
            first, last = (
                b == 0 and self.open_ends,
                b == n_blocks - 1 and self.open_ends,
            )
            lo_own = -np.inf if first else lo
            hi_own = np.inf if last else hi
            own_a, own_b = np.searchsorted(
                sorted_coordinate, [lo_own, hi_own], side="left"
            )
            below_a = (
                own_a
                if first
                else np.searchsorted(sorted_coordinate, lo - halo, side="left")
            )
            above_b = (
                own_b
                if last
                else np.searchsorted(sorted_coordinate, hi + halo, side="left")
            )
            own = np.sort(order[own_a:own_b])
            ghost = np.sort(
                np.concatenate([order[below_a:own_a], order[own_b:above_b]])
            )
            blocks.append(
                Block(
                    index=b,
                    lo=lo,
                    hi=hi,
                    node_lo=block.node_lo,
                    node_hi=block.node_hi,
                    own=own.astype(np.int64),
                    ghost=ghost.astype(np.int64),
                )
            )
        plan = BlockPlan(
            axis=axis,
            halo_a=self.halo_a,
            field_margin_a=self.field_margin_a,
            origin=self.origin,
            spacing=self.spacing,
            shape=self.shape,
            n_lipids=int(n_lipids),
            blocks=tuple(blocks),
            open_ends=self.open_ends,
        )
        logger.info(
            "Block plan: %d %s along %s, halo %.0f A, %d lipids; own/ghost "
            "per block: %s.",
            len(blocks),
            "slab(s)" if self.open_ends else "strip(s)",
            "xyz"[axis],
            halo,
            n_lipids,
            ", ".join(f"{blk.n_own}/{blk.n_ghost}" for blk in blocks),
        )
        return plan

    def with_ghosts(
        self, own_of: Sequence[np.ndarray], anchors: np.ndarray
    ) -> "BlockPlan":
        """Return the same slabs with the given own sets and re-derived ghosts.

        The ownership of a lipid never changes once planned: a lipid that
        slides into the neighbouring slab stays with the block that placed
        it. A block's ghosts are the other lipids whose anchor now lies in
        its slab or its halo, wherever they started.

        Args:
            own_of (Sequence[np.ndarray]): Per block, the global indices of
                its own lipids.
            anchors (np.ndarray): ``(N, 3)`` the current anchors in A.

        Returns:
            BlockPlan: A plan of the same slabs with those own lipids and the
            ghosts ``anchors`` gives them.
        """
        anchors = np.asarray(anchors, dtype=np.float64).reshape(-1, 3)
        n_lipids = len(anchors)
        coordinate = anchors[:, self.axis]
        order = np.argsort(coordinate, kind="stable")
        sorted_coordinate = coordinate[order]
        n_blocks = len(self.blocks)
        blocks = []
        for b, block in enumerate(self.blocks):
            own = np.sort(np.asarray(own_of[b], dtype=np.int64))
            lo = (
                -np.inf
                if b == 0 and self.open_ends
                else block.lo - self.halo_a
            )
            hi = (
                np.inf
                if b == n_blocks - 1 and self.open_ends
                else block.hi + self.halo_a
            )
            a, c = np.searchsorted(sorted_coordinate, [lo, hi], side="left")
            in_halo = order[a:c]
            ghost = np.sort(
                in_halo[~np.isin(in_halo, own, assume_unique=True)]
            )
            blocks.append(
                Block(
                    index=b,
                    lo=block.lo,
                    hi=block.hi,
                    node_lo=block.node_lo,
                    node_hi=block.node_hi,
                    own=own,
                    ghost=ghost.astype(np.int64),
                )
            )
        return BlockPlan(
            axis=self.axis,
            halo_a=self.halo_a,
            field_margin_a=self.field_margin_a,
            origin=self.origin,
            spacing=self.spacing,
            shape=self.shape,
            n_lipids=int(n_lipids),
            blocks=tuple(blocks),
            open_ends=self.open_ends,
        )

    def seam_strips(self, half_width_a: float) -> "BlockPlan":
        """Plan strips centred on this plan's seams, without lipids.

        A strip is ``seam - w <= x < seam + w``, with ``w`` clipped to half
        the thinnest slab so that two strips never overlap. The strips own
        only what lies in them (``open_ends = False``) and take their ghosts
        from the halo beyond; :meth:`with_anchors` sorts the lipids in. A
        plan of one slab has no seam and gives an empty plan.

        Args:
            half_width_a (float): Half width ``w`` of a strip, in A.

        Returns:
            BlockPlan: The strips, one per seam, for the seam pass of a
            tiled packing.
        """
        n_axis = (self.shape[2], self.shape[1], self.shape[0])[self.axis]
        thinnest = min(block.hi - block.lo for block in self.blocks)
        w = min(float(half_width_a), 0.5 * thinnest)
        pad = self.halo_a + self.field_margin_a
        empty = np.zeros(0, dtype=np.int64)
        strips = []
        for b, block in enumerate(self.blocks[:-1]):
            lo, hi = block.hi - w, block.hi + w
            node_lo = int(
                max(
                    0,
                    math.floor(
                        (lo - pad - self.origin[self.axis]) / self.spacing
                    )
                    - STENCIL_NODES,
                )
            )
            node_hi = int(
                min(
                    n_axis,
                    math.ceil(
                        (hi + pad - self.origin[self.axis]) / self.spacing
                    )
                    + STENCIL_NODES
                    + 1,
                )
            )
            strips.append(
                Block(
                    index=b,
                    lo=lo,
                    hi=hi,
                    node_lo=node_lo,
                    node_hi=node_hi,
                    own=empty,
                    ghost=empty,
                )
            )
        return BlockPlan(
            axis=self.axis,
            halo_a=self.halo_a,
            field_margin_a=self.field_margin_a,
            origin=self.origin,
            spacing=self.spacing,
            shape=self.shape,
            n_lipids=0,
            blocks=tuple(strips),
            open_ends=False,
        )

    def __len__(self) -> int:
        """Return the number of blocks."""
        return len(self.blocks)

    def __iter__(self) -> Iterator[Block]:
        """Iterate over the blocks in plan order."""
        return iter(self.blocks)

    def block_of(self, coordinate: np.ndarray) -> np.ndarray:
        """Return the slab holding each coordinate along the plan's axis.

        Args:
            coordinate (np.ndarray): ``(N,)`` coordinates along the axis, in A.

        Returns:
            np.ndarray: ``(N,)`` slab indices; the end slabs take what lies
            outside the grid.
        """
        edges = np.array(
            [block.hi for block in self.blocks[:-1]], dtype=np.float64
        )
        return np.searchsorted(
            edges, np.asarray(coordinate, dtype=np.float64), side="right"
        )

    def seam_distance(self, coordinate: np.ndarray) -> np.ndarray:
        """Distance of each coordinate to the nearest seam between two slabs.

        Args:
            coordinate (np.ndarray): ``(N,)`` coordinates along the axis, in A.

        Returns:
            np.ndarray: ``(N,)`` distances in A; ``inf`` for a plan of
            one slab.
        """
        x = np.asarray(coordinate, dtype=np.float64)
        if len(self.blocks) < 2:
            return np.full(x.shape, np.inf)
        # the nearest seam of a coordinate is a face of the slab holding it
        # (the outer faces are not seams)
        seams = np.array(
            [block.hi for block in self.blocks[:-1]], dtype=np.float64
        )
        b = np.searchsorted(seams, x, side="right")
        below = np.where(
            b > 0, np.abs(x - seams[np.maximum(b - 1, 0)]), np.inf
        )
        above = np.where(
            b < len(seams),
            np.abs(seams[np.minimum(b, len(seams) - 1)] - x),
            np.inf,
        )
        return np.minimum(below, above)

    def crop_bounds(self, block: Block) -> tuple[np.ndarray, np.ndarray]:
        """Return the node box of a block's field crop.

        Args:
            block (Block): A block of this plan.

        Returns:
            tuple[np.ndarray, np.ndarray]: ``(lo, hi)`` node index triples
            ``(i, j, k)`` with ``lo <= index < hi``.
        """
        lo = np.zeros(3, dtype=np.int64)
        hi = np.array(
            [self.shape[2], self.shape[1], self.shape[0]], dtype=np.int64
        )
        lo[self.axis], hi[self.axis] = block.node_lo, block.node_hi
        return lo, hi

    def summary(self) -> dict:
        """Return a JSON-able account of the plan.

        Returns:
            dict: The axis, the halo, the margin, the counts and, per block,
            its extent, its crop's node range and its own and ghost counts.
        """
        return {
            "axis": "xyz"[self.axis],
            "halo_a": self.halo_a,
            "field_margin_a": self.field_margin_a,
            "n_blocks": len(self.blocks),
            "n_lipids": self.n_lipids,
            "n_ghost_total": int(sum(b.n_ghost for b in self.blocks)),
            "blocks": [
                {
                    "index": b.index,
                    "lo_a": b.lo,
                    "hi_a": b.hi,
                    "node_lo": b.node_lo,
                    "node_hi": b.node_hi,
                    "n_own": b.n_own,
                    "n_ghost": b.n_ghost,
                }
                for b in self.blocks
            ],
        }


# ======================================================================
# the field crop
# ======================================================================
@dataclass(frozen=True)
class FieldCrop:
    """A distance field on a sub-box of the grid, indexed in the grid's frame.

    Reads like a :class:`~polnet.sample.membranes.field.ScalarField`
    (``values``, ``origin``, ``spacing``, ``grid_gradient``) in the crop's
    own frame, and carries the two things the engine's interpolants need
    to compute the global field's bits: the global origin and the crop's
    node offset in the global grid.

    Attributes:
        values (np.ndarray): ``(nz', ny', nx')`` the global field's values
            at the nodes ``offset + (i, j, k)``.
        global_origin (np.ndarray): ``(3,)`` the global grid's origin, in A.
        spacing (float): The grid spacing, in A.
        offset (np.ndarray): ``(3,)`` int, ``(i, j, k)`` of the crop's node
            ``(0, 0, 0)`` in the global grid.
        global_shape (tuple[int, int, int]): ``(nz, ny, nx)`` of the
            global grid.
    """

    values: np.ndarray
    global_origin: np.ndarray
    spacing: float
    offset: np.ndarray
    global_shape: tuple[int, int, int]

    @property
    def origin(self) -> np.ndarray:
        """The crop's own origin, ``global_origin + spacing * offset``."""
        return np.asarray(self.global_origin, dtype=np.float64) + float(
            self.spacing
        ) * np.asarray(self.offset, dtype=np.float64)

    @cached_property
    def grid_gradient(self) -> np.ndarray:
        """The crop's gradient, the global field's on :attr:`interior`."""
        # central differences inside, one-sided ones on the crop's faces: the
        # global field's bits everywhere but on a face that is not a face of
        # the global grid
        g_z, g_y, g_x = np.gradient(
            np.asarray(self.values, dtype=np.float64),
            self.spacing,
            edge_order=2,
        )
        return np.stack((g_x, g_y, g_z), axis=-1)

    @property
    def interior(self) -> tuple[slice, slice, slice]:
        """``(z, y, x)`` slices whose values and gradient are the global's."""
        slices = []
        for axis_zyx, n_global in zip(range(3), self.global_shape):
            axis_xyz = 2 - axis_zyx
            start, n_crop = int(self.offset[axis_xyz]), int(
                self.values.shape[axis_zyx]
            )
            lo = 0 if start == 0 else 1
            hi = n_crop if start + n_crop == n_global else n_crop - 1
            slices.append(slice(lo, hi))
        return tuple(slices)

    @classmethod
    def from_field(
        cls,
        field: ScalarField,
        lo: Sequence[int] | np.ndarray,
        hi: Sequence[int] | np.ndarray,
    ) -> "Self":
        """Crop the box ``lo <= (i, j, k) < hi`` out of a whole field.

        The field is held whole on the host. The same crop, bit for bit, that
        :func:`crop_distance_field` computes from the mesh when the global
        field does not fit. The tomogram-scale field is 4 GB in float64; its
        gradient, 12 GB, is what the crops avoid.

        Args:
            field (ScalarField): The whole distance field.
            lo (Sequence[int] | np.ndarray): ``(i, j, k)`` first node of the
                box.
            hi (Sequence[int] | np.ndarray): ``(i, j, k)`` end of the box,
                exclusive.

        Returns:
            FieldCrop: The crop, its values a copy of the field's.

        Raises:
            ValueError: If the box is empty or not inside the grid.
        """
        values = np.asarray(field.values)
        lo = np.asarray(lo, dtype=np.int64).reshape(3)
        hi = np.asarray(hi, dtype=np.int64).reshape(3)
        n_xyz = np.array(
            [values.shape[2], values.shape[1], values.shape[0]], dtype=np.int64
        )
        if (lo < 0).any() or (hi > n_xyz).any() or (hi <= lo).any():
            raise ValueError(
                f"the box {lo.tolist()}..{hi.tolist()} is not inside the grid "
                f"of {n_xyz.tolist()} nodes"
            )
        crop = np.ascontiguousarray(
            values[lo[2] : hi[2], lo[1] : hi[1], lo[0] : hi[0]],
            dtype=np.float64,
        )
        return cls(
            values=crop,
            global_origin=np.asarray(field.origin, dtype=np.float64).copy(),
            spacing=float(field.spacing),
            offset=lo.copy(),
            global_shape=tuple(int(n) for n in values.shape),
        )

    def normals_at(self, points: np.ndarray) -> np.ndarray:
        """Outward unit normals of the **global** field at points, bit for bit.

        The statements of
        :func:`~polnet.sample.membranes.field.gradient_normals_at`, with the
        node indices shifted by the crop's ``offset`` into its gradient,
        which is the global one on :attr:`interior`.

        Args:
            points (np.ndarray): ``(P, 3)`` positions in A.

        Returns:
            np.ndarray: ``(P, 3)`` unit normals.

        Raises:
            ValueError: If a point's stencil leaves the crop's interior.
        """
        gradient = self.grid_gradient
        n_z, n_y, n_x = self.global_shape
        pts = np.asarray(points, dtype=np.float64).reshape(-1, 3)
        origin = np.asarray(self.global_origin, dtype=np.float64).reshape(3)
        # the statements of ``gradient_normals_at``, in its order: fractional
        # index from the global origin, floor, clamp to the global grid, the
        # eight gathers and the three blends
        frac = (pts - origin) / float(self.spacing)
        interior = self.interior

        def _corners(
            frac_axis: np.ndarray, n: int, offset: int, span: slice
        ) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
            """Return the crop indices and the blend weight along one axis."""
            base = np.floor(frac_axis)
            lo = np.clip(base.astype(np.int64), 0, n - 1)
            hi = np.clip(base.astype(np.int64) + 1, 0, n - 1)
            weight = (frac_axis - base)[:, None]
            lo, hi = lo - offset, hi - offset
            if len(lo) and (lo.min() < span.start or hi.max() >= span.stop):
                raise ValueError(
                    "a point's stencil leaves the crop's interior: "
                    "widen the crop"
                )
            return lo, hi, weight

        i0, i1, ti = _corners(
            frac[:, 0], n_x, int(self.offset[0]), interior[2]
        )
        j0, j1, tj = _corners(
            frac[:, 1], n_y, int(self.offset[1]), interior[1]
        )
        k0, k1, tk = _corners(
            frac[:, 2], n_z, int(self.offset[2]), interior[0]
        )
        g000 = gradient[k0, j0, i0]
        g001 = gradient[k0, j0, i1]
        g010 = gradient[k0, j1, i0]
        g011 = gradient[k0, j1, i1]
        g100 = gradient[k1, j0, i0]
        g101 = gradient[k1, j0, i1]
        g110 = gradient[k1, j1, i0]
        g111 = gradient[k1, j1, i1]
        g00 = g000 * (1.0 - ti) + g001 * ti
        g01 = g010 * (1.0 - ti) + g011 * ti
        g10 = g100 * (1.0 - ti) + g101 * ti
        g11 = g110 * (1.0 - ti) + g111 * ti
        g0 = g00 * (1.0 - tj) + g01 * tj
        g1 = g10 * (1.0 - tj) + g11 * tj
        interpolated = g0 * (1.0 - tk) + g1 * tk
        return interpolated / np.linalg.norm(
            interpolated, axis=1, keepdims=True
        )


def _triangles_near_box(
    points: np.ndarray,
    triangles: np.ndarray,
    box_lo: np.ndarray,
    box_hi: np.ndarray,
    reach: float,
) -> np.ndarray:
    """Return the triangles whose bounding box is within ``reach`` of the box.

    They are the ones that meet ``[box_lo - reach, box_hi + reach]``.

    A triangle left out has every vertex, hence every centroid of its
    subdivision, more than ``reach`` away from every point of the box along
    some axis; with ``reach`` the saturation bound plus a grid spacing, no
    node of the box can read it, so the crop's distances are the
    global field's.
    """
    tri = points[triangles]
    t_lo, t_hi = tri.min(axis=1), tri.max(axis=1)
    keep = (t_hi >= box_lo - reach).all(axis=1) & (t_lo <= box_hi + reach).all(
        axis=1
    )
    return triangles[keep]


def _cpu_crop_values(
    points: np.ndarray,
    triangles: np.ndarray,
    origin: np.ndarray,
    spacing: float,
    global_shape: tuple[int, int, int],
    lo: np.ndarray,
    hi: np.ndarray,
    edge: float,
    bound: float,
) -> np.ndarray:
    """Return ``mesh_signed_distance_field``'s unsigned distances on a box.

    The box is ``lo <= (i, j, k) < hi`` and the values are the global route's
    bits.

    The node coordinates are ``origin + spacing * i`` with the **global**
    index ``i``, the near mask is the global one sliced, and the query is
    the same ``cKDTree.query`` with the same bound.
    """
    centroids = _subdivided_centroids(points, triangles, edge)
    tree = cKDTree(centroids)
    near = _near_mask(centroids, origin, spacing, global_shape, bound)
    near = near[lo[2] : hi[2], lo[1] : hi[1], lo[0] : hi[0]]
    coords = [
        origin[axis]
        + spacing * np.arange(lo[axis], hi[axis], dtype=np.float64)
        for axis in range(3)
    ]
    n_x, n_y, n_z = (int(hi[a] - lo[a]) for a in range(3))
    distance = np.full((n_z, n_y, n_x), bound, dtype=np.float64)
    planes_per_chunk = max(1, _QUERY_CHUNK // max(1, n_y * n_x))
    for k_0 in range(0, n_z, planes_per_chunk):
        k_1 = min(n_z, k_0 + planes_per_chunk)
        k, j, i = np.nonzero(near[k_0:k_1])
        if len(k) == 0:
            continue
        k += k_0
        query = np.stack((coords[0][i], coords[1][j], coords[2][k]), axis=1)
        dist, _ = tree.query(query, distance_upper_bound=bound, workers=-1)
        distance[k, j, i] = np.minimum(dist, bound)
    return distance


def _gpu_crop_values(
    points: np.ndarray,
    triangles: np.ndarray,
    origin: np.ndarray,
    spacing: float,
    global_shape: tuple[int, int, int],
    lo: np.ndarray,
    hi: np.ndarray,
    edge: float,
    bound: float,
    negative: np.ndarray,
    device: str | None = None,
) -> np.ndarray:
    """Return the signed distances of the box on the GPU route.

    One ``field_gpu._FieldEngine`` over the box's nodes.
    """
    from . import field_gpu  # lazy: the CPU route never imports it

    wp, kernels = field_gpu._warp()
    dev = wp.get_device(field_gpu.DEVICE if device is None else device)
    engine = field_gpu._FieldEngine(
        wp,
        kernels,
        dev,
        points,
        triangles,
        edge,
        origin,
        spacing,
        global_shape,
        bound,
    )
    n_x, n_y, n_z = (int(hi[a] - lo[a]) for a in range(3))
    out = np.empty((n_z, n_y, n_x), dtype=np.float64)
    planes = max(1, field_gpu._NODE_CHUNK // max(1, n_y * n_x))
    for k_0 in range(0, n_z, planes):
        k_1 = min(n_z, k_0 + planes)
        box_lo = np.array([lo[0], lo[1], lo[2] + k_0], dtype=np.int64)
        box_hi = np.array([hi[0], hi[1], lo[2] + k_1], dtype=np.int64)
        out[k_0:k_1] = engine.box_distances(box_lo, box_hi, negative[k_0:k_1])
    del engine
    return out


def crop_distance_field(
    shape: ScalarField,
    lo: Sequence[int] | np.ndarray,
    hi: Sequence[int] | np.ndarray,
    *,
    edge_a: float = DEFAULT_MESH_EDGE_A,
    bound_a: float = DEFAULT_MESH_BOUND_A,
    backend: str = "cpu",
    mesh: tuple[np.ndarray, np.ndarray] | None = None,
    quantise: bool = True,
    device: str | None = None,
) -> FieldCrop:
    """Return the production distance field on a sub-box of the grid.

    What :func:`~polnet.sample.membranes.lipids.build_distance_field` gives
    on the whole grid of the shape field, restricted to the box
    ``lo <= (i, j, k) < hi`` **bit for bit**. The gradient the crop then
    computes is the global field's at every node of the crop's
    :attr:`~FieldCrop.interior`.

    Args:
        shape (ScalarField): The shape field on the whole grid,
            negative inside.
        lo (Sequence[int] | np.ndarray): ``(i, j, k)`` first node of the box.
        hi (Sequence[int] | np.ndarray): ``(i, j, k)`` end of the box,
            exclusive.
        edge_a (float): Target longest edge of a sub-triangle, in A, as
            in ``mesh_signed_distance_field``.
        bound_a (float): Saturation distance in A, as
            in ``mesh_signed_distance_field``.
        backend (str): ``"cpu"`` or ``"gpu"``. The GPU route must be
            available: the caller checks ``field_gpu.unavailable_reason``.
        mesh (tuple[np.ndarray, np.ndarray] | None): ``(points, triangles)``
            of ``marching_cubes(shape, 0.0)``, or ``None`` to mesh here.
        quantise (bool): Round the values through float32, as the production
            field is.
        device (str | None): The CUDA device of the GPU route; ``None``
            takes the backend's default, ``field_gpu.DEVICE``.

    Returns:
        FieldCrop: The signed distances of the box, in A, float64.

    Raises:
        ValueError: If ``edge_a`` or ``bound_a`` is not strictly positive,
            the backend is unknown, the box is empty or not inside the grid,
            or the shape field has no zero level set on its grid.
    """
    edge, bound = float(edge_a), float(bound_a)
    if not edge > 0.0:
        raise ValueError(f"edge_a must be > 0, got {edge}")
    if not bound > 0.0:
        raise ValueError(f"bound_a must be > 0, got {bound}")
    if backend not in ("cpu", "gpu"):
        raise ValueError(f"backend must be 'cpu' or 'gpu', got {backend!r}")
    values = np.asarray(shape.values)
    global_shape = tuple(int(n) for n in values.shape)
    origin = np.asarray(shape.origin, dtype=np.float64).reshape(3)
    spacing = float(shape.spacing)
    lo = np.asarray(lo, dtype=np.int64).reshape(3)
    hi = np.asarray(hi, dtype=np.int64).reshape(3)
    n_xyz = np.array(
        [global_shape[2], global_shape[1], global_shape[0]], dtype=np.int64
    )
    if (lo < 0).any() or (hi > n_xyz).any() or (hi <= lo).any():
        raise ValueError(
            f"the box {lo.tolist()}..{hi.tolist()} is not inside the grid of "
            f"{n_xyz.tolist()} nodes"
        )
    # the mid-surface of the whole grid: the mesh may come from the caller,
    # built once for every block
    if mesh is None:
        mesh = marching_cubes(shape, 0.0)
    points, triangles = mesh
    if len(triangles) == 0:
        raise ValueError(
            "shape field has no zero level set on its grid: nothing to "
            "measure a distance to (check the sign convention, f < 0 inside)"
        )
    box_lo = origin + spacing * lo.astype(np.float64)
    box_hi = origin + spacing * (hi - 1).astype(np.float64)
    # only the triangles that can reach a node of the box, whose nodes then
    # take their distance with the global index arithmetic
    near_triangles = _triangles_near_box(
        points, triangles, box_lo, box_hi, bound + spacing
    )
    crop = values[lo[2] : hi[2], lo[1] : hi[1], lo[0] : hi[0]]
    negative = crop < 0.0
    if len(near_triangles) == 0:
        distance = np.where(negative, -bound, bound)
    elif backend == "gpu":
        distance = _gpu_crop_values(
            points,
            near_triangles,
            origin,
            spacing,
            global_shape,
            lo,
            hi,
            edge,
            bound,
            negative,
            device,
        )
    else:
        unsigned = _cpu_crop_values(
            points,
            near_triangles,
            origin,
            spacing,
            global_shape,
            lo,
            hi,
            edge,
            bound,
        )
        distance = np.where(negative, -1.0, 1.0) * unsigned
    if quantise:
        distance = np.asarray(distance, dtype=np.float32).astype(np.float64)
    return FieldCrop(
        values=np.ascontiguousarray(distance, dtype=np.float64),
        global_origin=origin.copy(),
        spacing=spacing,
        offset=lo.copy(),
        global_shape=global_shape,
    )


# ======================================================================
# the whole field by slabs
# ======================================================================
#: Device memory, in bytes, the engine of one slab of the distance field may
#: take (:func:`distance_field_by_slabs`,
#: :func:`~polnet.sample.membranes.field_gpu.engine_device_bytes`). The
#: tomogram-scale field (1000 x 1000 x 500 nodes, 425 M centroids) held whole
#: is a 22.7 GiB hash grid, beyond a 24 GB card with its context.
DEFAULT_FIELD_SLAB_BYTES = 4 * 2**30

#: Nodes of the grid contoured at once when :func:`distance_field_by_slabs`
#: meshes the mid-surface piece by piece (whole planes across the slab axis):
#: the piece's float64 copy and VTK's own copy of it are the transient host
#: memory, and a slab's mesh carries at most one piece beyond its reach on each
#: side.
FIELD_MESH_PIECE_NODES = 1 << 22


def _grid_axis(shape: Sequence[int], axis: int | None) -> tuple[int, int]:
    """Return ``(axis, n_axis)``: the slab axis and its node count.

    The axis is the given one or the grid's longest (the first of equals).
    """
    n_xyz = (int(shape[2]), int(shape[1]), int(shape[0]))
    axis = int(np.argmax(n_xyz)) if axis is None else int(axis)
    if axis not in (0, 1, 2):
        raise ValueError(f"axis must be 0, 1 or 2, got {axis}")
    return axis, n_xyz[axis]


def _balanced_bounds(
    cumulative: np.ndarray, n_slabs: int, n_axis: int
) -> np.ndarray:
    """Return node indices cutting the axis into slabs of about equal counts.

    The result is ``(n_slabs + 1,)``, strictly increasing.

    ``cumulative[p]`` is the count in the planes of cells before ``p``; a
    cut at node ``p`` leaves the planes before it to the slab below.
    """
    targets = float(cumulative[-1]) * np.arange(1, n_slabs) / n_slabs
    bounds = np.concatenate(
        [[0], np.searchsorted(cumulative, targets, side="left"), [n_axis]]
    ).astype(np.int64)
    for k in range(1, n_slabs):
        bounds[k] = max(bounds[k], bounds[k - 1] + 1)
    for k in range(n_slabs - 1, 0, -1):
        bounds[k] = min(bounds[k], bounds[k + 1] - 1)
    return bounds


@dataclass(frozen=True)
class FieldSlabPlan:
    """The slabs :func:`distance_field_by_slabs` builds the field in.

    Node ranges along one axis that partition the grid's nodes, so each
    node is computed once. A node's distance depends only on the triangles
    of the mid-surface within ``bound + spacing`` of it
    (:func:`crop_distance_field`), so a slab's engine needs the centroids
    of the triangles in its own planes of cells and in ``reach_planes``
    planes beyond each face, never the whole mesh's. The counts are those
    of the planes a slab reads, an upper bound of what its engine holds.

    Attributes:
        axis (int): ``0``, ``1`` or ``2`` for ``x``, ``y``, ``z``.
        bounds (np.ndarray): ``(n + 1,)`` node indices along the axis,
            ``0 = bounds[0] < ... < bounds[n] = n_axis``: slab ``s`` holds
            the nodes ``bounds[s] <= index < bounds[s + 1]``.
        shape (tuple[int, int, int]): ``(nz, ny, nx)`` of the grid.
        reach_planes (int): Planes of cells beyond a slab's faces whose
            triangles it reads: ``ceil((bound + spacing) / spacing) + 1``
            (one plane of slack for a triangle lying in the face between
            two cells).
        n_centroids (np.ndarray): ``(n,)`` centroids per slab, in the planes
            it reads.
        n_triangles (np.ndarray): ``(n,)`` triangles per slab, in the planes
            it reads.
        device_bytes (np.ndarray): ``(n,)`` the engine's device memory for
            them, in bytes
            (:func:`~polnet.sample.membranes.field_gpu.engine_device_bytes`).
        budget_bytes (int): The budget the plan was made for, in bytes.
    """

    axis: int
    bounds: np.ndarray
    shape: tuple[int, int, int]
    reach_planes: int
    n_centroids: np.ndarray
    n_triangles: np.ndarray
    device_bytes: np.ndarray
    budget_bytes: int

    @classmethod
    def from_planes(
        cls,
        centroids: np.ndarray,
        triangles: np.ndarray,
        shape: Sequence[int],
        axis: int,
        reach_planes: int,
        budget_bytes: int,
    ) -> "Self":
        """Find the fewest centroid-balanced slabs whose engines fit a budget.

        The axis is cut at the quantiles of the centroids for 1, 2, ... slabs
        until the largest slab fits, so a slab that does not fit is split
        further. When no cut fits (the planes about the densest node alone
        exceed the budget along this axis) the plan whose largest slab is
        smallest is returned, the fewest slabs among equals; :attr:`fits`
        says which.

        Args:
            centroids (np.ndarray): ``(n_axis - 1,)`` centroids per plane of
                cells along ``axis``; plane ``p`` lies between the nodes
                ``p`` and ``p + 1``.
            triangles (np.ndarray): ``(n_axis - 1,)`` triangles per plane
                of cells.
            shape (Sequence[int]): ``(nz, ny, nx)`` of the grid.
            axis (int): The slab axis, ``0``, ``1`` or ``2``.
            reach_planes (int): Planes of cells beyond a slab's faces whose
                triangles it reads.
            budget_bytes (int): Device memory a slab's engine may take,
                in bytes.

        Returns:
            FieldSlabPlan: The plan.

        Raises:
            ValueError: If the counts do not have ``n_axis - 1`` entries, or
                ``axis`` is not 0, 1 or 2.
        """
        # pylint: disable-next=import-outside-toplevel
        from .field_gpu import engine_device_bytes

        shape = tuple(int(n) for n in shape)
        _, n_axis = _grid_axis(shape, axis)
        centroids = np.asarray(centroids, dtype=np.int64)
        triangles = np.asarray(triangles, dtype=np.int64)
        if len(centroids) != max(n_axis - 1, 0) or len(triangles) != len(
            centroids
        ):
            raise ValueError(
                f"expected {max(n_axis - 1, 0)} planes of counts, got "
                f"{len(centroids)} / {len(triangles)}"
            )
        cum_c = np.concatenate([[0], np.cumsum(centroids)])
        cum_t = np.concatenate([[0], np.cumsum(triangles)])
        n_cells, reach = len(centroids), int(reach_planes)
        best = None
        for n_slabs in range(1, max(n_axis, 1) + 1):
            bounds = _balanced_bounds(cum_c, n_slabs, n_axis)
            first = np.maximum(bounds[:-1] - reach, 0)
            stop = np.minimum(bounds[1:] + reach, n_cells)
            n_c, n_t = cum_c[stop] - cum_c[first], cum_t[stop] - cum_t[first]
            nbytes = np.array(
                [engine_device_bytes(c, t, shape) for c, t in zip(n_c, n_t)],
                dtype=np.int64,
            )
            plan = cls(
                axis=int(axis),
                bounds=bounds,
                shape=shape,
                reach_planes=reach,
                n_centroids=n_c,
                n_triangles=n_t,
                device_bytes=nbytes,
                budget_bytes=int(budget_bytes),
            )
            if plan.fits:
                return plan
            if best is None or nbytes.max() < best.device_bytes.max():
                best = plan
        return best

    def __len__(self) -> int:
        """Return the number of slabs."""
        return len(self.bounds) - 1

    @property
    def fits(self) -> bool:
        """Whether every slab's engine fits the budget."""
        return bool((self.device_bytes <= self.budget_bytes).all())

    def crop_bounds(self, s: int) -> tuple[np.ndarray, np.ndarray]:
        """Return the node box of a slab.

        Args:
            s (int): Index of the slab.

        Returns:
            tuple[np.ndarray, np.ndarray]: ``(lo, hi)`` node index triples
            ``(i, j, k)`` with ``lo <= index < hi``.
        """
        lo = np.zeros(3, dtype=np.int64)
        hi = np.array(
            [self.shape[2], self.shape[1], self.shape[0]], dtype=np.int64
        )
        lo[self.axis], hi[self.axis] = self.bounds[s], self.bounds[s + 1]
        return lo, hi

    def cell_planes(self, s: int) -> tuple[int, int]:
        """Return the cell planes along the axis whose triangles a slab reads.

        Args:
            s (int): Index of the slab.

        Returns:
            tuple[int, int]: ``(first, stop)`` with ``first <= plane < stop``.
        """
        n_cells = (self.shape[2], self.shape[1], self.shape[0])[self.axis] - 1
        return (
            int(max(self.bounds[s] - self.reach_planes, 0)),
            int(min(self.bounds[s + 1] + self.reach_planes, n_cells)),
        )

    def summary(self) -> dict:
        """Return a JSON-able account of the plan.

        Returns:
            dict: The axis, the budget, the reach, whether the plan fits and,
            per slab, its node range, its counts and its device bytes.
        """
        return {
            "axis": "xyz"[self.axis],
            "n_slabs": len(self),
            "budget_bytes": int(self.budget_bytes),
            "reach_planes": int(self.reach_planes),
            "fits": self.fits,
            "slabs": [
                {
                    "node_lo": int(self.bounds[s]),
                    "node_hi": int(self.bounds[s + 1]),
                    "n_centroids": int(self.n_centroids[s]),
                    "n_triangles": int(self.n_triangles[s]),
                    "device_bytes": int(self.device_bytes[s]),
                }
                for s in range(len(self))
            ],
        }


def _mesh_pieces(
    shape: ScalarField, axis: int, n_axis: int, edge: float, piece_nodes: int
) -> tuple[
    list[tuple[int, int, np.ndarray, np.ndarray]], np.ndarray, np.ndarray
]:
    """Return the zero level set meshed piece by piece along ``axis``.

    Returned with its centroid and triangle counts per plane of cells.

    Piece ``(c0, c1, points, triangles)`` holds the whole grid's triangles
    of the planes of cells ``c0 <= p < c1`` (``marching_cubes`` on the
    nodes ``c0..c1`` in whole-grid indices: every triangle of the grid is
    in exactly one piece, bit for bit); a triangle's plane is that of its
    vertices' mean, clipped to its piece, and it counts the
    ``4 ** level`` centroids of its midpoint
    subdivision (``field_gpu._subdivision_levels``).
    """
    # pylint: disable-next=import-outside-toplevel
    from .field_gpu import _subdivision_levels

    n_cells = max(n_axis - 1, 0)
    centroids = np.zeros(n_cells, dtype=np.int64)
    triangles = np.zeros(n_cells, dtype=np.int64)
    n_xyz = np.array(shape.values.shape[::-1], dtype=np.int64)
    plane_nodes = int(np.prod(n_xyz)) // max(int(n_xyz[axis]), 1)
    step = max(1, int(piece_nodes) // max(plane_nodes, 1))
    origin, spacing = float(
        np.asarray(shape.origin, dtype=np.float64)[axis]
    ), float(shape.spacing)
    pieces = []
    for c0 in range(0, n_cells, step):
        c1 = min(n_cells, c0 + step)
        lo, hi = np.zeros(3, dtype=np.int64), n_xyz.copy()
        lo[axis], hi[axis] = c0, c1 + 1
        points, tri = marching_cubes(shape, 0.0, box=(lo, hi))
        if len(tri) == 0:
            continue
        plane = np.floor(
            (points[:, axis][tri].mean(axis=1) - origin) / spacing
        ).astype(np.int64)
        plane = np.clip(plane, c0, c1 - 1) - c0
        counts = 4 ** _subdivision_levels(points, tri, edge)
        centroids[c0:c1] += np.bincount(
            plane, weights=counts, minlength=c1 - c0
        ).astype(np.int64)
        triangles[c0:c1] += np.bincount(plane, minlength=c1 - c0)
        pieces.append((c0, c1, points, tri))
    return pieces, centroids, triangles


def distance_field_by_slabs(
    shape: ScalarField,
    *,
    edge_a: float = DEFAULT_MESH_EDGE_A,
    bound_a: float = DEFAULT_MESH_BOUND_A,
    budget_bytes: int | None = None,
    axis: int | None = None,
    backend: str = "gpu",
    device: str | None = None,
    piece_nodes: int = FIELD_MESH_PIECE_NODES,
) -> tuple[ScalarField, FieldSlabPlan]:
    """Return the mesh distance field of the whole grid, built slab by slab.

    The GPU route of the field,
    :func:`~polnet.sample.membranes.field_gpu.mesh_signed_distance_field_gpu`:
    held whole, the tomogram-scale field (500 M nodes, 425 M centroids) is
    a 22.7 GiB hash grid, beyond a 24 GB card. Here no engine holds more
    than one slab's centroids: the zero level set is meshed piece by piece
    along the slab axis, the axis is cut into the fewest slabs whose
    engines fit ``budget_bytes`` (:class:`FieldSlabPlan`), and every slab
    is :func:`crop_distance_field` of its own nodes. Every node is the
    whole grid's field **bit for bit**; a field small enough is one slab.
    A plan that does not fit the budget runs all the same, with a warning.

    Args:
        shape (ScalarField): The shape field on the whole grid,
            negative inside.
        edge_a (float): Target longest edge of a sub-triangle, in A, as
            in ``mesh_signed_distance_field``.
        bound_a (float): Saturation distance in A, as
            in ``mesh_signed_distance_field``.
        budget_bytes (int | None): Device memory a slab's engine may take,
            in bytes; ``None`` takes :data:`DEFAULT_FIELD_SLAB_BYTES`.
        axis (int | None): The slab axis; ``None`` takes the grid's longest.
        backend (str): ``"gpu"``, the route this serves, or ``"cpu"``, the
            same slabs on the CPU route with the same bits.
        device (str | None): The CUDA device; ``None`` takes the
            backend's default.
        piece_nodes (int): Nodes per piece of the
            meshing (:data:`FIELD_MESH_PIECE_NODES`).

    Returns:
        tuple[ScalarField, FieldSlabPlan]: ``(field, plan)``: the signed
        distance field in A, float64 and unquantised, on the grid of
        ``shape``, as ``mesh_signed_distance_field`` returns it, and the
        plan it was built by.

    Raises:
        ValueError: If ``edge_a`` or ``bound_a`` is not strictly positive,
            the backend or the axis is unknown, or the shape field has no
            zero level set on its grid.
    """
    edge, bound = float(edge_a), float(bound_a)
    if not edge > 0.0:
        raise ValueError(f"edge_a must be > 0, got {edge}")
    if not bound > 0.0:
        raise ValueError(f"bound_a must be > 0, got {bound}")
    if backend not in ("cpu", "gpu"):
        raise ValueError(f"backend must be 'cpu' or 'gpu', got {backend!r}")
    budget = (
        DEFAULT_FIELD_SLAB_BYTES if budget_bytes is None else int(budget_bytes)
    )
    t_0 = time.perf_counter()
    values = np.asarray(shape.values)
    grid_shape = tuple(int(n) for n in values.shape)
    origin = np.asarray(shape.origin, dtype=np.float64).reshape(3)
    spacing = float(shape.spacing)
    axis, n_axis = _grid_axis(grid_shape, axis)
    # 1. the zero level set meshed piece by piece along the slab axis (the
    # whole grid's triangles bit for bit) and the centroids of their midpoint
    # subdivision counted per plane of cells
    pieces, centroids, triangles = _mesh_pieces(
        shape, axis, n_axis, edge, piece_nodes
    )
    if not pieces:
        raise ValueError(
            "shape field has no zero level set on its grid: nothing to "
            "measure a distance to (check the sign convention, f < 0 inside)"
        )
    t_mesh = time.perf_counter() - t_0
    reach_planes = int(math.ceil((bound + spacing) / spacing)) + 1
    # 2. the fewest slabs, balanced by centroids, whose engines fit the budget
    plan = FieldSlabPlan.from_planes(
        centroids, triangles, grid_shape, axis, reach_planes, budget
    )
    if not plan.fits:
        logger.warning(
            "Lipid distance field: the largest of %d slab(s) along %s needs "
            "%.2f GiB of device memory, over the budget of %.2f GiB (the "
            "planes about the densest node exceed it along this axis).",
            len(plan),
            "xyz"[axis],
            plan.device_bytes.max() / 2**30,
            budget / 2**30,
        )
    # 3. every slab is the crop of its own nodes on the triangles of the pieces
    # it reads (its own hash grid of the centroids within reach, never the
    # whole mesh's), written into the whole field on the host. The bits are
    # the whole grid's: the engine holds every centroid within the bound of
    # the slab's nodes, the nearest distance is a minimum, which no order of
    # the centroids changes, and the nodes take their coordinates from the
    # whole grid's indices
    out = np.empty(grid_shape, dtype=np.float64)
    for s in range(len(plan)):
        lo, hi = plan.crop_bounds(s)
        first, stop = plan.cell_planes(s)
        read = [
            piece for piece in pieces if piece[0] < stop and piece[1] > first
        ]
        target = [slice(None)] * 3
        target[2 - axis] = slice(int(lo[axis]), int(hi[axis]))
        target = tuple(target)
        if not read:
            # no triangle in the planes the slab reads: every node reads the
            # saturated value, signed
            out[target] = np.where(values[target] < 0.0, -bound, bound)
            continue
        offsets = np.cumsum([0] + [len(piece[2]) for piece in read[:-1]])
        mesh = (
            np.concatenate([piece[2] for piece in read]),
            np.concatenate(
                [piece[3] + offset for piece, offset in zip(read, offsets)]
            ),
        )
        out[target] = crop_distance_field(
            shape,
            lo,
            hi,
            edge_a=edge,
            bound_a=bound,
            backend=backend,
            mesh=mesh,
            quantise=False,
            device=device,
        ).values
        logger.debug(
            "Lipid distance field slab %d/%d (nodes %d..%d along %s): at most "
            "%d centroids, %.2f GiB of device memory.",
            s + 1,
            len(plan),
            lo[axis],
            hi[axis] - 1,
            "xyz"[axis],
            plan.n_centroids[s],
            plan.device_bytes[s] / 2**30,
        )
    logger.info(
        "Lipid distance field on %s by %d slab(s) along %s: %d triangles, %d "
        "centroids (at most %d in a slab with its reach), %d nodes; at most "
        "%.2f GiB of device memory per slab (budget %.2f GiB); meshed in "
        "%.1f s, %.1f s.",
        _device_name(backend, device),
        len(plan),
        "xyz"[axis],
        int(triangles.sum()),
        int(centroids.sum()),
        int(plan.n_centroids.max()),
        values.size,
        plan.device_bytes.max() / 2**30,
        budget / 2**30,
        t_mesh,
        time.perf_counter() - t_0,
    )
    return ScalarField(values=out, origin=origin.copy(), spacing=spacing), plan


def _device_name(backend: str, device: str | None) -> str:
    """Return the name the log gives the device a backend runs on."""
    if backend == "cpu":
        return "the CPU"
    from . import field_gpu  # pylint: disable=import-outside-toplevel

    wp, _ = field_gpu._warp()
    return wp.get_device(field_gpu.DEVICE if device is None else device).name


# ======================================================================
# the Poisson-disk sampling by blocks
# ======================================================================
#: Width of the candidate margin beyond a slab's forward seam, in units of the
#: elimination's cut-off ``r_max``: the candidates there take part in the
#: elimination (so the slab's own candidates next to the seam see a full
#: neighbourhood, as the global sampler's do) and are discarded afterwards
#: (the next slab samples that region itself). The weights vanish beyond
#: ``r_max``; three cut-offs keep the margin's own one-sided edge away from
#: the slab.
SAMPLE_MARGIN_R = 3.0

#: Upper bound of the per-block seeds drawn from a leaflet's seed.
_BLOCK_SEED_RANGE = 2**63


def sample_by_blocks(
    mesh: tuple[np.ndarray, np.ndarray],
    plan: BlockPlan,
    target_spacing: float,
    *,
    seed: int | None = None,
    oversample: int = DEFAULT_OVERSAMPLE,
    margin_r: float = SAMPLE_MARGIN_R,
) -> tuple[np.ndarray, np.ndarray]:
    """Blue-noise sampling of a mesh slab by slab.

    The elimination of the global sampler
    (:class:`~polnet.sample.membranes.sampling.PoissonDiskSampler`), whose
    neighbourhood graph is the host-memory peak of the placement (5 GB per
    million lipids), run per slab of the plan in order along the axis. A
    slab's target is the hexagonal-packing count of the area of the
    triangles whose centroid lies in it, so the slab targets add up to the
    global one. The points accepted in the previous slab within ``r_max``
    of the seam enter as a **fixed prefix**: they crowd the candidates next
    to them and are never eliminated. ``r_max`` is the global sampler's
    (twice the disk radius of one point in the whole mesh's area), one
    value for every slab.

    The prefix leaves one signature at a seam: the candidates next to it
    are eliminated a little more than the interior's. Measured in 2.5 A
    bins on the 1 M sphere (4 slabs, seeds 42-44): 7 % fewer points in the
    first 5 A above every seam than 50-60 A away, 2 % in the 2.5 A on
    either side of that; the mean of the selection's overlap in the first
    10 A below and above a seam 3 % under the interior's, with or without
    the seam dither; after the packing that mean is the interior's within
    its noise (1 %) and 4 % fewer points remain 2.5-5 A above the seam.
    The selection's seam dither
    (:func:`~polnet.sample.membranes.tiled.seam_dither`) does not touch
    it: it deals the sites, it does not move them.

    Args:
        mesh (tuple[np.ndarray, np.ndarray]): ``(points, triangles)`` of the
            whole leaflet's iso-surface, in A.
        plan (BlockPlan): The slabs; its lipids are not read.
        target_spacing (float): Target nearest-neighbour spacing in A.
        seed (int | None): Seeds the candidate draws, one child seed per
            slab; ``None`` draws fresh entropy.
        oversample (int): Candidates per target point, as in the
            global sampler.
        margin_r (float): Width of the candidate margin beyond a slab's
            forward seam, in units of ``r_max`` (:data:`SAMPLE_MARGIN_R`).

    Returns:
        tuple[np.ndarray, np.ndarray]: ``(points, block)``: the ``(N, 3)``
        sampled points in slab-major order, in candidate order within a
        slab, and the ``(N,)`` index of each point's slab. Both are empty
        when the mesh has no area or the target count rounds to zero.

    Raises:
        ValueError: If ``target_spacing`` is not strictly positive, on a
            mesh with area: one without area returns empty before the
            spacing is read.
    """
    vertices, triangles = mesh
    vertices = np.asarray(vertices, dtype=np.float64)
    triangles = np.asarray(triangles, dtype=np.int64)
    empty = np.empty((0, 3), dtype=np.float64), np.zeros(0, dtype=np.int64)
    area = mesh_area((vertices, triangles))
    if not area > 0.0:
        return empty
    n_target = int(round(target_count_for_spacing(area, target_spacing)))
    if n_target < 1:
        return empty
    r_max = 2.0 * float(np.sqrt(area / (np.pi * n_target)))
    margin = float(margin_r) * r_max
    axis, n_blocks = plan.axis, len(plan)
    seeds = np.random.default_rng(seed).integers(
        0, _BLOCK_SEED_RANGE, size=n_blocks
    )
    areas = triangle_areas(vertices, triangles)
    coordinate = vertices[triangles][:, :, axis]
    centroid = coordinate.mean(axis=1)
    t_lo, t_hi = coordinate.min(axis=1), coordinate.max(axis=1)
    del coordinate
    accepted, blocks = [], []
    previous = np.empty((0, 3), dtype=np.float64)
    for b, block in enumerate(plan):
        lo = -np.inf if b == 0 else block.lo
        hi = np.inf if b == n_blocks - 1 else block.hi
        forward = 0.0 if b == n_blocks - 1 else margin
        # the slab's target: the area of the triangles whose centroid lies in
        # it, so that every triangle counts for one slab
        in_slab = (centroid >= lo) & (centroid < hi)
        n_keep = int(
            round(
                target_count_for_spacing(
                    float(areas[in_slab].sum()), target_spacing
                )
            )
        )
        # candidates over the triangles that meet the slab, the cut-off before
        # it and the forward margin beyond it (one seed per slab), kept where
        # they fall in the slab or the margin
        near = (t_hi >= lo - r_max) & (t_lo < hi + forward)
        points_b = np.empty((0, 3), dtype=np.float64)
        if n_keep >= 1 and near.any():
            sub_area = float(areas[near].sum())
            n_candidates = int(oversample) * int(
                round(target_count_for_spacing(sub_area, target_spacing))
            )
            candidates = sample_faces(
                (vertices, triangles[near]), n_candidates, seed=int(seeds[b])
            )
            x = candidates[:, axis]
            candidates = candidates[(x >= lo) & (x < hi + forward)]
            # the margin's candidates are eliminated like the slab's own but
            # do not count towards the target and are discarded afterwards
            eligible = candidates[:, axis] < hi
            # the previous slab's points within the cut-off of the seam, the
            # fixed prefix: no point of this slab survives closer to them than
            # the elimination allows, and the seam is sampled as the interior
            ghosts = previous[previous[:, axis] >= lo - r_max]
            n_ghost = len(ghosts)
            if int(eligible.sum()) <= n_keep:
                points_b = candidates[eligible]
            else:
                stack = np.concatenate([ghosts, candidates])
                fixed = np.concatenate(
                    [
                        np.ones(n_ghost, dtype=bool),
                        np.zeros(len(candidates), dtype=bool),
                    ]
                )
                eligible_all = np.concatenate(
                    [np.zeros(n_ghost, dtype=bool), eligible]
                )
                survivors = eliminate_with_prefix(
                    stack, n_keep, r_max, fixed, eligible_all
                )
                survivors = survivors[eligible_all[survivors]]
                points_b = stack[survivors]
        logger.debug(
            "Block sampling: slab %d, target %d, %d points%s.",
            b,
            n_keep,
            len(points_b),
            (
                ""
                if b == 0
                else (
                    f", {len(previous[previous[:, axis] >= lo - r_max])} "
                    "fixed ghosts"
                )
            ),
        )
        accepted.append(points_b)
        blocks.append(np.full(len(points_b), b, dtype=np.int64))
        previous = points_b
    return np.concatenate(accepted), np.concatenate(blocks)


def sample_leaflet_by_blocks(
    distance_field: ScalarField,
    isovalue: float,
    plan: BlockPlan,
    target_spacing: float,
    seed: int,
    anchor_shift: float = 0.0,
    *,
    oversample: int = DEFAULT_OVERSAMPLE,
    mesh: tuple[np.ndarray, np.ndarray] | None = None,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, float]:
    """Sample one leaflet by blocks, with its tail directions.

    The steps of ``placement._sample_leaflet``: the iso-surface meshed on
    the whole grid at ``isovalue``, sampled at ``target_spacing``
    (:func:`sample_by_blocks`), the tail axis ``-sign(d) grad d`` and the
    ``anchor_shift`` push along the normal. The normals are read slab by
    slab off the block's field crop (:meth:`FieldCrop.normals_at`): the
    global gradient's bits without the global gradient's memory.

    Args:
        distance_field (ScalarField): The whole distance field, held on
            the host.
        isovalue (float): The level set to sample, in A; its sign says on
            which side of the mid-surface the leaflet lies.
        plan (BlockPlan): The slabs; its lipids are not read.
        target_spacing (float): Target nearest-neighbour spacing in A.
        seed (int): Seeds the candidate draws.
        anchor_shift (float): Distance in A to push each sampled point
            further from the mid-surface, along
            ``sign(isovalue) * grad d``.
        oversample (int): Candidates per target point.
        mesh (tuple[np.ndarray, np.ndarray] | None): ``(points, triangles)``
            of ``marching_cubes(distance_field, isovalue)`` when the caller
            meshed already (to size the plan); ``None`` meshes here.

    Returns:
        tuple[np.ndarray, np.ndarray, np.ndarray, float]: ``(points,
        tail_axes, block, mesh_area)``: the ``(N, 3)`` anchors in slab-major
        order, their ``(N, 3)`` signed unit tail directions, the ``(N,)``
        slab of each point and the meshed area of the sampled iso-surface in
        A^2 (zero, with empty arrays, when the iso-surface is empty).

    Raises:
        ValueError: If ``target_spacing`` is not strictly positive, on an
            iso-surface with area (an empty one returns before the spacing
            is read), or if a point's stencil leaves its block's field crop.
    """
    if mesh is None:
        mesh = marching_cubes(distance_field, isovalue)
    area = mesh_area(mesh)
    empty = np.empty((0, 3), dtype=np.float64)
    if not area > 0.0:
        return empty, empty.copy(), np.zeros(0, dtype=np.int64), 0.0
    points, block = sample_by_blocks(
        mesh, plan, target_spacing, seed=seed, oversample=oversample
    )
    del mesh
    if len(points) == 0:
        return empty, empty.copy(), block, area
    normals = np.empty_like(points)
    for b, blk in enumerate(plan):
        rows = block == b
        if not rows.any():
            continue
        lo, hi = plan.crop_bounds(blk)
        normals[rows] = FieldCrop.from_field(
            distance_field, lo, hi
        ).normals_at(points[rows])
    outward = np.sign(isovalue)
    if anchor_shift:
        points = points + (outward * float(anchor_shift)) * normals
    return points, -outward * normals, block, area


__all__ = [
    "DEFAULT_FIELD_MARGIN_A",
    "DEFAULT_FIELD_SLAB_BYTES",
    "DEFAULT_HALO_A",
    "FIELD_MESH_PIECE_NODES",
    "SAMPLE_MARGIN_R",
    "STENCIL_NODES",
    "Block",
    "BlockPlan",
    "FieldCrop",
    "FieldSlabPlan",
    "crop_distance_field",
    "distance_field_by_slabs",
    "sample_by_blocks",
    "sample_leaflet_by_blocks",
]
