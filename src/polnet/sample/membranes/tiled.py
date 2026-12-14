"""Lipid placement by blocks: selection, relaxation and records slab by slab.

Runs the stages of the lipid placement over the slabs of a
:class:`~polnet.sample.membranes.tiling.BlockPlan`.
``lipids.place_lipids`` routes a membrane here when ``MB_LIPID_TILING`` is
``on``, or ``auto`` (the default) with the GPU packing and an estimated
lipid count over the packing's cap; every other membrane takes the global
path. All lengths are in A.

* :class:`TilingParams`: the ``MB_LIPID_TILING`` / ``MB_LIPID_TILE_*``
  knobs and the decision to tile.
* :func:`seam_dither`, :func:`select_leaflet_by_blocks`: the selection in
  context, one GPU selection engine per block.
* :func:`relax_by_blocks`, :func:`pack_leaflets_by_blocks`: the rigid
  relaxation in rounds over the blocks with frozen ghosts, and its record.
* :func:`block_lipid_stats`, :func:`seam_profile`: per-lipid statistics,
  stratified by the distance to the nearest seam.
* :func:`estimate_lipid_count`, :func:`place_bilayer_by_blocks`,
  :func:`place_lipids_by_blocks`: the placement end to end.
"""

from __future__ import annotations

import gc
import logging
import math
import time
from collections.abc import Callable, Sequence
from dataclasses import asdict, dataclass, fields
from typing import TYPE_CHECKING

import numpy as np

from .field import marching_cubes
from .lipid import DEFAULT_OFFSET_A, Lipid
from .packing import (
    DEFAULT_MAX_LIPIDS,
    LEAFLET_INNER,
    LEAFLET_OUTER,
    PackingParams,
)
from .placement import (
    BilayerPlacement,
    LeafletPlacement,
    _conformer_generator,
    finite_normal_mask,
    posed_atoms,
)
from .sampling import (
    DEFAULT_AREA_PER_LIPID_A2,
    DEFAULT_OVERSAMPLE,
    mesh_area,
    spacing_from_area_per_lipid,
    target_count_for_spacing,
)
from .selection import ensemble_arrays
from .tiling import (
    DEFAULT_HALO_A,
    BlockPlan,
    FieldCrop,
    sample_leaflet_by_blocks,
)

if TYPE_CHECKING:  # annotations only: Warp is imported lazily
    from typing import Self
    from types import ModuleType

    import warp

    from .field import ScalarField

logger = logging.getLogger("polnet")

#: Default length of a **round** of :func:`relax_by_blocks`, the iterations
#: every block runs before the ghosts are refreshed from the neighbours' new
#: positions. Measured on the 100 k sphere (4 slabs): with one round per stage
#: (60 / 60 / 180 iterations against ghosts that never recede) the first 10 A
#: about a seam end 12 % more overlapped than the interior (heavy atoms within
#: 2 A 0.435 % vs 0.38 %, depth sd +17 %); with rounds of 20 the seam profile
#: is flat within its noise (0.394 % vs 0.380 %; 2.5 A bins show no structure).
DEFAULT_ROUND_ITERATIONS = 20

#: Defaults of the seam pass of :func:`relax_by_blocks`, iterations at the
#: schedule's last cut-off over strips of ``+/- half width`` about every seam,
#: both sides live. **Off** by default (0 iterations): measured on the 100 k
#: sphere, 30 such iterations lower the overlap 20-150 A from a seam (more
#: iterations at 3 A) but *raise* it within 5 A of the seam plane
#: (0.50 % vs 0.39 %), with or without the rounds; the rounds, not the pass,
#: take the seam signature out. The pass is an opt-in knob.
DEFAULT_SEAM_ITERATIONS = 0
DEFAULT_SEAM_HALF_WIDTH_A = 100.0

#: The orders of the blocks within a round of :func:`relax_by_blocks`
#: (``MB_LIPID_TILE_ORDER``). ``"sequential"``: every block in plan order, so a
#: block sees its lower neighbour as moved this round and its upper one as
#: moved last round. ``"redblack"``: the even blocks, then the odd ones, so a
#: block of one colour sees both neighbours as moved by the other colour; the
#: blocks of a colour are then independent of one another (their order changes
#: no bit and they could run at once, one per device) unless a ghost of one is
#: owned by another of the same colour, which is checked every round
#: (``_colour_conflicts``).
TILE_ORDERS = ("sequential", "redblack")
DEFAULT_TILE_ORDER = "sequential"

#: Default half width in A of the seam dither of the selection by blocks
#: (``MB_LIPID_TILE_SEAM_DITHER``; 0: none). Measured on the 1 M sphere (4
#: slabs, seeds 42-44): on the slab-major list the lipids 0-10 A below a seam
#: have 36 % of their same-leaflet neighbours within 25 A placed before them,
#: those above 64 % (50 % inside), and after the selection 8.29 % / 11.19 % of
#: their heavy atoms within 2 A of another lipid's (10.03 % inside):
#: A = (above - below) / inside = +28.9 +/- 0.7 %, +18 to +20 % after the
#: packing in either order. Dealt over 60 A: 50 % on both sides,
#: A = -0.7 +/- 0.7 % selected, -0.8 / -0.3 +/- 2.1 % packed
#: (sequential / red-black), the selection's cost unchanged.
DEFAULT_SEAM_DITHER_A = 60.0


# ======================================================================
# the knobs
# ======================================================================
#: The ``.mbs`` keys of the tiling and the :class:`TilingParams` field each one
#: sets.
MBS_TILING_KEYS = {
    "MB_LIPID_TILING": "mode",
    "MB_LIPID_TILE_LIPIDS": "tile_lipids",
    "MB_LIPID_TILE_HALO_A": "halo_a",
    "MB_LIPID_TILE_AXIS": "axis",
    "MB_LIPID_TILE_ROUND_ITERATIONS": "round_iterations",
    "MB_LIPID_TILE_SEAM_ITERATIONS": "seam_iterations",
    "MB_LIPID_TILE_SEAM_HALF_WIDTH_A": "seam_half_width_a",
    "MB_LIPID_TILE_ORDER": "order",
    "MB_LIPID_TILE_SEAM_DITHER": "seam_dither_a",
}
TILING_MODES = ("auto", "on", "off")
TILING_AXES = ("auto", "x", "y", "z")


@dataclass(frozen=True)
class TilingParams:
    """The knobs of the placement by blocks.

    Set by the ``MB_LIPID_TILING`` and ``MB_LIPID_TILE_*`` keys of an
    ``.mbs`` (:data:`MBS_TILING_KEYS`).

    Attributes:
        mode (str): ``"auto"`` (default) tiles only when the estimated lipid
            count exceeds the packing's cap (``max_lipids`` of the backend
            that runs) and the packing runs on the GPU (what
            ``MB_LIPID_PACKING_BACKEND = auto``, the default, resolves to
            on a machine with a usable device); ``"on"`` always tiles and
            needs the GPU packing; ``"off"`` never does.
        tile_lipids (int): Own lipids per block the plan aims at: the block
            count is the estimated count over this, rounded up.
        halo_a (float): The halo on each side of a slab, in
            A (:data:`~polnet.sample.membranes.tiling.DEFAULT_HALO_A`).
        axis (str): The slab axis, ``"x"``, ``"y"`` or ``"z"``; ``"auto"``
            is the grid's longest.
        round_iterations (int): Iterations a block runs before the ghosts
            are refreshed (:data:`DEFAULT_ROUND_ITERATIONS`); ``0`` is one
            round per stage of the schedule.
        seam_iterations (int): Iterations of the seam pass
            (:func:`relax_by_blocks`); ``0`` (the default) is no seam pass.
        seam_half_width_a (float): Half width of the strips of the seam
            pass, in A.
        order (str): The order of the blocks within a round of the
            relaxation, ``"sequential"`` (the default) or
            ``"redblack"`` (:data:`TILE_ORDERS`).
        seam_dither_a (float): The half width of the seam dither of the
            selection, in A (:func:`seam_dither`,
            :data:`DEFAULT_SEAM_DITHER_A`); ``0`` is the slab-major list of
            the sampler.

    Raises:
        ValueError: If a value is not one of its options or is outside
            its range.
    """

    mode: str = "auto"
    tile_lipids: int = 2_500_000
    halo_a: float = DEFAULT_HALO_A
    axis: str = "auto"
    round_iterations: int = DEFAULT_ROUND_ITERATIONS
    seam_iterations: int = DEFAULT_SEAM_ITERATIONS
    seam_half_width_a: float = DEFAULT_SEAM_HALF_WIDTH_A
    order: str = DEFAULT_TILE_ORDER
    seam_dither_a: float = DEFAULT_SEAM_DITHER_A

    def __post_init__(self) -> None:
        """Normalise the fields and check their options and ranges."""
        mode = str(self.mode).strip().lower()
        if mode not in TILING_MODES:
            raise ValueError(
                f"MB_LIPID_TILING must be one of {TILING_MODES}, got "
                f"{self.mode!r}"
            )
        axis = str(self.axis).strip().lower()
        if axis not in TILING_AXES:
            raise ValueError(
                f"MB_LIPID_TILE_AXIS must be one of {TILING_AXES}, got "
                f"{self.axis!r}"
            )
        order = str(self.order).strip().lower()
        if order not in TILE_ORDERS:
            raise ValueError(
                f"MB_LIPID_TILE_ORDER must be one of {TILE_ORDERS}, got "
                f"{self.order!r}"
            )
        object.__setattr__(self, "mode", mode)
        object.__setattr__(self, "axis", axis)
        object.__setattr__(self, "order", order)
        object.__setattr__(self, "tile_lipids", int(self.tile_lipids))
        object.__setattr__(self, "halo_a", float(self.halo_a))
        object.__setattr__(
            self, "round_iterations", int(self.round_iterations)
        )
        object.__setattr__(self, "seam_iterations", int(self.seam_iterations))
        object.__setattr__(
            self, "seam_half_width_a", float(self.seam_half_width_a)
        )
        object.__setattr__(self, "seam_dither_a", float(self.seam_dither_a))
        if self.round_iterations < 0:
            raise ValueError(
                "MB_LIPID_TILE_ROUND_ITERATIONS must be >= 0, got "
                f"{self.round_iterations}"
            )
        if self.tile_lipids < 1:
            raise ValueError(
                f"MB_LIPID_TILE_LIPIDS must be >= 1, got {self.tile_lipids}"
            )
        if not self.halo_a >= 0.0:
            raise ValueError(
                f"MB_LIPID_TILE_HALO_A must be >= 0, got {self.halo_a}"
            )
        if self.seam_iterations < 0 or not self.seam_half_width_a > 0.0:
            raise ValueError(
                "MB_LIPID_TILE_SEAM_ITERATIONS must be >= 0 and "
                "MB_LIPID_TILE_SEAM_HALF_WIDTH_A > 0"
            )
        if not self.seam_dither_a >= 0.0:
            raise ValueError(
                "MB_LIPID_TILE_SEAM_DITHER must be >= 0, got "
                f"{self.seam_dither_a}"
            )

    @classmethod
    def from_mbs(cls, params: dict) -> "Self":
        """Return the parameters an ``.mbs`` dict asks for.

        Args:
            params (dict): The keys and values of an ``.mbs`` file. Without
                any tiling key the defaults hold (``mode = "auto"``).

        Returns:
            TilingParams: The parameters.

        Raises:
            ValueError: If ``params`` holds an ``MB_LIPID_TILING`` or
                ``MB_LIPID_TILE*`` key that is not in
                :data:`MBS_TILING_KEYS`, or a value outside its range.
        """
        unknown = [
            key
            for key in params
            if (key.startswith("MB_LIPID_TILE") or key == "MB_LIPID_TILING")
            and key not in MBS_TILING_KEYS
        ]
        if unknown:
            raise ValueError(
                f"unknown lipid tiling keys {sorted(unknown)}; known: "
                f"{sorted(MBS_TILING_KEYS)}"
            )
        return cls(
            **{
                field: params[key]
                for key, field in MBS_TILING_KEYS.items()
                if key in params
            }
        )

    @classmethod
    def from_record(cls, record: dict) -> "Self":
        """Invert :meth:`to_record`.

        Args:
            record (dict): Field names and their values. An absent key takes
                its default, except ``seam_dither_a``: a record without it
                describes a selection without the dither, so it takes ``0``.

        Returns:
            TilingParams: The parameters ``record`` describes.

        Raises:
            ValueError: If ``record`` holds a key that is not a field, or a
                value outside its range.
        """
        unknown = set(record) - {f.name for f in fields(cls)}
        if unknown:
            raise ValueError(f"unknown tiling parameters {sorted(unknown)}")
        return cls(**{"seam_dither_a": 0.0, **record})

    @property
    def axis_index(self) -> int | None:
        """``0``, ``1``, ``2`` or ``None`` for the grid's longest axis."""
        return None if self.axis == "auto" else "xyz".index(self.axis)

    def to_record(self) -> dict:
        """Return a JSON-serialisable copy of the parameters.

        Returns:
            dict: One entry per field.
        """
        return asdict(self)

    def decides_to_tile(
        self, n_estimated: int, packing: PackingParams | None
    ) -> tuple[bool, str]:
        """Whether a membrane is placed by blocks, and why.

        Args:
            n_estimated (int): The estimated lipid count of the membrane.
            packing (PackingParams | None): The packing parameters, or
                ``None`` without packing.

        Returns:
            tuple[bool, str]: The decision and its reason, for the log.

        Raises:
            ValueError: If ``mode`` is ``"on"`` without the GPU packing: the
                blocks need the engine's frozen ghosts.
        """
        gpu_packing = packing is not None and packing.backend == "gpu"
        if self.mode == "off":
            return False, "MB_LIPID_TILING = off"
        if self.mode == "on":
            if not gpu_packing:
                raise ValueError(
                    "MB_LIPID_TILING = on needs the GPU packing "
                    "(MB_LIPID_PACKING on, MB_LIPID_PACKING_BACKEND = gpu or "
                    "auto on a machine with a usable device)"
                )
            return True, "MB_LIPID_TILING = on"
        if not gpu_packing:
            return (
                False,
                "no GPU packing (MB_LIPID_TILING = auto tiles only a "
                "GPU-packed membrane)",
            )
        cap = (
            DEFAULT_MAX_LIPIDS["gpu"]
            if packing.max_lipids is None
            else int(packing.max_lipids)
        )
        if cap and n_estimated > cap:
            return (
                True,
                f"{n_estimated} lipids estimated, over the packing "
                f"cap of {cap}",
            )
        return (
            False,
            f"{n_estimated} lipids estimated, within the packing cap of "
            f"{cap or 'none'}",
        )

    def n_blocks(self, n_estimated: int) -> int:
        """How many slabs a membrane makes at ``tile_lipids`` own per block.

        Args:
            n_estimated (int): The estimated lipid count of the membrane.

        Returns:
            int: The block count, at least one.
        """
        return max(
            1, int(math.ceil(float(n_estimated) / float(self.tile_lipids)))
        )


# ======================================================================
# the selection in context by blocks
# ======================================================================
def _fixed_context(
    plan: BlockPlan,
    radius: float,
    anchors: np.ndarray,
    heavy_xyz: Callable[[np.ndarray], np.ndarray],
    coordinate_lo: float,
    coordinate_hi: float,
) -> tuple[np.ndarray | None, np.ndarray | None]:
    """Return the anchors within ``radius`` of the slab for the engine.

    They come with their posed heavy atoms, as the engine's other set.
    """
    if anchors is None or len(anchors) == 0:
        return None, None
    x = anchors[:, plan.axis]
    rows = np.flatnonzero(
        (x >= coordinate_lo - radius) & (x < coordinate_hi + radius)
    )
    if rows.size == 0:
        return None, None
    return np.ascontiguousarray(anchors[rows]), np.ascontiguousarray(
        heavy_xyz(rows)
    )


def seam_dither(
    coordinate: np.ndarray,
    plan: BlockPlan,
    width_a: float,
    generator: np.random.Generator,
) -> tuple[np.ndarray, np.ndarray, float]:
    """Deal the sites near a seam at random to the slab below or above it.

    A site at ``s = x - seam`` from its nearest seam (``x`` its coordinate
    along the plan's axis) goes to the slab above with probability
    ``(s + W) / (2 W)`` clipped to ``[0, 1]`` and to the slab below
    otherwise, so a site farther than ``W`` from every seam stays in the
    slab it lies in. ``W`` is clipped to half the thinnest slab: a site is
    within ``W`` of one seam at most. The sites are then listed block by
    block, in a random order within each block (a stable order only halves
    the asymmetry the dither is for). The list does not depend on the
    order the blocks are then selected in.

    Args:
        coordinate (np.ndarray): ``(N,)`` the sites' coordinate along
            ``plan.axis``, in A.
        plan (BlockPlan): The slabs.
        width_a (float): ``W``, the half width of the window about every
            seam, in A (> 0).
        generator (np.random.Generator): The dither's stream: two draws per
            site, the slab then the order.

    Returns:
        tuple[np.ndarray, np.ndarray, float]: ``(order, block, width)``: the
        permutation that lists the sites block by block, the block of every
        site in that order (non-decreasing) and the ``W`` applied. A plan of
        one slab has no seam: the identity, block 0 and width 0, nothing drawn.

    Raises:
        ValueError: If ``width_a`` is not > 0.
    """
    x = np.asarray(coordinate, dtype=np.float64).reshape(-1)
    if not float(width_a) > 0.0:
        raise ValueError(f"width_a must be > 0, got {width_a}")
    if len(plan) < 2:
        return np.arange(len(x)), np.zeros(len(x), dtype=np.int64), 0.0
    width = min(float(width_a), 0.5 * min(blk.hi - blk.lo for blk in plan))
    seams = np.array([blk.hi for blk in plan.blocks[:-1]], dtype=np.float64)
    deal = generator.random(len(x))
    key = generator.random(len(x))
    # the nearest seam of a site is a face of the slab it lies in: the one
    # below it or the one above
    slab = plan.block_of(x)
    below = np.clip(slab - 1, 0, len(seams) - 1)
    above = np.clip(slab, 0, len(seams) - 1)
    nearest = np.where(
        np.abs(x - seams[below]) <= np.abs(seams[above] - x), below, above
    )
    s = x - seams[nearest]
    # 0 at W below the seam, 1/2 on it, 1 at W above
    up = np.clip((s + width) / (2.0 * width), 0.0, 1.0)
    block = nearest + (deal < up)
    order = np.lexsort((key, block))
    return order, block[order], width


def select_leaflet_by_blocks(
    ensemble: Sequence[Lipid],
    coordinates: np.ndarray,
    directions: np.ndarray,
    block: np.ndarray,
    plan: BlockPlan,
    generator: np.random.Generator,
    packing: PackingParams,
    context: LeafletPlacement | None = None,
    *,
    spread_a: float = 0.0,
) -> LeafletPlacement:
    """Select in context on a block-major list of sites.

    ``placement.place_leaflet(..., packing=...)`` with one GPU selection
    engine per block. The global selection is sequential in the sites'
    order: a site is scored against the lipids placed before it within
    ``context_radius_a`` and against the other leaflet. Here each block is
    selected against a **fixed** context: the lipids of the earlier blocks
    and of the other leaflet within the context radius of its slab. The
    candidates are drawn once for the leaflet, as the global GPU selection
    draws them, so the choices, the records and the generator's final
    state are those of the global selection on the same
    list (``tests/unit/test_tiling.py``).

    Args:
        ensemble (Sequence[Lipid]): The conformers.
        coordinates (np.ndarray): ``(N, 3)`` the insertion points in
            block-major order, in A: the sampler's slab-major order
            (:func:`~polnet.sample.membranes.tiling.sample_leaflet_by_blocks`)
            or the :func:`seam_dither`'s.
        directions (np.ndarray): ``(N, 3)`` their signed tail directions.
        block (np.ndarray): ``(N,)`` the block of each point, non-decreasing.
        plan (BlockPlan): The slabs.
        generator (np.random.Generator): The caller's generator: the
            azimuth candidates come off it, the conformer candidates off a
            stream spawned from it, as in the global path.
        packing (PackingParams): The packing parameters (``n_candidates``,
            ``context_radius_a``, ``score_cutoff_a``).
        context (LeafletPlacement | None): The other leaflet, already
            placed, or ``None``.
        spread_a (float): How far beyond its slab a site of a block may
            lie, in A: a block's fixed context is taken about its slab
            widened by this on both sides. ``0`` for the sampler's list, the
            dither's width for a dithered one.

    Returns:
        LeafletPlacement: The leaflet, sites in the given order. Its
        ``selection_backend`` is the backend that scored them: ``"gpu"``,
        ``"cpu"`` when the device failed in every scored block and the same
        candidates were scored by the CPU's sequence, or ``"mixed"`` when it
        failed in some.

    Raises:
        ValueError: If ``block`` does not give every site's slab in
            non-decreasing order, if ``spread_a`` is negative, or if the
            conformers do not share one heavy-atom count.
    """
    from . import packing_gpu  # lazy: the tiled path needs the GPU backend

    ensemble = tuple(ensemble)
    coordinates = np.asarray(coordinates, dtype=np.float64).reshape(-1, 3)
    directions = np.asarray(directions, dtype=np.float64).reshape(-1, 3)
    block = np.asarray(block, dtype=np.int64).reshape(-1)
    if len(block) != len(coordinates) or (np.diff(block) < 0).any():
        raise ValueError(
            "block must give every site's slab, non-decreasing in the "
            "sites' order"
        )
    spread = float(spread_a)
    if not spread >= 0.0:
        raise ValueError(f"spread_a must be >= 0, got {spread_a}")
    usable = finite_normal_mask(directions)
    point_index = np.flatnonzero(usable)
    n_usable = int(len(point_index))
    n_candidates = int(packing.n_candidates)
    # the global selection's draws, once for the leaflet: (N, K) conformers
    # off the spawned stream and (N, K) azimuths off the generator, one call
    # each
    choices = _conformer_generator(generator).integers(
        0, len(ensemble), size=(n_usable, n_candidates)
    )
    azimuths = generator.uniform(
        0.0, 2.0 * np.pi, size=(n_usable, n_candidates)
    )
    local, axes = ensemble_arrays(ensemble)
    sites = np.ascontiguousarray(coordinates[point_index])
    tails = np.ascontiguousarray(directions[point_index])
    site_block = block[point_index]
    builder = packing_gpu._RecordBuilder(ensemble)
    radius = float(packing.context_radius_a)
    other_anchors = other_local = None
    if context is not None and len(context):
        other_anchors = np.asarray(context.anchors, dtype=np.float64)
        other_local = (context.conformer, context.rotations)
    chosen = np.zeros(n_usable, dtype=np.int64)
    conformer = np.zeros(n_usable, dtype=np.int64)
    rotations = np.empty((n_usable, 3, 3), dtype=np.float64)
    backends = set()
    for b, blk in enumerate(plan):
        rows = np.flatnonzero(site_block == b)
        if rows.size == 0:
            continue
        lo = -np.inf if b == 0 else blk.lo - spread
        hi = np.inf if b == len(plan) - 1 else blk.hi + spread
        if n_candidates > 1:
            # the fixed context: the earlier slabs' lipids and the other
            # leaflet within the radius of the slab
            done = np.flatnonzero(site_block < b)
            own_anchors, own_xyz = _fixed_context(
                plan,
                radius,
                sites[done] if done.size else None,
                lambda r, d=done: posed_atoms(
                    local, conformer[d[r]], rotations[d[r]], sites[d[r]]
                ),
                lo,
                hi,
            )
            ctx_anchors, ctx_xyz = _fixed_context(
                plan,
                radius,
                other_anchors,
                lambda r: posed_atoms(
                    local,
                    other_local[0][r],
                    other_local[1][r],
                    other_anchors[r],
                ),
                lo,
                hi,
            )
            parts_a = [a for a in (own_anchors, ctx_anchors) if a is not None]
            parts_x = [x for x in (own_xyz, ctx_xyz) if x is not None]
            fixed_anchors = np.concatenate(parts_a) if parts_a else None
            fixed_xyz = np.concatenate(parts_x) if parts_x else None
            chosen_b, backend = None, "gpu"
            try:
                engine = packing_gpu._SelectionEngine(
                    local,
                    axes,
                    sites[rows],
                    tails[rows],
                    choices[rows],
                    azimuths[rows],
                    radius,
                    packing.score_cutoff_a,
                    fixed_anchors,
                    fixed_xyz,
                )
                chosen_b = engine.run()
                logger.info(
                    "Lipid selection in context, block %d/%d on %s: %d sites "
                    "x %d candidates, %d fixed context lipids, %d "
                    "dependency levels.",
                    b + 1,
                    len(plan),
                    engine.device.name,
                    rows.size,
                    n_candidates,
                    0 if fixed_anchors is None else len(fixed_anchors),
                    engine.n_levels,
                )
                del engine
            # pylint: disable-next=broad-exception-caught
            except Exception as exc:  # noqa: BLE001
                logger.warning(
                    "Lipid selection in context, block %d: the GPU backend "
                    "failed (%s: %s); using the CPU on the same candidates.",
                    b + 1,
                    type(exc).__name__,
                    exc,
                )
                backend = "cpu"
            if chosen_b is None:
                chosen_b = packing_gpu._select_sequentially(
                    builder,
                    local,
                    axes,
                    sites[rows],
                    tails[rows],
                    choices[rows],
                    azimuths[rows],
                    packing,
                    fixed_anchors,
                    fixed_xyz,
                )
            backends.add(backend)
            chosen[rows] = chosen_b
        conformer[rows] = choices[rows, chosen[rows]]
        for i in rows.tolist():
            rotations[i] = builder.rotation(
                tails[i], int(conformer[i]), float(azimuths[i, chosen[i]])
            )
    chosen_azimuths = (
        azimuths[np.arange(n_usable), chosen]
        if n_usable
        else np.zeros(0, dtype=np.float64)
    )
    backend = (
        "gpu"
        if not backends
        else (
            "cpu"
            if backends == {"cpu"}
            else "gpu" if backends == {"gpu"} else "mixed"
        )
    )
    return LeafletPlacement(
        anchors=sites,
        rotations=rotations,
        conformer=conformer,
        azimuths=chosen_azimuths,
        point_index=point_index,
        ensemble=ensemble,
        n_skipped=len(coordinates) - n_usable,
        selection_backend=backend,
    )


# ======================================================================
# the rigid relaxation by blocks: Gauss-Seidel over the slabs
# ======================================================================
#: Edges in A of the strata the per-lipid statistics are gathered in by
#: distance to the nearest seam (the last stratum is the interior).
SEAM_STRATA_A = (0.0, 10.0, 20.0, 30.0, 45.0, 60.0, 90.0, 150.0, np.inf)


def _device_used_gib(wp: ModuleType, device: warp.Device) -> float:
    """Return the GiB of device memory in use.

    Every process and Warp's memory pool are counted: an upper bound of the
    block's footprint.
    """
    wp.synchronize_device(device)
    return float(device.total_memory - device.free_memory) / 2.0**30


def _aggregate(per_lipid: dict) -> dict:
    """Return ``geometry_stats``'s keys over the own lipids of every block.

    Computed from the per-lipid arrays of the blocks put together.
    """
    n = int(len(per_lipid["tilt_deg"]))
    out = {
        "n_lipids": n,
    }
    if n == 0:
        return out
    for key, values in per_lipid.items():
        if key.startswith("overlap_lt_"):
            out[key] = float(values.mean())
        elif key.startswith("pairs_lt_"):
            out[key + "_per_lipid"] = float(values.sum() / 2.0 / n)
    tilt, deviation = per_lipid["tilt_deg"], per_lipid["deviation_A"]
    out.update(
        tilt_mean_deg=float(tilt.mean()),
        tilt_p95_deg=float(np.percentile(tilt, 95)),
        tilt_max_deg=float(tilt.max()),
    )
    out.update(
        P_depth_sd_A=float(deviation.std()),
        P_depth_max_dev_A=float(np.abs(deviation).max()),
    )
    return out


def seam_profile(
    per_lipid: dict,
    seam_distance: np.ndarray,
    edges: Sequence[float] = SEAM_STRATA_A,
) -> list[dict]:
    """Bin the per-lipid statistics in strata of distance to the nearest seam.

    The test of a tiled packing: a seam the blocks packed as the interior
    shows no step across the strata; a seam the halo failed shows up as one
    or two orders of magnitude in the first strata's overlap.

    Args:
        per_lipid (dict): Per-lipid arrays in global order
            (:func:`block_lipid_stats`): the ``overlap_lt_*`` fractions,
            ``tilt_deg`` and ``deviation_A``.
        seam_distance (np.ndarray): ``(N,)`` distance of each lipid to its
            nearest seam, in A.
        edges (Sequence[float]): Edges of the strata, in
            A (:data:`SEAM_STRATA_A`).

    Returns:
        list[dict]: One dict per stratum ``[lo, hi)``: ``lo_a``, ``hi_a``,
        the lipid count ``n`` and, when the stratum holds a lipid, the
        overlap fractions, ``tilt_mean_deg``, ``tilt_p95_deg`` and
        ``P_depth_sd_A``, the standard deviation of the phosphorus depth
        about its level set.
    """
    rows = []
    edges = [float(e) for e in edges]
    for lo, hi in zip(edges[:-1], edges[1:]):
        sel = (seam_distance >= lo) & (seam_distance < hi)
        row = {
            "lo_a": lo,
            "hi_a": hi,
            "n": int(sel.sum()),
        }
        if row["n"]:
            for key, values in per_lipid.items():
                if key.startswith("overlap_lt_"):
                    row[key] = float(values[sel].mean())
            row.update(
                tilt_mean_deg=float(per_lipid["tilt_deg"][sel].mean()),
                tilt_p95_deg=float(
                    np.percentile(per_lipid["tilt_deg"][sel], 95)
                ),
                P_depth_sd_A=float(per_lipid["deviation_A"][sel].std()),
            )
        rows.append(row)
    return rows


def _gather(parts: list[dict], order: np.ndarray) -> dict:
    """Return the per-lipid arrays of the blocks as one array in global order.

    Each part holds its block's own lipids in the members' order.
    """
    out = {}
    for key in parts[0]:
        stacked = np.concatenate([part[key] for part in parts])
        full = np.empty_like(stacked)
        full[order] = stacked
        out[key] = full
    return out


def _round_phases(
    n_blocks: int, order: str, reverse: bool = False
) -> list[list[int]]:
    """Return the blocks of one round of :func:`relax_by_blocks`, by phases.

    The phases run one after the other.

    ``"sequential"``: one phase, every block in plan order. ``"redblack"``:
    the even blocks, then the odd ones (:data:`TILE_ORDERS`). ``reverse``
    (the odd rounds of an ``alternate`` sweep) runs the phases, and the
    blocks within each, backwards.
    """
    if order not in TILE_ORDERS:
        raise ValueError(f"order must be one of {TILE_ORDERS}, got {order!r}")
    if order == "redblack":
        phases = [
            blocks
            for blocks in (
                list(range(0, n_blocks, 2)),
                list(range(1, n_blocks, 2)),
            )
            if blocks
        ]
    else:
        phases = [list(range(n_blocks))]
    if reverse:
        phases = [blocks[::-1] for blocks in phases[::-1]]
    return phases


def _colour_conflicts(current: BlockPlan, phase: Sequence[int]) -> list[dict]:
    """Return the blocks of a phase whose ghosts another block of it owns.

    That is, the blocks of a red-black phase that hold as ghosts lipids owned
    by another block of the same phase.

    Without any, the blocks of the phase are independent: each reads only
    lipids that no other block of the phase moves, so their order within
    the phase changes no bit and they could run at once. With one, the
    phase must run in series, in its order -- as it does on one device --
    and the conflict is recorded: the block, the owners of those ghosts
    and how many there are. A slab thicker than its halo plus the lipids'
    slide never has one (the ghosts of a block are its neighbours').
    """
    owner = np.full(current.n_lipids, -1, dtype=np.int64)
    for b in phase:
        owner[current.blocks[b].own] = b
    conflicts = []
    for b in phase:
        owners = owner[current.blocks[b].ghost]
        hit = (owners >= 0) & (owners != b)
        if hit.any():
            conflicts.append(
                {
                    "block": int(b),
                    "owners": sorted({int(o) for o in owners[hit]}),
                    "n_ghosts": int(hit.sum()),
                }
            )
    return conflicts


def relax_by_blocks(
    local: np.ndarray,
    axes: np.ndarray,
    conformer: np.ndarray,
    rotations: np.ndarray,
    anchors: np.ndarray,
    leaflet: np.ndarray,
    field: ScalarField,
    offset: float,
    params: PackingParams,
    plan: BlockPlan,
    *,
    values_at: Callable[[ScalarField, np.ndarray], np.ndarray],
    log_every: int = 30,
    seam_iterations: int = DEFAULT_SEAM_ITERATIONS,
    seam_half_width_a: float = DEFAULT_SEAM_HALF_WIDTH_A,
    round_iterations: int = DEFAULT_ROUND_ITERATIONS,
    alternate: bool = False,
    order: str = DEFAULT_TILE_ORDER,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, dict]:
    """Run the GPU rigid relaxation slab by slab, in rounds over the blocks.

    ``packing_gpu.relax_rigid_gpu`` as a Gauss-Seidel sweep over the blocks
    at every stage of the schedule. Every stage ``(r_c, iterations)`` of
    ``params.rc_schedule`` is cut into **rounds** of ``round_iterations``.
    In a round every block runs the round's iterations on its own lipids
    with its **ghosts** frozen: the lipids whose anchor lies in the block's
    halo at the start of the round, wherever they started. The own lipids
    of a block stay its own wherever they slide, and the iteration counter
    (the swap sweeps' clock) is the global run's.

    The blocks of a round run in ``order`` (:data:`TILE_ORDERS`). In the
    red-black order a phase whose blocks hold one another's lipids as
    ghosts runs in series and is recorded (``colour_conflicts``). With one
    round per stage the lipids at a seam end more overlapped than the
    interior (12 % within 10 A on the 100 k sphere); rounds of 20
    iterations leave the seam profile flat (:data:`DEFAULT_ROUND_ITERATIONS`).

    An optional **seam pass** then runs ``seam_iterations`` more iterations
    at the last cut-off over strips of ``+/- seam_half_width_a`` about
    every seam, both sides live (off by default). Finally the leaflets are
    recentred on the **membrane's** mean depths and the frames transported
    and tilt-clamped, block by block.

    Args:
        local (np.ndarray): ``(C, H, 3)`` heavy atoms per conformer about
            the phosphorus, in A.
        axes (np.ndarray): ``(C, 3)`` head-tail axis per conformer.
        conformer (np.ndarray): ``(N,)`` conformer index per lipid.
        rotations (np.ndarray): ``(N, 3, 3)`` rotation per lipid about
            its phosphorus.
        anchors (np.ndarray): ``(N, 3)`` phosphorus positions in A.
        leaflet (np.ndarray): ``(N,)`` leaflet id per lipid, ``0`` outer or
            ``1`` inner.
        field (ScalarField): The whole signed distance field, on the host.
        offset (float): Mid-surface-to-phosphorus distance in A; the
            leaflets' level sets are ``d = +/-offset``.
        params (PackingParams): The knobs (``backend = "gpu"``).
        plan (BlockPlan): The slabs with the own lipids of every block (its
            ghosts are re-derived here at every round).
        values_at (Callable[[ScalarField, np.ndarray], np.ndarray]):
            ``(field, points) -> (P,)`` trilinear interpolant of the field
            (``lipids.field_values_at``).
        log_every (int): Iterations between two debug lines per block; ``0``
            logs none.
        seam_iterations (int): Iterations of the seam pass; ``0`` is no
            seam pass.
        seam_half_width_a (float): Half width of the strips of the seam
            pass, in A.
        round_iterations (int): Iterations per round; ``0`` is one round
            per stage.
        alternate (bool): Whether every other round runs the blocks backwards.
        order (str): ``"sequential"`` or ``"redblack"`` (:data:`TILE_ORDERS`).

    Returns:
        tuple[np.ndarray, np.ndarray, np.ndarray, dict]: ``(rotations,
        anchors, conformer, record)``: updated copies of the three arrays
        and the tiled run's record: per stage and block the own energy and
        overlap fractions at the first and last iteration and the swaps
        applied, the device memory in use at most during a block, the wall
        time per stage, the order and, in the red-black order, every phase
        that ran in series (``colour_conflicts``: stage, round, block,
        owners and count of the same-colour ghosts).

    Raises:
        ValueError: If ``order`` is not one of :data:`TILE_ORDERS`.
    """
    from . import packing_gpu  # lazy: the tiled path needs the GPU backend
    from .packing import FieldGeometry

    if order not in TILE_ORDERS:
        raise ValueError(f"order must be one of {TILE_ORDERS}, got {order!r}")
    wp, _ = packing_gpu._warp()
    device = wp.get_device(packing_gpu.DEVICE)
    rotations = np.array(rotations, dtype=np.float64, copy=True)
    anchors = np.array(anchors, dtype=np.float64, copy=True)
    conformer = np.array(conformer, dtype=np.int64, copy=True)
    own_of = [block.own for block in plan]
    origin = anchors.mean(axis=0)
    z_max = float(params.normal_freedom_a)
    stages, used_gib, iteration = [], 0.0, 0
    deviations = np.zeros(len(anchors), dtype=np.float64)

    def block_engine(current: BlockPlan, b: int) -> tuple:
        """Return block ``b`` of ``current`` and the engine over its crop."""
        block = current.blocks[b]
        conf_b, rot_b, anc_b, leaf_b = block.arrays(
            conformer, rotations, anchors, leaflet
        )
        # the block reads the global field's crop, in the float32 frame of
        # the membrane's mean anchor, as the global run does
        crop = FieldCrop.from_field(field, *current.crop_bounds(block))
        geom = FieldGeometry(crop, offset, values_at)
        engine = packing_gpu._Engine(
            local,
            axes,
            conf_b,
            rot_b,
            anc_b,
            leaf_b,
            geom,
            frozen=block.frozen,
            origin=origin,
        )
        return block, engine

    # the stages: the schedule's, each cut into rounds of at most
    # ``round_iterations`` (0: one round), then the seam pass
    rounds = []
    for cutoff, n_iterations in params.rc_schedule:
        chunk = (
            int(n_iterations)
            if round_iterations <= 0
            else int(round_iterations)
        )
        starts = (
            list(range(0, int(n_iterations), max(chunk, 1)))
            if n_iterations > 0
            else [0]
        )
        rounds.append(
            (
                cutoff,
                [min(chunk, int(n_iterations) - start) for start in starts],
                False,
            )
        )
    strips = (
        plan.seam_strips(seam_half_width_a)
        if seam_iterations and len(plan) > 1
        else None
    )
    if strips is not None and len(strips):
        rounds.append((rounds[-1][0], [int(seam_iterations)], True))
    n_stages = len(rounds)
    n_rounds = 0
    colour_conflicts = []
    for s, (cutoff, chunks, seam_pass) in enumerate(rounds):
        t_stage = time.perf_counter()
        n_iterations = int(sum(chunks))
        stage = {
            "r_c": float(cutoff),
            "iterations": n_iterations,
            "blocks": [],
            "seam_pass": seam_pass,
            "rounds": len(chunks),
        }
        per_block: dict[int, dict] = {}
        for r, chunk in enumerate(chunks):
            if seam_pass:
                # the strips own what lies in them now; the stage's ghosts are
                # then re-derived as for a slab
                strip_plan = strips.with_anchors(anchors)
                current = strip_plan.with_ghosts(
                    [block.own for block in strip_plan], anchors
                )
            else:
                # the ghosts of the round: the lipids whose anchor now lies
                # in a block's halo, wherever they started
                current = plan.with_ghosts(own_of, anchors)
            phases = _round_phases(
                len(current), order, reverse=bool(alternate and n_rounds % 2)
            )
            if order == "redblack":
                # a phase whose blocks hold one another's lipids as ghosts runs
                # in series, in its order, as here
                for conflict in (
                    c
                    for phase in phases
                    for c in _colour_conflicts(current, phase)
                ):
                    colour_conflicts.append(
                        {"stage": s, "round": r, **conflict}
                    )
                    logger.warning(
                        "Tiled packing stage %d round %d (red-black): block "
                        "%d holds %d ghost(s) owned by block(s) %s of its own "
                        "colour; the phase runs in series.",
                        s,
                        r,
                        conflict["block"],
                        conflict["n_ghosts"],
                        conflict["owners"],
                    )
            n_rounds += 1
            for b in [
                block_index for phase in phases for block_index in phase
            ]:
                block = current.blocks[b]
                rec = per_block.setdefault(
                    b,
                    {
                        "index": b,
                        "n_own": block.n_own,
                        "n_ghost": block.n_ghost,
                        "n_swapped": 0,
                        "first": None,
                        "last": None,
                    },
                )
                if block.n_own == 0:
                    # a slab (or strip) the membrane leaves empty: nothing of
                    # its own to move
                    continue
                block, engine = block_engine(current, b)
                first = last = None
                for k in range(chunk):
                    it = iteration + k
                    swept = bool(
                        params.swap_every
                        and it >= params.swap_start
                        and it % params.swap_every == 0
                    )
                    if swept:
                        rec["n_swapped"] += engine.sweep(params, cutoff)
                    engine.pose()
                    energy, fractions = engine.forces(cutoff)
                    last = {
                        "it": it,
                        "energy": float(energy),
                        "overlap_lt_2A": fractions[2.0],
                        "overlap_lt_3A": fractions[3.0],
                    }
                    first = first or last
                    if k == 0:
                        used_gib = max(used_gib, _device_used_gib(wp, device))
                    if log_every and it % log_every == 0:
                        logger.debug(
                            "tiled packing stage %d block %d it %d r_c %.1f "
                            "A: energy %.1f, < 2 A %.4f, < 3 A %.4f",
                            s,
                            b,
                            it,
                            cutoff,
                            energy,
                            fractions[2.0],
                            fractions[3.0],
                        )
                    engine.move(params)
                if (
                    s >= len(params.rc_schedule) - 1
                    and z_max > 0.0
                    and iteration + chunk > 0
                ):
                    # the deviations of the lipids this block moved last: the
                    # last stage's, then the strips' own
                    deviations[block.own] = engine.deviations()[~block.frozen]
                conf_b, rot_b, anc_b = engine.download()
                own = ~block.frozen
                conformer[block.own] = conf_b[own]
                rotations[block.own] = rot_b[own]
                anchors[block.own] = anc_b[own]
                rec["first"] = rec["first"] or first
                rec["last"] = last or rec["last"]
                del engine
                gc.collect()
            iteration += chunk
        stage["blocks"] = [per_block[b] for b in sorted(per_block)]
        stage["wall_s"] = time.perf_counter() - t_stage
        stage["energy"] = [
            float(
                sum(
                    r["first"]["energy"] for r in stage["blocks"] if r["first"]
                )
            ),
            float(
                sum(r["last"]["energy"] for r in stage["blocks"] if r["last"])
            ),
        ]
        stages.append(stage)
        logger.info(
            "Tiled packing stage %d/%d%s (r_c %.1f A, %d it, %d %s, %s): "
            "energy %.1f -> %.1f, %d swaps, %.0f s.",
            s + 1,
            n_stages,
            " (seam pass)" if seam_pass else "",
            cutoff,
            n_iterations,
            len(current),
            "strips" if seam_pass else "blocks",
            order,
            stage["energy"][0],
            stage["energy"][1],
            sum(r["n_swapped"] for r in stage["blocks"]),
            stage["wall_s"],
        )
    if z_max > 0.0 and iteration > 0:
        # the membrane's leaflet means, then every block recentred on them
        means = {}
        for side in (LEAFLET_OUTER, LEAFLET_INNER):
            sel = leaflet == side
            means[side] = float(deviations[sel].mean()) if sel.any() else 0.0
        current = plan.with_ghosts(own_of, anchors)
        for b in range(len(plan)):
            if current.blocks[b].n_own == 0:
                continue
            block, engine = block_engine(current, b)
            engine.recentre(params, means)
            conf_b, rot_b, anc_b = engine.download()
            own = ~block.frozen
            rotations[block.own] = rot_b[own]
            anchors[block.own] = anc_b[own]
            del engine
            gc.collect()
    record = {
        "stages": stages,
        "iterations": int(iteration),
        "device_used_gib_max": float(used_gib),
        "round_iterations": int(round_iterations),
        "alternate": bool(alternate),
        "order": order,
        "colour_conflicts": colour_conflicts,
        "seam_pass": {
            "iterations": (
                int(seam_iterations)
                if strips is not None and len(strips)
                else 0
            ),
            "half_width_a": (
                float(strips.blocks[0].hi - strips.blocks[0].lo) / 2.0
                if strips is not None and len(strips)
                else None
            ),
            "n_strips": 0 if strips is None else len(strips),
        },
        "leaflet_mean_deviation_A": (
            None
            if z_max <= 0.0 or iteration == 0
            else {int(k): v for k, v in means.items()}
        ),
    }
    return rotations, anchors, conformer, record


def block_lipid_stats(
    local: np.ndarray,
    axes: np.ndarray,
    conformer: np.ndarray,
    rotations: np.ndarray,
    anchors: np.ndarray,
    leaflet: np.ndarray,
    field: ScalarField,
    offset: float,
    plan: BlockPlan,
    *,
    values_at: Callable[[ScalarField, np.ndarray], np.ndarray],
    origin: np.ndarray | None = None,
) -> dict:
    """Return the per-lipid statistics of every lipid, block by block.

    Args:
        local (np.ndarray): ``(C, H, 3)`` heavy atoms per conformer about
            the phosphorus, in A.
        axes (np.ndarray): ``(C, 3)`` head-tail axis per conformer.
        conformer (np.ndarray): ``(N,)`` conformer index per lipid.
        rotations (np.ndarray): ``(N, 3, 3)`` rotation per lipid about
            its phosphorus.
        anchors (np.ndarray): ``(N, 3)`` phosphorus positions in A.
        leaflet (np.ndarray): ``(N,)`` leaflet id per lipid, ``0`` outer or
            ``1`` inner.
        field (ScalarField): The whole signed distance field, on the host.
        offset (float): Mid-surface-to-phosphorus distance in A.
        plan (BlockPlan): The slabs with the own lipids of every block.
        values_at (Callable[[ScalarField, np.ndarray], np.ndarray]):
            ``(field, points) -> (P,)`` trilinear interpolant of the field
            (``lipids.field_values_at``).
        origin (np.ndarray | None): ``(3,)`` origin of the engines' float32
            frame, in A; the mean anchor when ``None``.

    Returns:
        dict: ``(N,)`` arrays in global order
        (``packing_gpu._Engine.lipid_stats``): ``overlap_lt_2A`` and
        ``overlap_lt_3A`` (fraction of the lipid's heavy atoms with a
        foreign heavy atom closer than 2 / 3 A), ``pairs_lt_2A`` (its
        foreign pairs under 2 A), ``tilt_deg`` and ``deviation_A``
        (``d(P) - target``).
    """
    from . import packing_gpu
    from .packing import FieldGeometry

    current = plan.with_ghosts([block.own for block in plan], anchors)
    origin = anchors.mean(axis=0) if origin is None else origin
    parts, order = [], []
    for block in current:
        if block.n_own == 0:
            # no own lipid to count (its engine would divide by zero own
            # atoms)
            continue
        conf_b, rot_b, anc_b, leaf_b = block.arrays(
            conformer, rotations, anchors, leaflet
        )
        crop = FieldCrop.from_field(field, *current.crop_bounds(block))
        engine = packing_gpu._Engine(
            local,
            axes,
            conf_b,
            rot_b,
            anc_b,
            leaf_b,
            FieldGeometry(crop, offset, values_at),
            frozen=block.frozen,
            origin=origin,
        )
        parts.append(engine.lipid_stats())
        order.append(block.own)
        del engine
        gc.collect()
    return _gather(parts, np.concatenate(order))


def pack_leaflets_by_blocks(
    placement: BilayerPlacement,
    ensemble: Sequence[Lipid],
    field: ScalarField,
    offset: float,
    params: PackingParams,
    plan: BlockPlan,
    *,
    values_at: Callable[[ScalarField, np.ndarray], np.ndarray],
    seam_iterations: int = DEFAULT_SEAM_ITERATIONS,
    seam_half_width_a: float = DEFAULT_SEAM_HALF_WIDTH_A,
    round_iterations: int = DEFAULT_ROUND_ITERATIONS,
    alternate: bool = False,
    order: str = DEFAULT_TILE_ORDER,
) -> BilayerPlacement:
    """``packing.pack_leaflets`` by blocks, with the record it leaves.

    Args:
        placement (BilayerPlacement): The placement selected in context
            by blocks.
        ensemble (Sequence[Lipid]): The conformers the placement indexes.
        field (ScalarField): The whole signed distance field, on the host.
        offset (float): Mid-surface-to-phosphorus distance in A.
        params (PackingParams): The knobs (``backend = "gpu"``).
        plan (BlockPlan): The slabs (the own lipids are assigned here from
            the anchors).
        values_at (Callable[[ScalarField, np.ndarray], np.ndarray]):
            ``(field, points) -> (P,)`` trilinear interpolant of the field
            (``lipids.field_values_at``).
        seam_iterations (int): As :func:`relax_by_blocks`.
        seam_half_width_a (float): As :func:`relax_by_blocks`.
        round_iterations (int): As :func:`relax_by_blocks`.
        alternate (bool): As :func:`relax_by_blocks`.
        order (str): As :func:`relax_by_blocks`.

    Returns:
        BilayerPlacement: A new placement with the relaxed leaflets and its
        ``packing`` record. The record is ``pack_leaflets``'s (parameters,
        statistics before and after over every lipid, slide, conformer
        changes, energy, cost) with ``backend_used = "gpu"``, the
        per-iteration ``history`` replaced by the per-stage, per-block
        ``tiling.stages``, and the ``tiling`` block: the plan (axis, halo,
        blocks with their own and ghost counts), the seam profile of the
        packed membrane (:func:`seam_profile`) and the device memory in use
        at most. A placement without lipids comes back unrelaxed, its record
        saying ``applied = False``.

    Raises:
        ValueError: If ``order`` is not one of :data:`TILE_ORDERS`, or the
            conformers do not share one heavy-atom count.
    """
    from dataclasses import replace

    from .packing import _leaflet_arrays, _selection_backend

    ensemble = (ensemble,) if isinstance(ensemble, Lipid) else tuple(ensemble)
    local, axes = ensemble_arrays(ensemble)
    outer = _leaflet_arrays(placement.outer, LEAFLET_OUTER)
    inner = _leaflet_arrays(placement.inner, LEAFLET_INNER)
    anchors = np.concatenate([outer[0], inner[0]])
    rotations = np.concatenate([outer[1], inner[1]])
    conformer = np.concatenate([outer[2], inner[2]])
    leaflet = np.concatenate([outer[3], inner[3]])
    n_lipids = len(anchors)
    record = {
        "params": params.to_record(),
        "n_lipids": int(n_lipids),
        "applied": False,
        "backend_used": "gpu",
        "swap_scheme": None,
        "selection_backend_used": _selection_backend(placement),
    }
    if n_lipids == 0:
        record["reason"] = "no lipids"
        return replace(placement, packing=record)
    from . import packing_gpu

    record["swap_scheme"] = packing_gpu.SWAP_SCHEME
    plan = plan.with_anchors(anchors)
    # the cap that held: no block is larger than its own count (the plan sized
    # the blocks, not the packing's cap)
    record["max_lipids_applied"] = int(max(block.n_own for block in plan))
    t_start = time.perf_counter()
    origin = anchors.mean(axis=0)
    before_lipids = block_lipid_stats(
        local,
        axes,
        conformer,
        rotations,
        anchors,
        leaflet,
        field,
        offset,
        plan,
        values_at=values_at,
        origin=origin,
    )
    t_before = time.perf_counter()
    new_rotations, new_anchors, new_conformer, tiled = relax_by_blocks(
        local,
        axes,
        conformer,
        rotations,
        anchors,
        leaflet,
        field,
        offset,
        params,
        plan,
        values_at=values_at,
        seam_iterations=seam_iterations,
        seam_half_width_a=seam_half_width_a,
        round_iterations=round_iterations,
        alternate=alternate,
        order=order,
    )
    t_relax = time.perf_counter()
    after_lipids = block_lipid_stats(
        local,
        axes,
        new_conformer,
        new_rotations,
        new_anchors,
        leaflet,
        field,
        offset,
        plan,
        values_at=values_at,
        origin=origin,
    )
    before, after = _aggregate(before_lipids), _aggregate(after_lipids)
    slide = np.linalg.norm(new_anchors - anchors, axis=1)
    after.update(
        slide_median_A=float(np.median(slide)),
        slide_p95_A=float(np.percentile(slide, 95)),
        slide_max_A=float(slide.max()),
    )
    wall = time.perf_counter() - t_start
    changed = int((new_conformer != conformer).sum())
    seam = plan.seam_distance(new_anchors[:, plan.axis])
    tiled.update(
        axis="xyz"[plan.axis],
        halo_a=float(plan.halo_a),
        n_blocks=len(plan),
        blocks=[
            {
                "index": b.index,
                "lo_a": b.lo,
                "hi_a": b.hi,
                "n_own": b.n_own,
                "n_ghost": b.n_ghost,
            }
            for b in plan
        ],
        n_own_slid_out=int(
            (
                plan.block_of(new_anchors[:, plan.axis])
                != plan.block_of(anchors[:, plan.axis])
            ).sum()
        ),
        seam_profile=seam_profile(after_lipids, seam),
        seam_profile_before=seam_profile(
            before_lipids, plan.seam_distance(anchors[:, plan.axis])
        ),
        wall_s={
            "stats_before": t_before - t_start,
            "relax": t_relax - t_before,
            "stats_after": wall - (t_relax - t_start),
        },
    )
    record.update(
        applied=True,
        iterations=int(tiled["iterations"]),
        iterations_schedule=int(params.n_iterations),
        n_conformer_changes=changed,
        conformer_change_fraction=float(changed / n_lipids),
        wall_s=float(wall),
        before=before,
        after=after,
        energy=(
            [tiled["stages"][0]["energy"][0], tiled["stages"][-1]["energy"][1]]
            if tiled["stages"]
            else None
        ),
        tiling=tiled,
    )
    # the sweeps a global run of this schedule makes (every block makes them in
    # step with the global clock)
    its = np.arange(params.n_iterations)
    record["swap_sweeps"] = int(
        (
            (its >= params.swap_start) & (its % max(params.swap_every, 1) == 0)
        ).sum()
        if params.swap_every
        else 0
    )
    logger.info(
        "Tiled packing: %d lipids in %d blocks (%s order, %d phase(s) in "
        "series), %d iterations, %.0f s; heavy atoms < 2 A %.3f %% -> %.3f "
        "%%, < 3 A %.2f %% -> %.2f %%; tilt mean %.2f / p95 %.2f deg, P depth "
        "sd %.2f A; device memory in use at most %.1f GiB.",
        n_lipids,
        len(plan),
        tiled["order"],
        len(tiled["colour_conflicts"]),
        tiled["iterations"],
        wall,
        100 * before["overlap_lt_2A"],
        100 * after["overlap_lt_2A"],
        100 * before["overlap_lt_3A"],
        100 * after["overlap_lt_3A"],
        after["tilt_mean_deg"],
        after["tilt_p95_deg"],
        after["P_depth_sd_A"],
        tiled["device_used_gib_max"],
    )
    offset_rows = 0
    leaflets = []
    for leaflet_placement in (placement.outer, placement.inner):
        rows = slice(offset_rows, offset_rows + len(leaflet_placement))
        offset_rows += len(leaflet_placement)
        leaflets.append(
            LeafletPlacement(
                anchors=new_anchors[rows].copy(),
                rotations=new_rotations[rows].copy(),
                conformer=new_conformer[rows].copy(),
                azimuths=leaflet_placement.azimuths,
                point_index=leaflet_placement.point_index,
                ensemble=ensemble,
                n_skipped=leaflet_placement.n_skipped,
                selection_backend=leaflet_placement.selection_backend,
            )
        )
    return replace(
        placement, outer=leaflets[0], inner=leaflets[1], packing=record
    )


# ======================================================================
# the placement by blocks, end to end
# ======================================================================
def place_bilayer_by_blocks(
    distance_field: ScalarField,
    lipid: Lipid | Sequence[Lipid],
    plan: BlockPlan,
    *,
    offset: float = DEFAULT_OFFSET_A,
    area_per_lipid_a2: float = DEFAULT_AREA_PER_LIPID_A2,
    sampling_depth_a: float | None = None,
    rng: np.random.Generator | None = None,
    packing: PackingParams | None = None,
    meshes: tuple | None = None,
    oversample: int = DEFAULT_OVERSAMPLE,
    seam_dither_a: float = DEFAULT_SEAM_DITHER_A,
) -> BilayerPlacement:
    """``placement.place_bilayer_on_field`` slab by slab, without relaxation.

    The same steps and the same streams as the global function: the two
    sampler seeds off a spawned stream, the outer leaflet first then the
    inner with the outer as context, the azimuths off ``rng`` and the
    conformers off a spawned stream per leaflet. The sampling is
    :func:`~polnet.sample.membranes.tiling.sample_leaflet_by_blocks` and
    the selection :func:`select_leaflet_by_blocks`, which needs
    ``packing``; without it the conformers are drawn as the plain placement
    draws them, one per site. Before the selection the sites within
    ``seam_dither_a`` of a seam are dealt to either slab by
    :func:`seam_dither`, whose draws come off a stream spawned from the
    leaflet's sampler seed: ``rng`` makes the draws it makes without the
    dither, and the same candidates go to other sites. A leaflet's
    ``point_index`` is then the index of each lipid's point in the
    sampler's list, its rows in the dithered order. The relaxation
    is :func:`pack_leaflets_by_blocks`.

    Args:
        distance_field (ScalarField): The whole signed distance field, on
            the host.
        lipid (Lipid | Sequence[Lipid]): The conformers. A single
            ``Lipid`` is an ensemble of one.
        plan (BlockPlan): The slabs (no lipid yet).
        offset (float): Mid-surface-to-phosphorus distance in A.
        area_per_lipid_a2 (float): Target area per lipid in A^2, the same
            for both leaflets.
        sampling_depth_a (float | None): Depth ``|d|`` in A at which the
            leaflets are sampled, within ``(0, offset]``; ``None`` samples
            the phosphate plane ``d = +/-offset``.
        rng (np.random.Generator | None): The caller's generator; ``None``
            draws fresh entropy.
        packing (PackingParams | None): The packing parameters of the
            selection in context, or ``None`` for the plain draw.
        meshes (tuple | None): ``(outer, inner)`` the leaflets' iso-surface
            meshes at ``+/-depth`` when meshed already, else ``None``.
        oversample (int): The sampler's candidates per point.
        seam_dither_a (float): The dither's half width, in A
            (:data:`DEFAULT_SEAM_DITHER_A`); ``0`` selects on the sampler's
            slab-major list.

    Returns:
        BilayerPlacement: The placement, with
        ``tiling = {"seam_dither": ...}``: the width applied and, per
        leaflet, the sites within it of a seam and those dealt to the slab
        they do not lie in (:func:`place_lipids_by_blocks` completes
        the record).

    Raises:
        ValueError: If ``offset`` or ``area_per_lipid_a2`` is not > 0, or
            ``sampling_depth_a`` is outside ``(0, offset]``.
    """
    from dataclasses import replace

    from .placement import _SEED_RANGE, place_leaflet

    if isinstance(lipid, Lipid):
        lipid = [lipid]
    distance = float(offset)
    if not distance > 0.0:
        raise ValueError(f"offset must be > 0, got {distance}")
    depth = distance if sampling_depth_a is None else float(sampling_depth_a)
    if not 0.0 < depth <= distance:
        raise ValueError(
            "sampling_depth_a must be in (0, offset] = (0, "
            f"{distance}], got {depth}"
        )
    anchor_shift = distance - depth
    target_spacing = spacing_from_area_per_lipid(area_per_lipid_a2)
    generator = np.random.default_rng() if rng is None else rng
    seeds = _conformer_generator(generator).integers(0, _SEED_RANGE, size=2)
    has_phosphate_plane = (True, True)
    if anchor_shift > 0.0:
        has_phosphate_plane = tuple(
            mesh_area(marching_cubes(distance_field, sign * distance)) > 0.0
            for sign in (+1.0, -1.0)
        )
    meshes = (None, None) if meshes is None else meshes
    leaflets, areas = [], []
    context = None
    dither = {
        "width_a": 0.0,
        "n_in_window": [],
        "n_moved": [],
    }
    for side, (sign, seed, mesh, present) in enumerate(
        zip((+1.0, -1.0), seeds, meshes, has_phosphate_plane)
    ):
        if present:
            points, tails, block, area = sample_leaflet_by_blocks(
                distance_field,
                sign * depth,
                plan,
                target_spacing,
                int(seed),
                anchor_shift,
                oversample=oversample,
                mesh=mesh,
            )
        else:
            points = tails = np.empty((0, 3), dtype=np.float64)
            block, area = np.zeros(0, dtype=np.int64), 0.0
        order, spread, n_in_window, n_moved = None, 0.0, 0, 0
        if (
            packing is not None
            and seam_dither_a > 0.0
            and len(plan) > 1
            and len(points)
        ):
            coordinate = points[:, plan.axis]
            order, block, spread = seam_dither(
                coordinate,
                plan,
                seam_dither_a,
                np.random.default_rng(int(seed)).spawn(1)[0],
            )
            n_in_window = int((plan.seam_distance(coordinate) < spread).sum())
            n_moved = int((block != plan.block_of(coordinate[order])).sum())
            points, tails = points[order], tails[order]
            dither["width_a"] = spread
            logger.info(
                "Seam dither (%s leaflet): %d of %d sites within %.0f A of a "
                "seam, %d dealt to the slab they do not lie in.",
                ("outer", "inner")[side],
                n_in_window,
                len(points),
                spread,
                n_moved,
            )
        if packing is None:
            leaflet = place_leaflet(lipid, points, tails, generator)
        else:
            leaflet = select_leaflet_by_blocks(
                lipid,
                points,
                tails,
                block,
                plan,
                generator,
                packing,
                context,
                spread_a=spread,
            )
        if order is not None:
            leaflet = replace(leaflet, point_index=order[leaflet.point_index])
        dither["n_in_window"].append(n_in_window)
        dither["n_moved"].append(n_moved)
        leaflets.append(leaflet)
        areas.append(area)
        context = leaflet if packing is not None else None
    return BilayerPlacement(
        outer=leaflets[0],
        inner=leaflets[1],
        offset=distance,
        area_per_lipid_a2=float(area_per_lipid_a2),
        outer_mesh_area_a2=areas[0],
        inner_mesh_area_a2=areas[1],
        sampling_depth_a=None if sampling_depth_a is None else depth,
        tiling={
            "seam_dither": dither,
        },
    )


def estimate_lipid_count(
    distance_field: ScalarField, depth: float, area_per_lipid_a2: float
) -> tuple[int, tuple]:
    """Return the lipid count the sampler will produce on both leaflets.

    The hexagonal-packing count of the leaflets' iso-surfaces at
    ``+/-depth`` (the sampler's count is exact), from the meshes the
    sampling by blocks then reuses.

    Args:
        distance_field (ScalarField): The signed distance field.
        depth (float): Depth ``|d|`` of the sampled surfaces, in A.
        area_per_lipid_a2 (float): Target area per lipid in A^2.

    Returns:
        tuple[int, tuple]: ``(n, (outer_mesh, inner_mesh))``: the count and
        the two meshes, each a ``(points, triangles)`` pair.

    Raises:
        ValueError: If ``area_per_lipid_a2`` is not > 0.
    """
    spacing = spacing_from_area_per_lipid(area_per_lipid_a2)
    meshes = tuple(
        marching_cubes(distance_field, sign * float(depth))
        for sign in (+1.0, -1.0)
    )
    n = sum(
        int(round(target_count_for_spacing(mesh_area(mesh), spacing)))
        for mesh in meshes
        if mesh_area(mesh) > 0.0
    )
    return n, meshes


def place_lipids_by_blocks(
    distance_field: ScalarField,
    ensemble: Sequence[Lipid],
    *,
    offset_a: float,
    area_per_lipid_a2: float,
    sampling_depth_a: float | None,
    rng: np.random.Generator,
    packing: PackingParams,
    tiling: TilingParams,
    n_blocks: int,
    meshes: tuple | None = None,
    values_at: Callable[[ScalarField, np.ndarray], np.ndarray],
) -> BilayerPlacement:
    """``lipids.place_lipids`` by blocks, end to end.

    The plan, the sampling and the selection by blocks
    (:func:`place_bilayer_by_blocks`) and the relaxation by
    blocks (:func:`pack_leaflets_by_blocks`).

    Args:
        distance_field (ScalarField): The whole signed distance field, on
            the host.
        ensemble (Sequence[Lipid]): The conformers.
        offset_a (float): Mid-surface-to-phosphorus distance in A.
        area_per_lipid_a2 (float): Target area per lipid in A^2, the same
            for both leaflets.
        sampling_depth_a (float | None): Depth ``|d|`` in A at which the
            leaflets are sampled; ``None`` samples the phosphate plane.
        rng (np.random.Generator): The caller's generator.
        packing (PackingParams): The packing parameters
            (``backend = "gpu"``).
        tiling (TilingParams): The knobs of the placement by blocks.
        n_blocks (int): Number of slabs of the plan.
        meshes (tuple | None): ``(outer, inner)`` the leaflets' iso-surface
            meshes when meshed already (:func:`estimate_lipid_count`),
            else ``None``.
        values_at (Callable[[ScalarField, np.ndarray], np.ndarray]):
            ``(field, points) -> (P,)`` trilinear interpolant of the field
            (``lipids.field_values_at``).

    Returns:
        BilayerPlacement: The packed placement, with ``packing`` (the tiled
        record: ``tiled = True``) and ``tiling`` (the plan, the seam dither,
        the seam profile, the seam pass, the device memory) set.

    Raises:
        ValueError: If ``n_blocks`` is less than 1, or
            :func:`place_bilayer_by_blocks` refuses ``offset_a``,
            ``area_per_lipid_a2`` or ``sampling_depth_a``.
    """
    plan = BlockPlan.from_grid(
        distance_field.origin,
        distance_field.spacing,
        distance_field.values.shape,
        n_blocks=int(n_blocks),
        halo_a=tiling.halo_a,
        axis=tiling.axis_index,
    )
    t_start = time.perf_counter()
    placement = place_bilayer_by_blocks(
        distance_field,
        ensemble,
        plan,
        offset=offset_a,
        area_per_lipid_a2=area_per_lipid_a2,
        sampling_depth_a=sampling_depth_a,
        rng=rng,
        packing=packing,
        meshes=meshes,
        seam_dither_a=tiling.seam_dither_a,
    )
    t_place = time.perf_counter() - t_start
    packed = pack_leaflets_by_blocks(
        placement,
        ensemble,
        distance_field,
        offset_a,
        packing,
        plan,
        values_at=values_at,
        seam_iterations=tiling.seam_iterations,
        seam_half_width_a=tiling.seam_half_width_a,
        round_iterations=tiling.round_iterations,
        order=tiling.order,
    )
    record = dict(packed.packing)
    tiled = record.pop("tiling")
    record["tiled"] = True
    tiled["seam_dither"] = placement.tiling["seam_dither"]
    tiled["params"] = tiling.to_record()
    tiled["wall_s"]["sample_and_select"] = t_place
    from dataclasses import replace

    return replace(packed, packing=record, tiling=tiled)


__all__ = [
    "DEFAULT_ROUND_ITERATIONS",
    "DEFAULT_SEAM_DITHER_A",
    "DEFAULT_SEAM_HALF_WIDTH_A",
    "DEFAULT_SEAM_ITERATIONS",
    "DEFAULT_TILE_ORDER",
    "MBS_TILING_KEYS",
    "SEAM_STRATA_A",
    "TILE_ORDERS",
    "TILING_AXES",
    "TILING_MODES",
    "TilingParams",
    "block_lipid_stats",
    "estimate_lipid_count",
    "pack_leaflets_by_blocks",
    "place_bilayer_by_blocks",
    "place_lipids_by_blocks",
    "relax_by_blocks",
    "seam_dither",
    "seam_profile",
    "select_leaflet_by_blocks",
]
