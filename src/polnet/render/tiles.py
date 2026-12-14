"""Tile planning and row selection.

A render box is covered by :class:`Tile` objects, each with a halo
of extra voxels on every side so that a tile's own Fourier pass sees
the density contributed by rows anchored just outside it;
:func:`halo_voxels` sizes that halo (:func:`taper_reach` gives the
supersample taper's share of it), :func:`tile_edge` sizes the tile
itself and :func:`chunk_atoms` the atom chunks under a memory budget,
:func:`plan_tiles` covers a box with tiles, and :func:`select_rows`
picks the motif-table rows that can contribute density to one
tile-plus-halo box.
"""

import math
from collections.abc import Sequence
from dataclasses import dataclass

import numpy as np

MIN_HALO_VOXELS = 4

# Empirical, not derived: the whole-process peak memory per voxel of
# the planner's largest halo-inclusive tile, (edge + 2 * halo)^3, the
# atom chunk included. Measured in a clean process with density,
# labels and instances on, a 16777216-atom chunk, halo 4 and a 296^3
# tile, on a curvatubes scene of 1.2 M lipids and 55 membrane
# proteins: 78 B/voxel at 5 A (27 tiles, peak 1.88 GiB) and 104
# B/voxel at 10 A (8 tiles, every one a full chunk, peak 2.52 GiB;
# the per-chunk atom arrays are what is left at the peak there); 75
# B/voxel on a one-tile sphere scene at 5 A. 112 is the 10 A
# measurement with margin; at the default 4 GB budget it gives a tile
# edge of 288 for halos of 4 to 9 voxels.
BYTES_PER_VOXEL = 112

# Only this fraction of ``tile_budget_gb`` sizes the grids above; the
# rest is :func:`chunk_atoms`'s share, for the per-chunk atom arrays
# ``render_tile`` transforms and bins.
GRID_BUDGET_FRACTION = 0.75

# ``xyz`` (12 B) + ``z`` (8 B) + ``vdw`` (4 B) + ``entity`` (4 B) +
# ``instance`` (4 B) + flat voxel index (8 B), doubled for the
# transform's own intermediates.
BYTES_PER_ATOM = 64
MIN_CHUNK_ATOMS = 2**16

# Reach of the supersample taper's ringing, in coarse voxels per unit
# of ``1 / (1 - taper)`` (a narrower taper band rings further).
# Empirical, not derived.
TAPER_REACH_VOXELS = 2.5

MIN_TILE_EDGE = 128
TILE_EDGE_MULTIPLE = 32


@dataclass
class Tile:
    """One tile of the render box, halo excluded.

    Attributes:
        origin (tuple[int, int, int]): ``(ox, oy, oz)``, the tile's voxel
            origin in the box.
        shape (tuple[int, int, int]): ``(nx, ny, nz)``, the tile's
            voxel extent.
    """

    origin: tuple[int, int, int]
    shape: tuple[int, int, int]


def taper_reach(v_size: float, supersample: int, taper: float) -> float:
    """Extra halo reach, in A, of the supersample taper.

    ``TAPER_REACH_VOXELS * v_size / (1 - taper)`` when
    ``supersample > 1`` and ``taper < 1``, else ``0``.

    Args:
        v_size (float): Render voxel size, in A.
        supersample (int): Supersampling factor.
        taper (float): ``RenderConfig.supersample_taper``.

    Returns:
        float: Reach in A, to pass to :func:`halo_voxels`.
    """
    if supersample > 1 and taper < 1.0:
        return TAPER_REACH_VOXELS * v_size / (1.0 - taper)
    return 0.0


def halo_voxels(
    sigma_max_A: float,
    r_vdw_max_A: float,
    texture_length_A: float,
    v_size: float,
    texture_amplitude: float = 0.0,
    taper_reach_A: float = 0.0,
) -> int:
    """Halo width, in voxels.

    ``h = ceil((4 * sigma_max + r_vdw_max + 4 * l + taper_reach) /
    v_size) + 1``, minimum :data:`MIN_HALO_VOXELS`. The ``4 * l`` term
    (``l`` = ``texture_length_A``) only applies when the texture is on,
    that is when ``texture_amplitude > 0``.

    Args:
        sigma_max_A (float): ``max(sigma_density, sigma_occ)``, in A.
        r_vdw_max_A (float): Largest van der Waals radius of the
            rendered atoms, in A.
        texture_length_A (float): Ice texture correlation length, in A.
        v_size (float): Render voxel size, in A.
        texture_amplitude (float): Ice texture amplitude; the ``4 * l``
            term is included only when this is greater than zero.
        taper_reach_A (float): Extra reach of the supersample taper, in
            A (:func:`taper_reach`).

    Returns:
        int: Halo width in voxels, at least :data:`MIN_HALO_VOXELS`.
    """
    texture_term = 4.0 * texture_length_A if texture_amplitude > 0 else 0.0
    reach = 4.0 * sigma_max_A + r_vdw_max_A + texture_term + taper_reach_A
    halo = math.ceil(reach / v_size) + 1
    return max(halo, MIN_HALO_VOXELS)


def tile_edge(tile_budget_gb: float, halo: int, supersample: int = 1) -> int:
    """Tile edge length, in voxels, under a per-tile memory budget.

    The grids the budget sizes cover the tile plus its halo on every
    side, so ``n = floor((GRID_BUDGET_FRACTION * tile_budget_gb *
    2**30 / BYTES_PER_VOXEL) ** (1/3)) - 2 * halo`` (the grids' own
    share of the budget, :func:`chunk_atoms` taking the rest),
    rounded down to a multiple of :data:`TILE_EDGE_MULTIPLE`, never
    below :data:`MIN_TILE_EDGE`. The grids are allocated at the fine
    shape when ``supersample > 1``, so the grid budget is divided by
    ``supersample**3`` before the cube root.

    Args:
        tile_budget_gb (float): Per-tile memory budget, in units of
            ``2**30`` bytes.
        halo (int): Halo width in voxels, added on every side of the
            tile (:func:`halo_voxels`).
        supersample (int): Supersampling factor of the render.

    Returns:
        int: Tile edge length in voxels, at least :data:`MIN_TILE_EDGE`.
    """
    grid_bytes = GRID_BUDGET_FRACTION * tile_budget_gb * 2**30
    raw = (grid_bytes / supersample**3 / BYTES_PER_VOXEL) ** (1.0 / 3.0)
    edge = math.floor(raw) - 2 * halo
    edge = (edge // TILE_EDGE_MULTIPLE) * TILE_EDGE_MULTIPLE
    return max(edge, MIN_TILE_EDGE)


def chunk_atoms(tile_budget_gb: float) -> int:
    """Per-chunk posed-atom count budget for the atom transform.

    ``floor(0.25 * tile_budget_gb * 2**30 / BYTES_PER_ATOM)``
    (the atom transform's share of the budget, the complement of
    :func:`tile_edge`'s :data:`GRID_BUDGET_FRACTION`), never
    below :data:`MIN_CHUNK_ATOMS`.

    Args:
        tile_budget_gb (float): Per-tile memory budget, in units of
            ``2**30`` bytes.

    Returns:
        int: Budget of ``n_rows * atoms.n_atoms`` per chunk, at
        least :data:`MIN_CHUNK_ATOMS`.
    """
    atom_bytes = (1.0 - GRID_BUDGET_FRACTION) * tile_budget_gb * 2**30
    raw = math.floor(atom_bytes / BYTES_PER_ATOM)
    return max(raw, MIN_CHUNK_ATOMS)


def plan_tiles(box_shape: Sequence[int], edge: int) -> list[Tile]:
    """Cover a box with tiles of at most ``edge`` voxels per axis.

    The last tile on each axis is clipped to the box, so tiles need
    not divide the box evenly. Halo is not part of ``shape``; a
    consumer adds it separately per tile.

    Args:
        box_shape (Sequence[int]): ``(nx, ny, nz)`` of the box,
            in voxels.
        edge (int): Maximum tile extent per axis, in voxels, at least 1.

    Returns:
        list[Tile]: Tiles covering every voxel of the box exactly once,
        the x origin varying slowest and the z origin fastest.
    """
    box_shape = tuple(int(s) for s in box_shape)
    edge = int(edge)
    axis_spans = [
        [(start, min(edge, size - start)) for start in range(0, size, edge)]
        for size in box_shape
    ]
    tiles = []
    for ox, nx in axis_spans[0]:
        for oy, ny in axis_spans[1]:
            for oz, nz in axis_spans[2]:
                tiles.append(Tile(origin=(ox, oy, oz), shape=(nx, ny, nz)))
    return tiles


def select_rows(
    xyz: np.ndarray,
    radius_A: np.ndarray,
    tile: Tile,
    halo: int,
    v_size: float,
) -> np.ndarray:
    """Select the rows whose bounding sphere reaches into a tile.

    The tile-plus-halo box is ``[(origin - halo) * v_size, (origin +
    shape + halo) * v_size]`` per axis, voxel centres at ``i *
    v_size``. A row is selected when its
    bounding sphere intersects that box, i.e. when the squared
    distance from its centre to the box (zero if the centre already
    lies inside) does not exceed its squared radius; a sphere whose
    surface exactly touches the box counts as intersecting.

    Args:
        xyz (np.ndarray): float array of shape ``(N, 3)``, row centres
            in A.
        radius_A (np.ndarray): float array of shape ``(N,)``, bounding
            radii in A.
        tile (Tile): The tile, halo excluded.
        halo (int): Halo width in voxels, added on every side.
        v_size (float): Render voxel size in A.

    Returns:
        np.ndarray: Boolean array of shape ``(N,)``.
    """
    origin = np.asarray(tile.origin, dtype=np.float64)
    shape = np.asarray(tile.shape, dtype=np.float64)
    lo = (origin - halo) * v_size
    hi = (origin + shape + halo) * v_size
    clamped = np.clip(xyz, lo, hi)
    dist2 = np.sum((xyz - clamped) ** 2, axis=1)
    return dist2 <= radius_A**2
