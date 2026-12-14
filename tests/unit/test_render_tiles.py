"""Unit tests for ``polnet.render.tiles``."""

import math

import numpy as np

from polnet.render import tiles as rt


def test_tile_edge_at_4gb_halo_15():
    # (0.75 * 4 * 2**30 / 96) ** (1/3) = 322.54..., floor 322.
    # 322 - 2*15 = 292; 292 // 32 * 32 = 288.
    assert rt.tile_edge(4.0, 15) == 256


def test_tile_edge_at_4gb_halo_7():
    # Same 322 grid edge; 322 - 2*7 = 308; 308 // 32 * 32 = 288.
    assert rt.tile_edge(4.0, 7) == 288


def test_tile_edge_floors_to_minimum():
    assert rt.tile_edge(0.01, 15) == 128


def test_chunk_atoms_scales_with_budget():
    # 0.25 * budget_bytes / 64; doubling the budget doubles the result
    # while both stay above the floor.
    small = rt.chunk_atoms(4.0)
    large = rt.chunk_atoms(8.0)
    assert small == math.floor(0.25 * 4.0 * 2**30 / rt.BYTES_PER_ATOM)
    assert large == 2 * small


def test_chunk_atoms_floors_to_minimum():
    assert rt.chunk_atoms(1e-6) == rt.MIN_CHUNK_ATOMS


def test_halo_voxels_example_is_minimum():
    sigma_max = 0.225 * 10.0
    value = rt.halo_voxels(
        sigma_max_A=sigma_max,
        r_vdw_max_A=2.0,
        texture_length_A=3.0,
        v_size=10.0,
        texture_amplitude=0.0,
    )
    assert value == 4


def test_halo_voxels_above_minimum():
    value = rt.halo_voxels(
        sigma_max_A=20.0,
        r_vdw_max_A=2.0,
        texture_length_A=3.0,
        v_size=10.0,
        texture_amplitude=0.0,
    )
    # ceil((4*20 + 2) / 10) + 1 = ceil(8.2) + 1 = 10.
    assert value == 10


def test_halo_voxels_texture_term_only_when_amplitude_on():
    off = rt.halo_voxels(1.0, 1.0, 100.0, 1.0, texture_amplitude=0.0)
    on = rt.halo_voxels(1.0, 1.0, 100.0, 1.0, texture_amplitude=0.1)
    assert on > off


def test_plan_tiles_covers_every_voxel_exactly_once():
    box_shape = (300, 300, 250)
    tiles = rt.plan_tiles(box_shape, 128)
    counts = np.zeros(box_shape, dtype=np.int32)
    for tile in tiles:
        ox, oy, oz = tile.origin
        nx, ny, nz = tile.shape
        counts[ox : ox + nx, oy : oy + ny, oz : oz + nz] += 1
    assert np.all(counts == 1)


def test_plan_tiles_last_tile_clipped():
    tiles = rt.plan_tiles((300, 300, 250), 128)
    max_x = max(t.origin[0] + t.shape[0] for t in tiles)
    max_y = max(t.origin[1] + t.shape[1] for t in tiles)
    max_z = max(t.origin[2] + t.shape[2] for t in tiles)
    assert (max_x, max_y, max_z) == (300, 300, 250)


def test_select_rows_touching_halo_included_one_voxel_past_excluded():
    tile = rt.Tile(origin=(0, 0, 0), shape=(10, 10, 10))
    v_size = 2.0
    halo = 2
    # Box hi edge per axis: (0 + 10 + 2) * 2.0 = 24.0.
    # First row's sphere touches the box exactly (distance ==
    # radius); the second is shifted one voxel (v_size) further
    # out, so its distance exceeds its radius.
    xyz = np.array([[29.0, 10.0, 10.0], [31.0, 10.0, 10.0]], dtype=np.float64)
    radius_A = np.array([5.0, 5.0], dtype=np.float64)

    selected = rt.select_rows(xyz, radius_A, tile, halo, v_size)

    assert list(selected) == [True, False]


def test_tile_edge_supersampled():
    # Grid budget / 8 before the cube root: (0.75 * 4 * 2**30 / 8 / 112)
    # ** (1/3) with 112 bytes per voxel = 153.3, floor 153; 153 - 8 =
    # 145 -> 128, and 153 - 22 = 131 -> 128 (the floor, which is also
    # the multiple).
    assert rt.tile_edge(4.0, 4, 2) == 128
    assert rt.tile_edge(4.0, 11, 2) == 128
    assert rt.tile_edge(4.0, 15) == 256


def test_tile_edge_supersample_one_is_default():
    assert rt.tile_edge(4.0, 7, 1) == rt.tile_edge(4.0, 7)


def test_taper_reach():
    assert math.isclose(rt.taper_reach(10.8, 2, 0.7), 90.0)
    assert rt.taper_reach(10.8, 1, 0.7) == 0.0
    assert rt.taper_reach(10.8, 2, 1.0) == 0.0


def test_halo_voxels_with_taper_reach():
    # ceil((4*2.25 + 2 + 90) / 10.8) + 1 = ceil(9.35) + 1 = 11.
    value = rt.halo_voxels(
        sigma_max_A=2.25,
        r_vdw_max_A=2.0,
        texture_length_A=3.0,
        v_size=10.8,
        taper_reach_A=90.0,
    )
    assert value == 11
