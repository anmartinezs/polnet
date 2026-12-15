"""Unit tests for ``polnet.render.labels`` on synthetic id grids."""

import numpy as np
import pytest
import torch

from polnet.render import labels as rl

DEVICES = ["cpu"] + (["cuda"] if torch.cuda.is_available() else [])


@pytest.fixture(params=DEVICES)
def device(request):
    return request.param


def _rows_to_tensors(rows, device):
    """Pack a list of ``(x, y, z, entity, instance)`` rows.

    Returns:
        tuple: ``(xyz, entity, instance)`` tensors on ``device``.
    """
    arr = np.asarray(rows, dtype=np.float64)
    xyz = torch.as_tensor(arr[:, :3], dtype=torch.float32, device=device)
    entity = torch.as_tensor(arr[:, 3], dtype=torch.int32, device=device)
    instance = torch.as_tensor(arr[:, 4], dtype=torch.int32, device=device)
    return xyz, entity, instance


def _label_tile(xyz, entity, instance, mask, shape, origin, v_size, halo):
    """``seed_keys`` + ``grow_labels`` in one call.

    A thin combinator so this file's cases label a tile with one call.
    """
    device = mask.device
    shape = tuple(int(s) for s in shape)
    n_voxels = shape[0] * shape[1] * shape[2]
    key_grid = torch.zeros(n_voxels, dtype=torch.int64, device=device)
    rl.seed_keys(key_grid, xyz, entity, instance, shape, origin, v_size)
    return rl.grow_labels(key_grid, mask, shape, halo)


@pytest.mark.parametrize("halo", [0, 3, 6, 10])
def test_dilation_matches_chebyshev_reach(device, halo):
    shape = (21, 21, 21)
    center = 10
    radius = 6.0

    grid = np.indices(shape)
    dx = grid[0] - center
    dy = grid[1] - center
    dz = grid[2] - center
    euclid = np.sqrt(dx**2 + dy**2 + dz**2)
    chebyshev = np.maximum(np.abs(dx), np.maximum(np.abs(dy), np.abs(dz)))
    seed_mask = euclid <= radius
    expected_labelled = seed_mask & (chebyshev <= halo)

    mask = torch.as_tensor(seed_mask, device=device)
    xyz, entity, instance = _rows_to_tensors(
        [(center, center, center, 7, 42)], device
    )

    entity_grid, instance_grid = _label_tile(
        xyz, entity, instance, mask, shape, (0, 0, 0), 1.0, halo
    )

    expected = torch.as_tensor(expected_labelled, device=device)
    assert torch.equal(entity_grid != 0, expected)
    assert torch.equal(instance_grid != 0, expected)
    assert torch.all(entity_grid[expected] == 7)
    assert torch.all(instance_grid[expected] == 42)
    assert torch.all(entity_grid[~expected] == 0)
    assert torch.all(instance_grid[~expected] == 0)


def test_contested_voxel_highest_entity_wins(device):
    shape = (8, 8, 8)
    mask = torch.ones(shape, dtype=torch.bool, device=device)

    # Two atoms round to the same voxel: entity 3 (instance 10) and
    # entity 5 (instance 20). Entity 5 must win, with its own
    # instance, not entity 3's.
    rows = [
        (4.0, 4.0, 4.0, 3, 10),
        (4.2, 4.1, 3.9, 5, 20),
    ]
    xyz, entity, instance = _rows_to_tensors(rows, device)

    entity_grid, instance_grid = _label_tile(
        xyz, entity, instance, mask, shape, (0, 0, 0), 1.0, 0
    )

    assert entity_grid[4, 4, 4].item() == 5
    assert instance_grid[4, 4, 4].item() == 20


def test_contested_voxel_same_entity_highest_instance_wins(device):
    """Within one entity, the highest instance id wins.

    The key is ``entity * 2**32 + instance``, so a same-entity tie is
    decided by instance id alone, not by a row's position in the atom
    arrays (the chunked render gives rows no fixed position).
    """
    shape = (8, 8, 8)
    mask = torch.ones(shape, dtype=torch.bool, device=device)

    rows = [
        (4.0, 4.0, 4.0, 5, 20),
        (4.2, 4.1, 3.9, 5, 7),
    ]
    xyz, entity, instance = _rows_to_tensors(rows, device)

    entity_grid, instance_grid = _label_tile(
        xyz, entity, instance, mask, shape, (0, 0, 0), 1.0, 0
    )

    assert entity_grid[4, 4, 4].item() == 5
    assert instance_grid[4, 4, 4].item() == 20


def test_pair_invariant_under_random_overlap(device):
    rng = np.random.default_rng(0)
    shape = (12, 12, 12)
    mask = torch.ones(shape, dtype=torch.bool, device=device)

    n_rows = 30
    entity_per_row = rng.integers(1, 6, size=n_rows)
    # Instance ids deliberately shuffled so they carry no correlation
    # with entity ids or placement order.
    instance_per_row = rng.permutation(np.arange(1, n_rows + 1))

    rows = []
    for r in range(n_rows):
        centre = rng.uniform(2.0, 9.0, size=3)
        n_atoms = rng.integers(2, 5)
        offsets = rng.uniform(-0.6, 0.6, size=(n_atoms, 3))
        for off in offsets:
            x, y, z = centre + off
            rows.append((x, y, z, entity_per_row[r], instance_per_row[r]))

    xyz, entity, instance = _rows_to_tensors(rows, device)
    entity_grid, instance_grid = _label_tile(
        xyz, entity, instance, mask, shape, (0, 0, 0), 1.0, 2
    )

    assert torch.equal(entity_grid != 0, instance_grid != 0)

    valid_pairs = {
        (int(entity_per_row[r]), int(instance_per_row[r]))
        for r in range(n_rows)
    }
    ent_np = entity_grid.reshape(-1).cpu().numpy()
    inst_np = instance_grid.reshape(-1).cpu().numpy()
    nonzero = ent_np != 0
    for e_val, i_val in zip(ent_np[nonzero], inst_np[nonzero]):
        assert (int(e_val), int(i_val)) in valid_pairs


def test_empty_input_returns_zeros(device):
    shape = (6, 6, 6)
    mask = torch.ones(shape, dtype=torch.bool, device=device)
    xyz = torch.zeros((0, 3), dtype=torch.float32, device=device)
    entity = torch.zeros((0,), dtype=torch.int32, device=device)
    instance = torch.zeros((0,), dtype=torch.int32, device=device)

    entity_grid, instance_grid = _label_tile(
        xyz, entity, instance, mask, shape, (0, 0, 0), 1.0, 3
    )

    assert torch.all(entity_grid == 0)
    assert torch.all(instance_grid == 0)
    assert entity_grid.dtype == torch.int32
    assert instance_grid.dtype == torch.int32


def test_pointer_dilation_exact_above_2_pow_24_voxels():
    """Pointers above 2**24 survive the pool.

    A 260^3 grid holds 1.76e7 voxels, more than float32 can index
    exactly. One seed near the end of the flat grid is grown into a
    3x3x3 mask around it; every grown voxel must decode to the seed's
    entity and instance, which a float32 round trip of the pointer
    does not deliver.
    """
    shape = (260, 260, 260)
    n_voxels = shape[0] * shape[1] * shape[2]
    assert n_voxels > 2**24
    seed = (258, 257, 259)
    key_grid = torch.zeros(n_voxels, dtype=torch.int64)
    xyz = torch.tensor([seed], dtype=torch.float32)
    entity = torch.tensor([7], dtype=torch.int32)
    instance = torch.tensor([123], dtype=torch.int32)
    rl.seed_keys(key_grid, xyz, entity, instance, shape, (0, 0, 0), 1.0)
    mask = torch.zeros(shape, dtype=torch.bool)
    mask[257:260, 256:259, 258:260] = True

    entity_grid, instance_grid = rl.grow_labels(key_grid, mask, shape, 2)

    assert torch.all(entity_grid[mask] == 7)
    assert torch.all(instance_grid[mask] == 123)
    assert int((entity_grid != 0).sum()) == int(mask.sum())


def test_seed_keys_accumulates_across_chunks(device):
    """Seeding in chunks matches seeding all at once.

    ``density.render_tile`` calls :func:`polnet.render.labels.
    seed_keys` once per chunk into the same key grid; this checks
    that splitting one row set into two ``seed_keys`` calls gives the
    same grown labels as one call over the whole set.
    """
    shape = (12, 12, 12)
    mask = torch.ones(shape, dtype=torch.bool, device=device)
    rows = [
        (3.0, 3.0, 3.0, 2, 1),
        (3.1, 3.0, 3.0, 2, 1),
        (8.0, 8.0, 8.0, 4, 9),
    ]
    xyz, entity, instance = _rows_to_tensors(rows, device)

    whole = torch.zeros(12**3, dtype=torch.int64, device=device)
    rl.seed_keys(whole, xyz, entity, instance, shape, (0, 0, 0), 1.0)

    chunked = torch.zeros(12**3, dtype=torch.int64, device=device)
    rl.seed_keys(
        chunked, xyz[:2], entity[:2], instance[:2], shape, (0, 0, 0), 1.0
    )
    rl.seed_keys(
        chunked, xyz[2:], entity[2:], instance[2:], shape, (0, 0, 0), 1.0
    )

    assert torch.equal(whole, chunked)
    entity_grid, _ = rl.grow_labels(chunked, mask, shape, 2)
    assert entity_grid[3, 3, 3].item() == 2
    assert entity_grid[8, 8, 8].item() == 4


def test_cpu_cuda_agree():
    if not torch.cuda.is_available():
        pytest.skip("no CUDA device visible")

    rng = np.random.default_rng(1)
    shape = (16, 16, 16)
    mask_np = rng.uniform(size=shape) > 0.2

    n_rows = 40
    rows = []
    for r in range(n_rows):
        x, y, z = rng.uniform(1.0, 14.0, size=3)
        entity_id = rng.integers(1, 8)
        rows.append((x, y, z, entity_id, r + 1))

    for dev in ("cpu", "cuda"):
        xyz, entity, instance = _rows_to_tensors(rows, dev)
        mask = torch.as_tensor(mask_np, device=dev)
        if dev == "cpu":
            entity_cpu, instance_cpu = _label_tile(
                xyz, entity, instance, mask, shape, (0, 0, 0), 1.0, 3
            )
        else:
            entity_cuda, instance_cuda = _label_tile(
                xyz, entity, instance, mask, shape, (0, 0, 0), 1.0, 3
            )

    assert torch.equal(entity_cpu, entity_cuda.cpu())
    assert torch.equal(instance_cpu, instance_cuda.cpu())
