"""The memory-lean label and band code gives the bits of a plain reference.

The lean forms re-arrange the same arithmetic: the trilinear band
interpolation evaluated in slabs, the label pointer kept in float64
through the dilation, the claim and band key grids held as per-tile
int32 codes of a sorted key table, and ``cede_band`` rewriting its grids in
place. Each is pinned here against a plain reference transcription,
with ``torch.equal`` (bit equality), on the CPU and, when there is one,
on CUDA.
"""

import numpy as np
import pytest
import torch
import torch.nn.functional as F

from polnet.render import density as rd
from polnet.render import labels as rl

DEVICES = ["cpu"] + (["cuda"] if torch.cuda.is_available() else [])
BITS = rl.INSTANCE_BITS


# ----------------------------------------------------------- reference
def _grow_labels_reference(key_grid, mask, shape, halo):
    """Run the reference ``grow_labels``.

    The reference has an int64 pointer, converted per iteration.
    """
    device = mask.device
    n_voxels = shape[0] * shape[1] * shape[2]
    hit = key_grid > 0
    positions = torch.arange(n_voxels, dtype=torch.int64, device=device)
    index_grid = torch.where(
        hit, positions + 1, torch.zeros_like(positions)
    ).reshape(shape)
    for _ in range(halo):
        pooled = F.max_pool3d(
            index_grid.to(torch.float64)[None, None],
            kernel_size=3,
            stride=1,
            padding=1,
        )[0, 0].to(torch.int64)
        to_fill = mask & (index_grid == 0)
        new_index = torch.where(to_fill, pooled, index_grid)
        if torch.equal(new_index, index_grid):
            break
        index_grid = new_index
    index_grid = torch.where(mask, index_grid, torch.zeros_like(index_grid))
    flat_index = index_grid.reshape(-1)
    valid = flat_index > 0
    winning_key = key_grid[flat_index[valid] - 1]
    entity_out = torch.zeros(n_voxels, dtype=torch.int32, device=device)
    instance_out = torch.zeros(n_voxels, dtype=torch.int32, device=device)
    entity_out[valid] = (winning_key // BITS).to(torch.int32)
    instance_out[valid] = (winning_key % BITS).to(torch.int32)
    return entity_out.reshape(shape), instance_out.reshape(shape)


def _cede_band_reference(
    entity_grid,
    instance_grid,
    band_mask,
    band_keys,
    claim_keys,
    claim_mask,
    shape,
    halo,
):
    """Run the reference ``cede_band``.

    The reference has nested ``where`` copies and int64 keys.
    """
    claim_entity, claim_instance = _grow_labels_reference(
        claim_keys, claim_mask, shape, halo
    )
    claim = band_mask & (claim_entity > 0)
    own_entity, own_instance = rl.decode_keys(band_keys.reshape(shape))
    entity_grid = torch.where(
        claim, claim_entity, torch.where(band_mask, own_entity, entity_grid)
    )
    instance_grid = torch.where(
        claim,
        claim_instance,
        torch.where(band_mask, own_instance, instance_grid),
    )
    return entity_grid, instance_grid


def _random_scene(device, seed, shape=(14, 11, 9), n_rows=60, n_entities=4):
    """Random rows with packed keys, their code table, a mask and a band."""
    g = torch.Generator().manual_seed(seed)
    n = int(np.prod(shape))
    entity = torch.randint(1, n_entities + 1, (n_rows,), generator=g)
    instance = torch.randint(0, 2**20, (n_rows,), generator=g)
    xyz = (
        torch.rand(n_rows, 3, generator=g)
        * torch.tensor([s - 1.0 for s in shape])
    ).to(device)
    key_grid = torch.zeros(n, dtype=torch.int64, device=device)
    rl.seed_keys(
        key_grid,
        xyz,
        entity.to(device),
        instance.to(device),
        shape,
        (0, 0, 0),
        1.0,
    )
    table = rl.key_table((entity * BITS + instance).to(device))
    code_grid = torch.zeros(n, dtype=torch.int32, device=device)
    rl.seed_codes(
        code_grid,
        xyz,
        rl.encode(table, entity.to(device), instance.to(device)),
        shape,
        (0, 0, 0),
        1.0,
    )
    mask = (torch.rand(shape, generator=g) < 0.7).to(device)
    band = (torch.rand(shape, generator=g) < 0.4).to(device)
    return dict(
        shape=shape,
        key_grid=key_grid,
        code_grid=code_grid,
        table=table,
        mask=mask,
        band=band,
        g=g,
    )


# ------------------------------------------------------------ tests
@pytest.mark.parametrize("device", DEVICES)
@pytest.mark.parametrize("seed", [1, 2, 3])
def test_grow_labels_float64_pointer_matches_the_int64_round_trip(
    device, seed
):
    s = _random_scene(device, seed)
    for halo in (0, 1, 3):
        ours = rl.grow_labels(s["key_grid"], s["mask"], s["shape"], halo)
        ref = _grow_labels_reference(
            s["key_grid"], s["mask"], s["shape"], halo
        )
        assert torch.equal(ours[0], ref[0]) and torch.equal(ours[1], ref[1])


@pytest.mark.parametrize("device", DEVICES)
@pytest.mark.parametrize("seed", [4, 5])
def test_codes_keep_the_key_order_and_decode_to_the_same_ids(device, seed):
    s = _random_scene(device, seed)
    table, codes, keys = s["table"], s["code_grid"], s["key_grid"]
    # codes are 1-based positions in the sorted table: monotone in the key
    assert (
        torch.equal(table, torch.sort(table).values)
        and codes.dtype == torch.int32
    )
    set_ = keys > 0
    assert torch.equal(codes > 0, set_)
    assert torch.equal(table[codes[set_].to(torch.int64) - 1], keys[set_])
    # the same amax winner, decoded either way
    e_keys, i_keys = rl.decode_keys(keys)
    e_codes, i_codes = rl.decode_codes(codes, table)
    assert torch.equal(e_keys, e_codes) and torch.equal(i_keys, i_codes)
    for halo in (0, 2):
        a = rl.grow_labels(keys, s["mask"], s["shape"], halo)
        b = rl.grow_labels(codes, s["mask"], s["shape"], halo, key_table=table)
        assert torch.equal(a[0], b[0]) and torch.equal(a[1], b[1])


@pytest.mark.parametrize("device", DEVICES)
def test_seed_band_code_is_seed_band(device):
    shape = (6, 5, 4)
    n = int(np.prod(shape))
    g = torch.Generator().manual_seed(9)
    band = (torch.rand(n, generator=g) < 0.5).to(device)
    keys = (
        torch.where(
            torch.rand(n, generator=g) < 0.3,
            torch.tensor(3 * BITS + 7),
            torch.tensor(0),
        )
        .to(torch.int64)
        .to(device)
    )
    table = rl.key_table(
        torch.tensor([3 * BITS + 7, 2 * BITS, 5 * BITS + 1], device=device)
    )
    codes = torch.zeros(n, dtype=torch.int32, device=device)
    codes[keys > 0] = rl.encode_one(table, 3, 7)
    rl.seed_band(keys, band, 2)
    rl.seed_band_code(codes, band, rl.encode_one(table, 2))
    e_keys, i_keys = rl.decode_keys(keys)
    e_codes, i_codes = rl.decode_codes(codes, table)
    assert torch.equal(e_keys, e_codes) and torch.equal(i_keys, i_codes)


@pytest.mark.parametrize("device", DEVICES)
@pytest.mark.parametrize("seed", [6, 7, 8])
def test_cede_band_in_place_matches_the_nested_where(device, seed):
    s = _random_scene(device, seed)
    shape, n = s["shape"], int(np.prod(s["shape"]))
    entity = (
        torch.randint(0, 5, shape, generator=s["g"]).to(torch.int32).to(device)
    )
    instance = (
        torch.randint(0, 99, shape, generator=s["g"])
        .to(torch.int32)
        .to(device)
    )
    band_keys = torch.where(
        s["band"].reshape(-1), s["key_grid"], torch.zeros_like(s["key_grid"])
    )
    t = _random_scene(
        device, seed + 100
    )  # another row set: the "other entities"
    claim_mask = (torch.rand(shape, generator=s["g"]) < 0.5).to(device)
    ref = _cede_band_reference(
        entity.clone(),
        instance.clone(),
        s["band"],
        band_keys,
        t["key_grid"],
        claim_mask,
        shape,
        2,
    )
    e, i = entity.clone(), instance.clone()
    out = rl.cede_band(
        e, i, s["band"], band_keys, t["key_grid"], claim_mask, shape, 2
    )
    assert out[0] is e and out[1] is i  # rewritten in place
    assert torch.equal(e, ref[0]) and torch.equal(i, ref[1])
    e, i = entity.clone(), instance.clone()
    # with the tables of both grids (one table per tile in the renderer:
    # here each grid has its own rows, so the test rebuilds one table over
    # both row sets)
    both = rl.key_table(torch.cat([s["table"], t["table"]]))
    band_codes2 = torch.zeros(n, dtype=torch.int32, device=device)
    set_b = band_keys > 0
    band_codes2[set_b] = (torch.searchsorted(both, band_keys[set_b]) + 1).to(
        torch.int32
    )
    claim_codes2 = torch.zeros(n, dtype=torch.int32, device=device)
    set_c = t["key_grid"] > 0
    claim_codes2[set_c] = (
        torch.searchsorted(both, t["key_grid"][set_c]) + 1
    ).to(torch.int32)
    rl.cede_band(
        e,
        i,
        s["band"],
        band_codes2,
        claim_codes2,
        claim_mask,
        shape,
        2,
        key_table=both,
    )
    assert torch.equal(e, ref[0]) and torch.equal(i, ref[1])


@pytest.mark.parametrize("device", DEVICES)
@pytest.mark.parametrize("slabs", [(1, 8), (3, 8), (8, 1000)])
def test_interpolate_field_does_not_depend_on_the_slab(device, slabs):
    g = torch.Generator().manual_seed(11)
    field = (
        torch.rand(13, 9, 7, generator=g, dtype=torch.float64) * 50.0 - 25.0
    )
    shape, origin, v_size, spacing = (23, 17, 12), (-3.0, 1.5, 0.25), 3.0, 7.0
    a = rd._interpolate_field(
        field, spacing, shape, origin, v_size, device, slab=slabs[0]
    )
    b = rd._interpolate_field(
        field, spacing, shape, origin, v_size, device, slab=slabs[1]
    )
    assert a.dtype == torch.float64 and tuple(a.shape) == shape
    assert torch.equal(a, b)


def test_interpolate_field_matches_the_one_shot_form():
    """The slab loop equals the one-shot expression, bit for bit."""
    g = torch.Generator().manual_seed(12)
    field = torch.rand(11, 10, 9, generator=g, dtype=torch.float64) * 30.0
    shape, origin, v_size, spacing = (19, 15, 8), (2.0, -1.0, 0.5), 2.5, 4.0
    ours = rd._interpolate_field(field, spacing, shape, origin, v_size, "cpu")
    values = field.to(torch.float64)
    n_x, n_y, n_z = values.shape
    nx, ny, nz = shape
    scale = v_size / spacing

    def corners(n_out, o, n_in):
        f = (torch.arange(n_out, dtype=torch.float64) + o) * scale
        base = torch.floor(f)
        lo = base.to(torch.int64).clamp_(0, n_in - 1)
        hi = (base.to(torch.int64) + 1).clamp_(0, n_in - 1)
        return lo, hi, (f - base).clamp_(0.0, 1.0)

    i0, i1, wx = corners(nx, origin[0], n_x)
    j0, j1, wy = corners(ny, origin[1], n_y)
    k0, k1, wz = corners(nz, origin[2], n_z)
    wx, wy, wz = wx[:, None, None], wy[None, :, None], wz[None, None, :]
    gather = lambda i, j, k: values[  # noqa: E731
        i[:, None, None], j[None, :, None], k[None, None, :]
    ]
    c00 = gather(i0, j0, k0) * (1.0 - wx) + gather(i1, j0, k0) * wx
    c10 = gather(i0, j1, k0) * (1.0 - wx) + gather(i1, j1, k0) * wx
    c01 = gather(i0, j0, k1) * (1.0 - wx) + gather(i1, j0, k1) * wx
    c11 = gather(i0, j1, k1) * (1.0 - wx) + gather(i1, j1, k1) * wx
    c0 = c00 * (1.0 - wy) + c10 * wy
    c1 = c01 * (1.0 - wy) + c11 * wy
    assert torch.equal(ours, c0 * (1.0 - wz) + c1 * wz)
