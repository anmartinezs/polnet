"""Entity and instance label volumes for one rendered tile.

Each posed atom scatters its ``(entity, instance)`` id pair to its
nearest voxel as one packed key, ``entity * 2**32 + instance``; a
contested voxel keeps the highest key (``amax``). The seeded keys are
then grown into a caller-supplied boolean mask by iterated 3x3x3
max-pool dilation, so voxels inside a body that hold no atom centre
carry that body's labels. The mask (the occupancy threshold) is the
caller's choice (:mod:`polnet.render.engine`).

* :func:`seed_keys`, :func:`seed_band`: scatter one chunk's atoms, or
  a lipid membrane's band, into an int64 key grid.
* :func:`key_table`, :func:`encode`, :func:`encode_one`,
  :func:`seed_codes`, :func:`seed_band_code`: the same seeding on an
  int32 code grid, a code being the 1-based position of a key in the
  tile's sorted key table (same order, hence the same ``amax`` winner).
* :func:`decode_keys`, :func:`decode_codes`: the ids of a key or code grid.
* :func:`grow_labels`: the dilation, and the decoding of each voxel's
  winning key.
* :func:`cede_band`: hands the band voxels to the entity whose own
  occupancy claims them.
"""

from collections.abc import Sequence

import torch
import torch.nn.functional as F

# Key encoding: a set voxel's key is always > 0
# because entity id 0 is never assigned (the sample stage's entity
# counter starts at 1); key 0 is reserved for "unset".
_INSTANCE_BITS = 2**32
#: The packed key of ``(entity, instance)`` is ``entity * INSTANCE_BITS
#: + instance`` (public, for building a :func:`key_table`).
INSTANCE_BITS = _INSTANCE_BITS


def _flat_index(
    xyz: torch.Tensor,
    shape: Sequence[int],
    origin_voxels: Sequence[int],
    v_size: float,
) -> tuple[torch.Tensor, torch.Tensor]:
    """Flat tile index of each row's nearest voxel, and which rows land inside.

    The rounding to the nearest voxel is that of
    :func:`polnet.render.density.bin_atoms` (``torch.round``).

    Returns:
        tuple[torch.Tensor, torch.Tensor]: ``(flat, inside)``: int64 flat
        indices of the rows that land inside ``shape`` and the bool mask
        selecting those rows in ``xyz``'s order.
    """
    device = xyz.device
    nx, ny, nz = (int(s) for s in shape)
    origin = torch.as_tensor(
        tuple(origin_voxels), dtype=torch.long, device=device
    )
    idx = torch.round(xyz / v_size).long() - origin
    inside = (
        (idx[:, 0] >= 0)
        & (idx[:, 0] < nx)
        & (idx[:, 1] >= 0)
        & (idx[:, 1] < ny)
        & (idx[:, 2] >= 0)
        & (idx[:, 2] < nz)
    )
    idx = idx[inside]
    flat = (idx[:, 0] * ny + idx[:, 1]) * nz + idx[:, 2]
    return flat, inside


def seed_keys(
    key_grid: torch.Tensor,
    xyz: torch.Tensor,
    entity: torch.Tensor,
    instance: torch.Tensor,
    shape: Sequence[int],
    origin_voxels: Sequence[int],
    v_size: float,
) -> None:
    """Scatter one chunk's ``(entity, instance)`` keys into ``key_grid``.

    Each row goes to its nearest voxel, with the rounding of
    :func:`polnet.render.density.bin_atoms`; rows landing outside
    ``shape`` are dropped. The grid is combined by
    ``scatter_reduce_(reduce="amax")``, so seeding a row set chunk by
    chunk gives the grid of seeding it at once. It takes no mask: every
    row seeds the grid regardless of occupancy, and the mask is applied
    by :func:`grow_labels`.

    Args:
        key_grid (torch.Tensor): int64 tensor of shape ``(prod(shape),)``,
            flat, zero where unset; written in place.
        xyz (torch.Tensor): float tensor of shape ``(K, 3)``, in A, in
            the VOI frame.
        entity (torch.Tensor): int tensor of shape ``(K,)``, entity id per
            row, ``>= 1`` since key 0 is reserved for "unset" (asserted on
            the rows that land inside).
        instance (torch.Tensor): int tensor of shape ``(K,)``, instance id
            per row (``instance = 0`` for a bare entity key).
        shape (Sequence[int]): ``(nx, ny, nz)`` of the tile the grid covers.
        origin_voxels (Sequence[int]): Global voxel origin of the tile.
        v_size (float): Voxel size in A.
    """
    if xyz.shape[0] == 0:
        return
    flat, inside = _flat_index(xyz, shape, origin_voxels, v_size)
    if flat.shape[0] == 0:
        return
    entity_in = entity[inside].to(torch.int64)
    instance_in = instance[inside].to(torch.int64)
    assert bool((entity_in >= 1).all()), "entity id 0 collides with key 0"

    key = entity_in * _INSTANCE_BITS + instance_in
    key_grid.scatter_reduce_(0, flat, key, reduce="amax")


def seed_band(
    key_grid: torch.Tensor, band_flat: torch.Tensor, entity: int
) -> None:
    """Seed every voxel of a lipid membrane's band with its entity key.

    The key is ``entity * 2**32 + 0`` (instance 0), combined with what is
    already in the voxel by the same ``amax`` rule as :func:`seed_keys`:
    the membrane's own lipid atoms (same entity, instance ``row + 1``) and
    the atoms of an entity of higher id keep the voxel, an atom of an
    entity of lower id loses it to the band seed.

    Args:
        key_grid (torch.Tensor): int64 tensor of shape ``(prod(shape),)``,
            flat; written in place.
        band_flat (torch.Tensor): bool tensor of shape ``(prod(shape),)``,
            the band's voxels.
        entity (int): Entity id, ``>= 1`` (asserted).
    """
    assert int(entity) >= 1, "entity id 0 collides with key 0"
    index = torch.nonzero(band_flat, as_tuple=True)[0]
    if index.numel() == 0:
        return
    key = torch.full(
        (index.numel(),),
        int(entity) * _INSTANCE_BITS,
        dtype=torch.int64,
        device=key_grid.device,
    )
    key_grid[index] = torch.maximum(key_grid[index], key)


def decode_keys(keys: torch.Tensor) -> tuple[torch.Tensor, torch.Tensor]:
    """Split packed keys into their entity and instance ids.

    Args:
        keys (torch.Tensor): int64 tensor of packed keys, of any shape.

    Returns:
        tuple[torch.Tensor, torch.Tensor]: ``(entity, instance)``, int32
        tensors of the shape of ``keys``, both 0 where the key is 0 (unset).
    """
    entity = (keys // _INSTANCE_BITS).to(torch.int32)
    instance = (keys % _INSTANCE_BITS).to(torch.int32)
    return entity, instance


# --------------------------------------------------------------------
# Per-tile int32 codes for the claim and band key grids.


def key_table(keys: torch.Tensor) -> torch.Tensor:
    """Return the sorted, unique packed keys a tile's code grids may hold.

    A voxel's code is 1 plus the position of its key in the table; code
    ``0`` is "unset", as key ``0`` is. Codes keep the key order, so
    ``amax`` over codes is ``amax`` over keys.

    Args:
        keys (torch.Tensor): Integer tensor of packed keys
            ``entity * 2**32 + instance``, every key ``> 0`` (asserted),
            repeats allowed (one per row of every
            :class:`~polnet.render.density.Instances` of the tile, plus
            one bare ``entity * 2**32`` per band).

    Returns:
        torch.Tensor: int64 tensor, sorted ascending, no repeats.
    """
    table = torch.unique(keys.to(torch.int64))
    assert table.numel() == 0 or bool(
        table[0] > 0
    ), "key 0 collides with the unset code"
    return table


def encode(
    table: torch.Tensor, entity: torch.Tensor, instance: torch.Tensor
) -> torch.Tensor:
    """1-based int32 codes of ``(entity, instance)`` rows in ``table``.

    Args:
        table (torch.Tensor): The :func:`key_table` of the tile.
        entity (torch.Tensor): Integer tensor, entity id per row.
        instance (torch.Tensor): Integer tensor of the same shape, instance
            id per row.

    Returns:
        torch.Tensor: int32 tensor of that shape, 1 plus the position of
        each row's key in ``table``. Every key must be in the table, which
        is asserted.
    """
    key = entity.to(torch.int64) * _INSTANCE_BITS + instance.to(torch.int64)
    position = torch.searchsorted(table, key)
    assert bool(
        torch.equal(table[position.clamp_(max=table.numel() - 1)], key)
    ), "a row's key is missing from the tile's key table"
    return (position + 1).to(torch.int32)


def encode_one(table: torch.Tensor, entity: int, instance: int = 0) -> int:
    """Return the code of one key (:func:`encode` for a scalar).

    Args:
        table (torch.Tensor): The :func:`key_table` of the tile.
        entity (int): Entity id.
        instance (int): Instance id; ``0`` gives the bare entity key.

    Returns:
        int: 1 plus the position of the key in ``table``. The key must be
        in the table, which is asserted.
    """
    key = torch.tensor(
        [int(entity) * _INSTANCE_BITS + int(instance)],
        dtype=torch.int64,
        device=table.device,
    )
    position = torch.searchsorted(table, key)
    assert bool(
        torch.equal(table[position.clamp_(max=table.numel() - 1)], key)
    ), "key missing from the tile's key table"
    return int(position.item()) + 1


def seed_codes(
    code_grid: torch.Tensor,
    xyz: torch.Tensor,
    codes: torch.Tensor,
    shape: Sequence[int],
    origin_voxels: Sequence[int],
    v_size: float,
) -> None:
    """:func:`seed_keys` for a code grid: scatters int32 codes by ``amax``.

    Args:
        code_grid (torch.Tensor): int32 tensor of shape ``(prod(shape),)``,
            flat, zero where unset; written in place.
        xyz (torch.Tensor): float tensor of shape ``(K, 3)``, in A, in
            the VOI frame.
        codes (torch.Tensor): int32 tensor of shape ``(K,)``
            (:func:`encode`), ``>= 1``.
        shape (Sequence[int]): ``(nx, ny, nz)`` of the tile the grid covers.
        origin_voxels (Sequence[int]): Global voxel origin of the tile.
        v_size (float): Voxel size in A.
    """
    if xyz.shape[0] == 0:
        return
    flat, inside = _flat_index(xyz, shape, origin_voxels, v_size)
    if flat.shape[0] == 0:
        return
    code_grid.scatter_reduce_(0, flat, codes[inside], reduce="amax")


def seed_band_code(
    code_grid: torch.Tensor, band_flat: torch.Tensor, code: int
) -> None:
    """:func:`seed_band` for a code grid.

    Args:
        code_grid (torch.Tensor): int32 tensor of shape ``(prod(shape),)``,
            flat; written in place.
        band_flat (torch.Tensor): bool tensor of shape ``(prod(shape),)``,
            the band's voxels.
        code (int): Code of the band's bare key (:func:`encode_one`),
            ``>= 1`` (asserted).
    """
    assert int(code) >= 1, "code 0 is the unset code"
    index = torch.nonzero(band_flat, as_tuple=True)[0]
    if index.numel() == 0:
        return
    value = torch.full(
        (index.numel(),), int(code), dtype=torch.int32, device=code_grid.device
    )
    code_grid[index] = torch.maximum(code_grid[index], value)


def _table_ids(table: torch.Tensor) -> tuple[torch.Tensor, torch.Tensor]:
    """int32 ``(entity, instance)`` of every key of ``table``."""
    return decode_keys(table)


def decode_codes(
    codes: torch.Tensor, table: torch.Tensor
) -> tuple[torch.Tensor, torch.Tensor]:
    """Entity and instance ids of a tensor of :func:`key_table` codes.

    The twin of :func:`decode_keys` for a code grid; the packed key is
    never materialised per voxel.

    Args:
        codes (torch.Tensor): int32 tensor of codes, of any shape.
        table (torch.Tensor): The :func:`key_table` the codes index.

    Returns:
        tuple[torch.Tensor, torch.Tensor]: ``(entity, instance)``, int32
        tensors of the shape of ``codes``, both 0 where the code
        is 0 (unset).
    """
    table_entity, table_instance = _table_ids(table)
    valid = codes > 0
    entity = torch.zeros(codes.shape, dtype=torch.int32, device=codes.device)
    instance = torch.zeros(codes.shape, dtype=torch.int32, device=codes.device)
    index = codes[valid] - 1
    entity[valid] = table_entity.index_select(0, index)
    instance[valid] = table_instance.index_select(0, index)
    return entity, instance


def grow_labels(
    key_grid: torch.Tensor,
    mask: torch.Tensor,
    shape: Sequence[int],
    halo: int,
    key_table: torch.Tensor | None = None,
) -> tuple[torch.Tensor, torch.Tensor]:
    """Dilate a fully-seeded key grid into ``mask``; decode the winner.

    Every set voxel points at itself. Each of up to ``halo`` iterations of
    3x3x3 max-pool dilation gives every voxel that is in ``mask`` and
    still unset the pointer of a set neighbour (among several, the one of
    highest flat index, not of highest key); the loop stops early once an
    iteration changes nothing. A seed voxel outside ``mask`` can still be
    the source another, in-mask voxel is grown from; only the two output
    grids are finally masked. A voxel's ids are decoded from the key of
    the voxel it points at, so they never mix two rows.

    Args:
        key_grid (torch.Tensor): int64 tensor of shape ``(prod(shape),)``,
            flat, as filled by one or more :func:`seed_keys` calls; or,
            with ``key_table``, an int32 code grid as filled by
            :func:`seed_codes` / :func:`seed_band_code`. Not modified.
        mask (torch.Tensor): bool tensor of shape ``shape``, on the device
            to render on; voxels eligible to receive a grown label.
        shape (Sequence[int]): ``(nx, ny, nz)`` of the output grids.
        halo (int): Maximum number of dilation iterations.
        key_table (torch.Tensor | None): The :func:`key_table` the codes of
            ``key_grid`` index, or ``None`` when it holds packed keys.

    Returns:
        tuple[torch.Tensor, torch.Tensor]: ``(entity_grid, instance_grid)``,
        both int32 tensors of shape ``shape`` on the device of ``mask``,
        zero outside ``mask`` and where the growth did not reach.
    """
    device = mask.device
    shape = tuple(int(s) for s in shape)
    n_voxels = shape[0] * shape[1] * shape[2]

    # The pointer is a flat voxel index + 1, so it reaches n_voxels
    # (3e7 for a 314^3 tile) and float32 is exact only below 2**24;
    # float64 is exact to 2**53 and max_pool3d supports it on CPU
    # and CUDA. The pointer grid is float64 throughout the loop, so
    # no iteration converts between int64 and float64; its values are
    # exact integers.
    index_grid = torch.arange(
        1, n_voxels + 1, dtype=torch.float64, device=device
    )
    index_grid.masked_fill_(key_grid <= 0, 0.0)
    index_grid = index_grid.reshape(shape)

    for _ in range(halo):
        pooled = F.max_pool3d(
            index_grid[None, None],
            kernel_size=3,
            stride=1,
            padding=1,
        )[0, 0]
        to_fill = mask & (index_grid == 0)
        new_index = torch.where(to_fill, pooled, index_grid)
        del pooled, to_fill
        if torch.equal(new_index, index_grid):
            del new_index
            break
        index_grid = new_index

    index_grid.masked_fill_(~mask, 0.0)

    flat_index = index_grid.reshape(-1)
    valid = flat_index > 0
    source = flat_index[valid].to(torch.int64) - 1
    del flat_index, index_grid

    entity_out = torch.zeros(n_voxels, dtype=torch.int32, device=device)
    instance_out = torch.zeros(n_voxels, dtype=torch.int32, device=device)
    if key_table is None:
        winning_key = key_grid[source]
        entity_out[valid] = (winning_key // _INSTANCE_BITS).to(torch.int32)
        instance_out[valid] = (winning_key % _INSTANCE_BITS).to(torch.int32)
    else:
        table_entity, table_instance = _table_ids(key_table)
        winning_code = key_grid[source] - 1
        entity_out[valid] = table_entity.index_select(0, winning_code)
        instance_out[valid] = table_instance.index_select(0, winning_code)

    return entity_out.reshape(shape), instance_out.reshape(shape)


def cede_band(
    entity_grid: torch.Tensor,
    instance_grid: torch.Tensor,
    band_mask: torch.Tensor,
    band_keys: torch.Tensor,
    claim_keys: torch.Tensor,
    claim_mask: torch.Tensor,
    shape: Sequence[int],
    halo: int,
    key_table: torch.Tensor | None = None,
) -> tuple[torch.Tensor, torch.Tensor]:
    """Hand each band voxel to the entity whose own occupancy claims it.

    Inside ``band_mask``, a voxel takes the label grown by
    :func:`grow_labels` from ``claim_keys`` (the atoms of every entity that
    is not a band) over ``claim_mask`` (their own van der Waals occupancy
    at the label threshold) wherever that growth reaches; every other band
    voxel takes its key in ``band_keys`` (the bands' own atoms and seeds,
    without the other entities), so an atom centre of another entity with
    less occupancy than the threshold does not outrank the membrane.
    Outside the band both grids are left as they are.

    Args:
        entity_grid (torch.Tensor): int32 entity labels of shape ``shape``,
            as :func:`grow_labels` returned them for the whole tile;
            rewritten in place.
        instance_grid (torch.Tensor): int32 instance labels of shape
            ``shape``, from the same call; rewritten in place.
        band_mask (torch.Tensor): bool tensor of shape ``shape``.
        band_keys (torch.Tensor): int64 flat tensor, zero outside the band;
            or, with ``key_table``, an int32 code grid.
        claim_keys (torch.Tensor): int64 flat tensor, seeded by the other
            entities' atoms; or, with ``key_table``, an int32 code grid.
        claim_mask (torch.Tensor): bool tensor of shape ``shape``.
        shape (Sequence[int]): ``(nx, ny, nz)``.
        halo (int): Maximum number of dilation iterations.
        key_table (torch.Tensor | None): The :func:`key_table` of both code
            grids, or ``None`` when they hold packed keys.

    Returns:
        tuple[torch.Tensor, torch.Tensor]: ``(entity_grid, instance_grid)``,
        the caller's two tensors.
    """
    shape = tuple(int(s) for s in shape)
    claim_entity, claim_instance = grow_labels(
        claim_keys, claim_mask, shape, halo, key_table=key_table
    )
    claim = band_mask & (claim_entity > 0)
    if key_table is None:
        own_entity, own_instance = decode_keys(band_keys.reshape(shape))
    else:
        own_entity, own_instance = decode_codes(
            band_keys.reshape(shape), key_table
        )
    # The two grids are rewritten in place, one ``where`` at a time
    # (``out=``), each decoded grid dropped as soon as it is spent.
    torch.where(band_mask, own_entity, entity_grid, out=entity_grid)
    del own_entity
    torch.where(claim, claim_entity, entity_grid, out=entity_grid)
    del claim_entity
    torch.where(band_mask, own_instance, instance_grid, out=instance_grid)
    del own_instance
    torch.where(claim, claim_instance, instance_grid, out=instance_grid)
    return entity_grid, instance_grid
