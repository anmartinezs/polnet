"""Unit tests for ``polnet.render.density`` on synthetic atoms."""

import math

import numpy as np
import pytest
import torch

from polnet.render import density as rd
from polnet.render import kernels
from polnet.render import tiles as rt
from polnet.templates.atoms import AtomSet
from polnet.utils.affine import quat_to_mat

DEVICES = ["cpu"] + (["cuda"] if torch.cuda.is_available() else [])


@pytest.fixture(params=DEVICES)
def device(request):
    return request.param


def _carbon_atom_set():
    return AtomSet(
        xyz=np.zeros((1, 3), dtype=np.float32),
        z=np.array([6], dtype=np.int8),
        vdw_volume_A3=np.array(
            [4.0 / 3.0 * math.pi * 1.7**3], dtype=np.float32
        ),
    )


def _single_instance(atoms, position, quaternion=(1.0, 0.0, 0.0, 0.0)):
    return rd.Instances(
        atoms=atoms,
        positions=np.asarray([position], dtype=np.float32),
        quaternions=np.asarray([quaternion], dtype=np.float32),
    )


def test_quat_to_mat_batch_matches_affine():
    rng = np.random.default_rng(0)
    q = rng.normal(size=(20, 4))
    q /= np.linalg.norm(q, axis=1, keepdims=True)

    batch = rd.quat_to_mat_batch(torch.as_tensor(q, dtype=torch.float32))
    for i in range(20):
        expected = quat_to_mat(q[i])
        np.testing.assert_allclose(batch[i].numpy(), expected, atol=1e-6)


def test_transform_atoms_rotate_then_translate(device):
    atoms = AtomSet(
        xyz=np.array([[10.0, 0.0, 0.0]], dtype=np.float32),
        z=np.array([6], dtype=np.int8),
        vdw_volume_A3=np.array([1.0], dtype=np.float32),
    )
    # 90 degree rotation about z: (w, x, y, z) = (cos45, 0, 0, sin45).
    half = math.sqrt(0.5)
    instances = _single_instance(
        atoms, (1.0, 2.0, 3.0), (half, 0.0, 0.0, half)
    )

    xyz, _, _, _ = rd.transform_atoms(instances, device)
    np.testing.assert_allclose(
        xyz.cpu().numpy(), np.array([[1.0, 12.0, 3.0]]), atol=1e-4
    )


def test_z_weights_single_atom(device):
    atoms = _carbon_atom_set()
    instances = _single_instance(atoms, (64.0, 64.0, 64.0))
    params = rd.RenderParams(
        v_size=2.0,
        resolution_A=20.0,
        gaussian_sigma_factor=0.225,
        ice_density_g_cm3=0.0,
    )
    tile = rd.render_tile(
        [instances], (64, 64, 64), params, device=device, weights="z"
    )
    assert tile.unit == "e/A3"

    integral = (tile.density.sum() * params.v_size**3).item()
    assert integral == pytest.approx(6.0, rel=1e-4)

    flat_argmax = torch.argmax(tile.density).item()
    idx = np.unravel_index(flat_argmax, tile.density.shape)
    assert idx == (32, 32, 32)

    centre = tile.density[32, 32, 32].item()
    off_x = tile.density[33, 32, 32].item()
    expected_ratio = math.exp(-(params.v_size**2) / (2.0 * params.sigma_A**2))
    assert (off_x / centre) == pytest.approx(expected_ratio, rel=2e-2)


def test_scattering_single_atom(device):
    atoms = _carbon_atom_set()
    instances = _single_instance(atoms, (64.0, 64.0, 64.0))
    params = rd.RenderParams(
        v_size=2.0,
        density_model="scattering",
        resolution_A=20.0,
        ice_density_g_cm3=0.0,
    )
    tile = rd.render_tile([instances], (64, 64, 64), params, device=device)

    integral = (tile.density.sum() * params.v_size**3).item()
    expected = 47.878 * 2.5088
    assert integral == pytest.approx(expected, rel=1e-3)

    params_b = rd.RenderParams(
        v_size=2.0,
        density_model="scattering",
        resolution_A=20.0,
        ice_density_g_cm3=0.0,
        b_factor_A2=50.0,
    )
    tile_b = rd.render_tile([instances], (64, 64, 64), params_b, device=device)
    integral_b = (tile_b.density.sum() * params.v_size**3).item()
    assert integral_b == pytest.approx(expected, rel=1e-3)
    assert tile_b.density.max().item() < tile.density.max().item()


def test_two_atoms_are_additive(device):
    atoms = _carbon_atom_set()
    params = rd.RenderParams(
        v_size=2.0,
        resolution_A=20.0,
        ice_density_g_cm3=0.0,
    )
    shape = (64, 64, 64)

    inst_a = _single_instance(atoms, (40.0, 64.0, 64.0))
    inst_b = _single_instance(atoms, (88.0, 64.0, 64.0))

    tile_a = rd.render_tile([inst_a], shape, params, device=device)
    tile_b = rd.render_tile([inst_b], shape, params, device=device)
    tile_both = rd.render_tile([inst_a, inst_b], shape, params, device=device)

    expected = tile_a.density + tile_b.density
    peak = expected.abs().max().item()
    assert torch.allclose(tile_both.density, expected, atol=1e-5 * peak)


def test_no_atoms_flat_ice(device):
    params = rd.RenderParams(v_size=2.0, ice_density_g_cm3=0.93)
    tile = rd.render_tile([], (16, 16, 16), params, device=device)

    assert torch.allclose(
        tile.density,
        torch.full_like(tile.density, tile.ice_level),
        atol=1e-6,
    )
    assert torch.all(tile.occupancy == 0.0)


def test_texture_amplitude_no_atoms(device):
    params = rd.RenderParams(
        v_size=1.0,
        ice_density_g_cm3=0.93,
        ice_texture_amplitude=0.1,
        ice_texture_length_A=3.0,
    )
    tile = rd.render_tile([], (128, 128, 128), params, device=device)

    mean = tile.density.mean().item()
    std = tile.density.std().item()
    assert mean == pytest.approx(tile.ice_level, rel=0.01)
    assert std == pytest.approx(0.1 * tile.ice_level, rel=0.10)


def test_cpu_cuda_agree_on_random_instances():
    if not torch.cuda.is_available():
        pytest.skip("no CUDA device visible")

    rng = np.random.default_rng(0)
    xyz = rng.uniform(-5.0, 5.0, size=(200, 3)).astype(np.float32)
    z = rng.choice([1, 6, 7, 8, 15, 16], size=200).astype(np.int8)
    vdw = np.full(200, 4.0 / 3.0 * math.pi * 1.7**3, dtype=np.float32)
    atoms = AtomSet(xyz=xyz, z=z, vdw_volume_A3=vdw)

    positions = rng.uniform(20.0, 44.0, size=(5, 3)).astype(np.float32)
    quats = rng.normal(size=(5, 4)).astype(np.float32)
    quats /= np.linalg.norm(quats, axis=1, keepdims=True)
    instances = rd.Instances(
        atoms=atoms, positions=positions, quaternions=quats
    )

    params = rd.RenderParams(v_size=2.0, resolution_A=20.0)
    tile_cpu = rd.render_tile([instances], (32, 32, 32), params, device="cpu")
    tile_cuda = rd.render_tile(
        [instances], (32, 32, 32), params, device="cuda"
    )

    peak = tile_cpu.density.abs().max().item()
    diff = (tile_cpu.density - tile_cuda.density.cpu()).abs()
    assert torch.all(diff <= 1e-4 * peak + 1e-6)


def test_out_of_box_atom_dropped(device):
    atoms = _carbon_atom_set()
    inst_in = _single_instance(atoms, (64.0, 64.0, 64.0))
    inst_out = _single_instance(atoms, (1.0e5, 1.0e5, 1.0e5))
    params = rd.RenderParams(v_size=2.0, ice_density_g_cm3=0.0)
    shape = (64, 64, 64)

    tile_in = rd.render_tile([inst_in], shape, params, device=device)
    tile_with_out = rd.render_tile(
        [inst_in, inst_out], shape, params, device=device
    )
    assert tile_in.density.sum().item() == pytest.approx(
        tile_with_out.density.sum().item(), rel=1e-6
    )


def test_unit_strings():
    params = rd.RenderParams(v_size=2.0, ice_density_g_cm3=0.0)
    assert params.unit == "V"
    atoms = _carbon_atom_set()
    instances = _single_instance(atoms, (16.0, 16.0, 16.0))
    shape = (16, 16, 16)
    assert rd.render_tile([instances], shape, params).unit == "V"
    assert rd.render_tile([instances], shape, params, weights="z").unit == (
        "e/A3"
    )


def test_z_weights_refuse_solvent():
    params = rd.RenderParams(v_size=2.0, ice_density_g_cm3=0.93)
    with pytest.raises(ValueError, match="solvent"):
        rd.render_tile([], (8, 8, 8), params, weights="z")


def test_unknown_weights_raises():
    params = rd.RenderParams(v_size=2.0, ice_density_g_cm3=0.0)
    with pytest.raises(ValueError, match="weights"):
        rd.render_tile([], (8, 8, 8), params, weights="foo")


def test_z_weights_match_inline_reference():
    """``weights="z"`` is, byte for byte, the inline Z-weighted reference."""
    atoms = AtomSet(
        xyz=np.array(
            [[0.0, 0.0, 0.0], [3.0, 1.0, -2.0], [-4.0, 2.5, 1.0]],
            dtype=np.float32,
        ),
        z=np.array([6, 7, 8], dtype=np.int8),
        vdw_volume_A3=np.full(3, 20.0, dtype=np.float32),
        n_h=np.array([3, 1, 0], dtype=np.int8),
    )
    instances = _single_instance(atoms, (24.0, 22.0, 26.0))
    shape = (24, 24, 24)
    params = rd.RenderParams(
        v_size=2.0,
        resolution_A=8.0,
        gaussian_sigma_factor=0.4,
        ice_density_g_cm3=0.0,
        fold_hydrogens=True,
    )
    tile = rd.render_tile([instances], shape, params, weights="z")

    xyz, z, _, n_h = rd.transform_atoms(instances, "cpu")
    grid = rd.bin_atoms(
        xyz, z.to(torch.float32) + n_h, shape, (0, 0, 0), params.v_size
    )
    k2 = kernels.k2_grid(shape, params.v_size, "cpu")
    reference = torch.fft.irfftn(
        torch.fft.rfftn(grid / params.v_size**3)
        * kernels.gaussian(k2, params.sigma_A),
        s=shape,
    )
    assert torch.equal(tile.density, reference)


# ---------------------------------------------------------------------------
# Tile composition (halo, texture normalisation).
# ---------------------------------------------------------------------------

_BOX_SHAPE = (64, 64, 64)
_TILE_EDGE = 32
_HALO_V_SIZE = 2.0


def _synthetic_multi_atom_template(n_atoms=30, spread=5.0, seed=0):
    """Return a synthetic multi-atom template, not any real molecule."""
    rng = np.random.default_rng(seed)
    xyz = rng.uniform(-spread, spread, size=(n_atoms, 3)).astype(np.float32)
    z = rng.choice([6, 7, 8], size=n_atoms).astype(np.int8)
    vdw = np.full(n_atoms, 4.0 / 3.0 * math.pi * 1.7**3, dtype=np.float32)
    return AtomSet(xyz=xyz, z=z, vdw_volume_A3=vdw)


def _random_instances(atom_set, n_inst, lo, hi, seed, entity=3):
    """Random instances of one template, kept ``[lo, hi]`` from the origin.

    Positions are kept well inside the box (not just inside it) so
    that the comparison below is not confounded by a second, known
    property of :func:`polnet.render.density.render_tile`: a single,
    un-padded call over the *whole* box treats that box as periodic
    (its own FFT has no notion of an "outside"), so an atom placed
    within a few sigma of the box's own edge would legitimately wrap
    onto the opposite face -- a property of any one-shot FFT
    convolution, not of the tiling.
    A real tiled render never hits this: even its outermost tile
    still pads with :func:`polnet.render.solvent.white_noise`'s
    infinite, block-addressed field and real neighbouring rows, past
    the nominal box edge. Keeping instances away from the edge here
    isolates the property this test actually exercises: that tiling
    with a halo reproduces a single whole-box pass.
    """
    rng = np.random.default_rng(seed)
    positions = rng.uniform(lo, hi, size=(n_inst, 3)).astype(np.float32)
    quats = rng.normal(size=(n_inst, 4)).astype(np.float32)
    quats /= np.linalg.norm(quats, axis=1, keepdims=True)
    row_index = np.arange(n_inst, dtype=np.int32)
    return rd.Instances(
        atoms=atom_set,
        positions=positions,
        quaternions=quats,
        entity=entity,
        row_index=row_index,
    )


def _tiled_render(instances, box_shape, params, halo, device):
    """Assemble a tiled render from ``plan_tiles(box_shape, 32)``.

    Mirrors what ``engine._render_tiles`` does per tile: select the
    rows reaching a tile's ``origin - halo``/``shape + 2
    * halo`` box, render it, and crop the halo back off.
    """
    plan = rt.plan_tiles(box_shape, _TILE_EDGE)
    density = torch.zeros(box_shape, dtype=torch.float32, device=device)
    occupancy = torch.zeros(box_shape, dtype=torch.float32, device=device)
    for tile in plan:
        tile_instances = []
        for inst in instances:
            radius = np.full(
                inst.positions.shape[0], inst.atoms.bounding_radius_A
            )
            sel = rt.select_rows(
                inst.positions.astype(np.float64),
                radius,
                tile,
                halo,
                params.v_size,
            )
            if not np.any(sel):
                continue
            tile_instances.append(
                rd.Instances(
                    atoms=inst.atoms,
                    positions=inst.positions[sel],
                    quaternions=inst.quaternions[sel],
                    entity=inst.entity,
                    row_index=inst.row_index[sel],
                )
            )
        origin = tuple(o - halo for o in tile.origin)
        hshape = tuple(s + 2 * halo for s in tile.shape)
        rendered = rd.render_tile(
            tile_instances,
            hshape,
            params,
            device=device,
            origin_voxels=origin,
            norm_shape=box_shape,
        )
        crop = tuple(slice(halo, halo + s) for s in tile.shape)
        ox, oy, oz = tile.origin
        nx, ny, nz = tile.shape
        density[ox : ox + nx, oy : oy + ny, oz : oz + nz] = rendered.density[
            crop
        ]
        occupancy[ox : ox + nx, oy : oy + ny, oz : oz + nz] = (
            rendered.occupancy[crop]
        )
    return density, occupancy


def test_tiled_render_matches_whole_box_atoms_and_ice(device):
    atom_set = _synthetic_multi_atom_template()
    instances = [_random_instances(atom_set, 20, 40.0, 88.0, seed=1)]
    params = rd.RenderParams(
        v_size=_HALO_V_SIZE,
        resolution_A=10.0,
        gaussian_sigma_factor=0.6,
        ice_density_g_cm3=0.93,
    )
    whole = rd.render_tile(
        instances,
        _BOX_SHAPE,
        params,
        device=device,
        origin_voxels=(0, 0, 0),
        norm_shape=_BOX_SHAPE,
    )
    halo = rt.halo_voxels(
        params.sigma_A, 1.8, params.ice_texture_length_A, params.v_size
    )
    tiled_density, tiled_occupancy = _tiled_render(
        instances, _BOX_SHAPE, params, halo, device
    )

    peak = whole.density.abs().max().item()
    assert torch.allclose(whole.density, tiled_density, atol=5e-6 * peak)
    assert torch.allclose(whole.occupancy, tiled_occupancy, atol=1e-6)


def test_tiled_render_matches_whole_box_with_texture(device):
    """Texture on, ``norm_shape`` the box, interior only.

    Enabling the ice texture adds a second FFT-based smoothing pass
    over the *whole* noise field; per :func:`_random_instances`'s
    docstring, that pass shares the same one-shot-FFT-is-periodic
    property for the reference ("whole") call, this time over the
    entire box rather than just near the placed atoms (the texture
    fills every voxel). The comparison below therefore excludes a
    margin of ``halo`` voxels from the box's own outer edge, and uses
    a tolerance far tighter than any tiling or selection defect
    produces.
    """
    atom_set = _synthetic_multi_atom_template()
    instances = [_random_instances(atom_set, 20, 40.0, 88.0, seed=2)]
    params = rd.RenderParams(
        v_size=_HALO_V_SIZE,
        resolution_A=10.0,
        gaussian_sigma_factor=0.6,
        ice_density_g_cm3=0.93,
        ice_texture_amplitude=0.1,
        ice_texture_length_A=3.0,
        seed=7,
        tomo_index=2,
    )
    whole = rd.render_tile(
        instances,
        _BOX_SHAPE,
        params,
        device=device,
        origin_voxels=(0, 0, 0),
        norm_shape=_BOX_SHAPE,
    )
    halo = rt.halo_voxels(
        params.sigma_A,
        1.8,
        params.ice_texture_length_A,
        params.v_size,
        texture_amplitude=params.ice_texture_amplitude,
    )
    tiled_density, tiled_occupancy = _tiled_render(
        instances, _BOX_SHAPE, params, halo, device
    )

    interior = slice(halo, _BOX_SHAPE[0] - halo)
    peak = whole.density.abs().max().item()
    assert torch.allclose(
        whole.density[interior, interior, interior],
        tiled_density[interior, interior, interior],
        atol=2e-4 * peak,
    )
    assert torch.allclose(
        whole.occupancy[interior, interior, interior],
        tiled_occupancy[interior, interior, interior],
        atol=1e-6,
    )


# ---------------------------------------------------------------------------
# The atom-only occupancy.
# ---------------------------------------------------------------------------


def test_label_keys_false_has_no_split_occupancy(device):
    atoms = _carbon_atom_set()
    instances = _single_instance(atoms, (64.0, 64.0, 64.0))
    params = rd.RenderParams(v_size=2.0, ice_density_g_cm3=0.0)
    tile = rd.render_tile([instances], (64, 64, 64), params, device=device)

    assert tile.atom_occupancy is None
    assert tile.label_keys is None


# ---------------------------------------------------------------------------
# Chunked atom transform.
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("weights", ["z", "potential"])
@pytest.mark.parametrize("label_keys", [False, True])
def test_chunked_matches_single_slice(device, weights, label_keys):
    atom_set = _synthetic_multi_atom_template(n_atoms=12, seed=5)
    instances = [_random_instances(atom_set, 40, 40.0, 88.0, seed=11)]
    params = rd.RenderParams(
        v_size=_HALO_V_SIZE,
        resolution_A=10.0,
        gaussian_sigma_factor=0.6,
        ice_density_g_cm3=0.0,
    )
    common = dict(
        weights=weights,
        device=device,
        origin_voxels=(0, 0, 0),
        norm_shape=_BOX_SHAPE,
        label_keys=label_keys,
    )

    whole = rd.render_tile(
        instances, _BOX_SHAPE, params, chunk_atoms=None, **common
    )

    # 40 rows * 12 atoms = 480 posed atoms; a 180-atom budget forces
    # step = 180 // 12 = 15 rows/chunk, i.e. ceil(40 / 15) = 3 chunks.
    n_posed_atoms = 40 * atom_set.n_atoms
    budget = 15 * atom_set.n_atoms
    assert math.ceil(n_posed_atoms / budget) >= 3
    chunked = rd.render_tile(
        instances, _BOX_SHAPE, params, chunk_atoms=budget, **common
    )

    peak = whole.density.abs().max().item()
    assert torch.allclose(
        chunked.density, whole.density, rtol=1e-5, atol=1e-5 * peak
    )
    assert torch.allclose(
        chunked.occupancy, whole.occupancy, rtol=1e-5, atol=1e-6
    )
    if label_keys:
        assert torch.equal(chunked.label_keys, whole.label_keys)
    else:
        assert chunked.label_keys is None
        assert whole.label_keys is None


# ---------------------------------------------------------------------------
# Hydrogen folding
# ---------------------------------------------------------------------------


def _carbon_with_h(n_h=3):
    atoms = _carbon_atom_set()
    atoms.n_h = np.array([n_h], dtype=np.int8)
    return atoms


def _fold_params(fold, v_size=2.0, resolution_A=20.0):
    return rd.RenderParams(
        v_size=v_size,
        resolution_A=resolution_A,
        ice_density_g_cm3=0.0,
        fold_hydrogens=fold,
    )


def _integral(atoms, params, shape=(64, 64, 64), weights="potential"):
    instances = _single_instance(atoms, (64.0, 64.0, 64.0))
    tile = rd.render_tile(
        [instances], shape, params, device="cpu", weights=weights
    )
    return (tile.density.sum() * params.v_size**3).item()


def test_transform_atoms_returns_n_h():
    atoms = _carbon_with_h(3)
    instances = rd.Instances(
        atoms=atoms,
        positions=np.zeros((2, 3), dtype=np.float32),
        quaternions=np.tile(
            np.array([[1.0, 0.0, 0.0, 0.0]], dtype=np.float32), (2, 1)
        ),
    )
    n_h = rd.transform_atoms(instances, "cpu")[3]
    assert n_h.dtype == torch.float32
    assert n_h.tolist() == [3.0, 3.0]


def test_z_weights_fold_hydrogens():
    atoms = _carbon_with_h(3)
    assert _integral(atoms, _fold_params(True), weights="z") == (
        pytest.approx(9.0, abs=1e-4)
    )
    assert _integral(atoms, _fold_params(False), weights="z") == (
        pytest.approx(6.0, abs=1e-4)
    )


def test_scattering_folds_hydrogens():
    from polnet.render.kernels import PENG_1996

    atoms = _carbon_with_h(3)
    c_sum = 2.5088
    h_sum = float(sum(PENG_1996["H"][0]))
    pref = 47.878
    folded = _integral(atoms, _fold_params(True))
    bare = _integral(atoms, _fold_params(False))
    assert bare == pytest.approx(pref * c_sum, abs=1e-3)
    assert folded == pytest.approx(pref * (c_sum + 3 * h_sum), abs=1e-3)


def test_fold_off_ignores_n_h():
    atoms = _synthetic_multi_atom_template()
    rng = np.random.default_rng(1)
    atoms.n_h = rng.integers(0, 4, atoms.n_atoms).astype(np.int8)
    zeroed = AtomSet(
        xyz=atoms.xyz, z=atoms.z, vdw_volume_A3=atoms.vdw_volume_A3
    )
    instances = _random_instances(atoms, 3, 20.0, 60.0, seed=2)
    instances_z = _random_instances(zeroed, 3, 20.0, 60.0, seed=2)
    for weights in ("z", "potential"):
        params = _fold_params(False, v_size=4.0, resolution_A=10.0)
        a = rd.render_tile([instances], (24, 24, 24), params, weights=weights)
        b = rd.render_tile(
            [instances_z], (24, 24, 24), params, weights=weights
        )
        assert torch.equal(a.density, b.density)
        assert torch.equal(a.occupancy, b.occupancy)


def _cloud_instances(n_atoms, box_A, seed, v_size):
    # Atoms sit on coarse voxel centres: the nearest-voxel deposit then
    # puts them at the same place at s = 1 and s = 2, so the FSC measures
    # the filter and not the s = 1 position quantisation.
    rng = np.random.default_rng(seed)
    xyz = np.round(rng.random((n_atoms, 3)) * box_A / v_size) * v_size
    atoms = AtomSet(
        xyz=xyz.astype(np.float32),
        z=np.full(n_atoms, 6, dtype=np.int8),
        vdw_volume_A3=np.full(
            n_atoms, 4.0 / 3.0 * math.pi * 1.7**3, dtype=np.float32
        ),
    )
    return [_single_instance(atoms, (0.0, 0.0, 0.0))]


def test_supersample_one_is_bitwise_default(device):
    instances = [_single_instance(_carbon_atom_set(), (64.0, 64.0, 64.0))]
    default = rd.RenderParams(v_size=10.8, resolution_A=10.0)
    explicit = rd.RenderParams(v_size=10.8, resolution_A=10.0, supersample=1)
    a = rd.render_tile(instances, (16, 16, 16), default, device=device)
    b = rd.render_tile(instances, (16, 16, 16), explicit, device=device)
    assert torch.equal(a.density, b.density)
    assert torch.equal(a.occupancy, b.occupancy)


def test_supersample_preserves_the_dc(device):
    atoms = _carbon_atom_set()
    kw = {"v_size": 10.8, "resolution_A": 10.0, "ice_density_g_cm3": 0.0}
    p1 = rd.RenderParams(**kw)
    p2 = rd.RenderParams(**kw, supersample=2)
    assert math.isclose(
        _integral(atoms, p2, (16, 16, 16)),
        _integral(atoms, p1, (16, 16, 16)),
        rel_tol=1e-3,
    )
    # The occupancy clamp is not linear: a lone fill rings at the
    # 1e-5 level and the clamp keeps only the positive side. A cloud of
    # overlapping fills stays positive and below one, so the clamp is
    # inactive and the sums are exact.
    kw["resolution_A"] = 100.0
    p1 = rd.RenderParams(**kw)
    p2 = rd.RenderParams(**kw, supersample=2)
    instances = _cloud_instances(200, 16 * 10.8, 3, 10.8)
    occ = [
        rd.render_tile(instances, (16, 16, 16), p, device=device)
        .occupancy.sum()
        .item()
        for p in (p1, p2)
    ]
    assert math.isclose(occ[0], occ[1], rel_tol=1e-3)


def test_supersample_refuses_z_weights():
    params = rd.RenderParams(v_size=10.8, ice_density_g_cm3=0.0, supersample=2)
    with pytest.raises(ValueError, match="footprint"):
        rd.render_tile([], (8, 8, 8), params, weights="z")


def _blob_instances(box_A, fraction, seed, radius_A=40.0, density=0.08):
    rng = np.random.default_rng(seed)
    n_sph = int(
        round(fraction * np.prod(box_A) / (4.0 / 3.0 * math.pi * radius_A**3))
    )
    per = int(round(density * 4.0 / 3.0 * math.pi * radius_A**3))
    centres = rng.random((n_sph, 3)) * box_A
    pts = rng.normal(size=(n_sph, per, 3)).astype(np.float32)
    pts /= np.linalg.norm(pts, axis=2, keepdims=True)
    pts *= (rng.random((n_sph, per, 1)) ** (1.0 / 3.0) * radius_A).astype(
        np.float32
    )
    xyz = (pts + centres[:, None, :]).reshape(-1, 3)
    keep = np.all((xyz >= 0.0) & (xyz < box_A), axis=1)
    xyz = np.ascontiguousarray(xyz[keep], dtype=np.float32)
    atoms = AtomSet(
        xyz=xyz,
        z=np.full(len(xyz), 6, dtype=np.int8),
        vdw_volume_A3=np.full(
            len(xyz), 4.0 / 3.0 * math.pi * 1.7**3, dtype=np.float32
        ),
    )
    return [_single_instance(atoms, (0.0, 0.0, 0.0))]


def test_supersample_agrees_at_low_frequency(device):
    from polnet.render import fsc as render_fsc

    n = 48
    box_A = np.full(3, n * 10.8)
    instances = _blob_instances(box_A, 0.10, seed=5)
    kw = {
        "v_size": 10.8,
        "resolution_A": 10.0,
        "gaussian_sigma_factor": 0.225,
        "ice_density_g_cm3": 0.0,
    }
    shape = (n, n, n)
    a = rd.render_tile(
        instances, shape, rd.RenderParams(**kw), device=device
    ).density
    b = rd.render_tile(
        instances, shape, rd.RenderParams(**kw, supersample=2), device=device
    ).density
    freq, curve = render_fsc.fsc(a, b, 10.8)
    nyq = 1.0 / (2.0 * 10.8)
    assert float(curve[freq <= nyq / 4].min()) >= 0.99
    assert float(curve[freq <= nyq / 2].min()) >= 0.95


def test_supersample_preserves_the_dc_with_ice(device):
    # The ice fill is linear in the occupancy, whose
    # mean the crop conserves, so the box mean agrees at s = 1 and 2.
    # The blobs stay two voxels from the faces (atoms binned near a
    # face lose part of their stencil) and are sparse enough that the
    # occupancy clamp is mostly inactive: a saturated cloud (density
    # 0.08) differs by 0.45 percent between the coarse and the fine
    # clamp, which is the clamp's nonlinearity, not the crop.
    shape = (64, 64, 64)
    box_A = (np.array(shape) - 4) * 10.8
    instances = _blob_instances(box_A, 0.10, seed=5, density=0.02)
    for inst in instances:
        inst.positions[:] = 2 * 10.8
    kw = {
        "v_size": 10.8,
        "resolution_A": 10.0,
        "gaussian_sigma_factor": 0.225,
        "ice_density_g_cm3": 0.93,
    }
    mean = [
        rd.render_tile(
            instances,
            shape,
            rd.RenderParams(**kw, supersample=s),
            device=device,
            chunk_atoms=None,
        )
        .density.double()
        .mean()
        .item()
        for s in (1, 2)
    ]
    print(f"ice-on box mean s=1 {mean[0]:.6g}, s=2 {mean[1]:.6g}")
    assert math.isclose(mean[0], mean[1], rel_tol=1e-3)


def _seam_statistic(instances, params, h, device):
    """max |tiled - whole| over the interior, in units of std(whole)."""
    whole = rd.render_tile(
        instances, (128, 64, 64), params, device=device, chunk_atoms=None
    ).density
    tiled = torch.zeros_like(whole)
    for ox in (0, 64):
        tile = rd.render_tile(
            instances,
            (64 + 2 * h, 64, 64),
            params,
            device=device,
            origin_voxels=(ox - h, 0, 0),
            chunk_atoms=None,
        ).density
        tiled[ox : ox + 64] = tile[h : h + 64]
    interior = slice(8, 120)
    err = (tiled[interior] - whole[interior]).abs().max()
    return float(err / whole[interior].std())


@pytest.mark.parametrize("ice", [0.0, 0.93])
def test_supersampled_tiles_have_no_seams(device, ice):
    # Two tiles with the taper-aware halo against one box; the seam
    # statistic is expected at 0.6 to 0.8 percent at s = 2, with or
    # without the ice fill on the fine grid.
    box_A = np.array([128.0, 64.0, 64.0]) * 10.8
    instances = _blob_instances(box_A, 0.10, seed=7)
    kw = {
        "v_size": 10.8,
        "resolution_A": 10.0,
        "gaussian_sigma_factor": 0.225,
        "ice_density_g_cm3": ice,
    }
    reach = rt.taper_reach(10.8, 2, 0.7)
    h2 = rt.halo_voxels(2.25, 2.0, 3.0, 10.8, taper_reach_A=reach)
    assert h2 == 11
    seam2 = _seam_statistic(
        instances, rd.RenderParams(**kw, supersample=2), h2, device
    )
    seam1 = _seam_statistic(instances, rd.RenderParams(**kw), 4, device)
    print(f"seam statistic ice {ice}: s=2 {seam2:.5f}, s=1 {seam1:.5f}")
    assert seam2 <= 0.01
    if ice == 0.0:
        # s = 1 with a solvent measures 0.0134: the coarse clamp and
        # fill are not band-limited and the s = 1 halo is not meant
        # to absorb them.
        assert seam1 <= 0.01
