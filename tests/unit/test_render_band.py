"""Unit tests for the lipid membrane band in the renderer.

A :class:`~polnet.render.density.Band` adds no density, fills the solvent
occupancy over ``|d| <= d_max`` (or the core only) and seeds its entity
label over the whole band, which lipid atoms and proteins override.
"""

import numpy as np
import pytest
import torch

from polnet.render import density as rd
from polnet.render import labels
from polnet.render import solvent
from polnet.render.config import RenderConfig
from polnet.templates.atoms import AtomSet

DEVICES = ["cpu"] + (["cuda"] if torch.cuda.is_available() else [])
SHAPE = (32, 32, 32)
V_SIZE = 5.0
CENTRE = [80.0, 80.0, 80.0]
GEOMETRY = {"type": "sphere", "center_A": CENTRE, "radius_A": 40.0}


def _d_abs(device="cpu"):
    return rd.band_distance(GEOMETRY, SHAPE, (0, 0, 0), V_SIZE, device).abs()


@pytest.mark.parametrize("device", DEVICES)
def test_band_distance_is_the_sphere_distance_in_float64(device):
    d = rd.band_distance(GEOMETRY, SHAPE, (3, 0, 0), V_SIZE, device)
    assert d.dtype == torch.float64
    x = (torch.arange(SHAPE[0], dtype=torch.float64) + 3) * V_SIZE
    expected = (
        torch.sqrt(
            (x[:, None, None] - CENTRE[0]) ** 2
            + (
                (torch.arange(SHAPE[1], dtype=torch.float64) * V_SIZE)[
                    None, :, None
                ]
                - CENTRE[1]
            )
            ** 2
            + (
                (torch.arange(SHAPE[2], dtype=torch.float64) * V_SIZE)[
                    None, None, :
                ]
                - CENTRE[2]
            )
            ** 2
        )
        - 40.0
    )
    assert torch.allclose(d.cpu(), expected)


def test_band_distance_rejects_unknown_geometry():
    with pytest.raises(NotImplementedError):
        rd.band_distance({"type": "mesh"}, SHAPE, (0, 0, 0), V_SIZE, "cpu")


def test_band_distance_field_needs_the_tensor():
    with pytest.raises(ValueError):
        rd.band_distance(
            {"type": "field", "spacing_A": 10.0},
            SHAPE,
            (0, 0, 0),
            V_SIZE,
            "cpu",
        )


def _sphere_field_tensor(spacing=10.0, n=(20, 20, 20)):
    """Return the sphere distance on a construction grid.

    The tensor is (nx, ny, nz) float64.
    """
    x = spacing * torch.arange(n[0], dtype=torch.float64)
    y = spacing * torch.arange(n[1], dtype=torch.float64)
    z = spacing * torch.arange(n[2], dtype=torch.float64)
    return (
        torch.sqrt(
            (x[:, None, None] - CENTRE[0]) ** 2
            + (y[None, :, None] - CENTRE[1]) ** 2
            + (z[None, None, :] - CENTRE[2]) ** 2
        )
        - 40.0
    )


FIELD_GEOMETRY = {
    "type": "field",
    "field": "tomo_001_band_001.mrc",
    "spacing_A": 10.0,
    "origin_A": [0.0, 0.0, 0.0],
    "shape_vox": [20, 20, 20],
}


@pytest.mark.parametrize("device", DEVICES)
def test_field_band_interpolates_the_construction_field(device):
    """At a render voxel on a construction node the value is
    the node's, exactly; halfway it is the trilinear mean."""
    field = _sphere_field_tensor()
    d = rd.band_distance(
        FIELD_GEOMETRY, SHAPE, (2, 0, 0), V_SIZE, device, field=field
    ).cpu()
    assert d.dtype == torch.float64
    # render voxel (i, j, k) at 5 A with origin 2 -> ((i + 2) * 5, 5 j, 5 k);
    # even offsets are nodes
    for i, j, k in ((0, 0, 0), (2, 4, 6), (6, 2, 8)):
        node = ((i + 2) // 2, j // 2, k // 2)
        assert d[i, j, k] == field[node]
    # halfway along x between nodes (1, 0, 0) and (2, 0, 0)
    assert d[1, 0, 0] == pytest.approx(
        0.5 * (field[1, 0, 0] + field[2, 0, 0]).item()
    )
    # against the closed form, the interpolation error of a 10 A grid on
    # r = 40 A
    exact = rd.band_distance(GEOMETRY, SHAPE, (2, 0, 0), V_SIZE, device).cpu()
    shell = exact.abs() <= 30.0
    assert (d - exact).abs()[shell].max() < 2.0  # r = 40 A toy at a 10 A grid
    assert (d - exact).abs()[shell].mean() < 0.4
    # clamped outside the construction box (no NaN, nearest face)
    far = rd.band_distance(
        FIELD_GEOMETRY, (4, 4, 4), (60, 60, 60), V_SIZE, device, field=field
    ).cpu()
    assert torch.all(torch.isfinite(far)) and torch.all(
        far == field[19, 19, 19]
    )


@pytest.mark.parametrize("device", DEVICES)
def test_field_band_fills_and_labels_like_the_sphere(device):
    field = _sphere_field_tensor()
    band = rd.Band(
        entity=4, d_max_A=12.0, geometry=FIELD_GEOMETRY, field=field
    )
    params = rd.RenderParams(
        v_size=V_SIZE,
        ice_density_g_cm3=0.93,
        band_occupancy="core",
        band_core_A=6.0,
    )
    tile = rd.render_tile(
        [], SHAPE, params, device=device, bands=[band], label_keys=True
    )
    d = rd.band_distance(
        FIELD_GEOMETRY, SHAPE, (0, 0, 0), V_SIZE, device, field=field
    ).abs()
    inside, core = d <= 12.0, d <= 6.0
    assert bool(torch.equal(tile.band_mask, inside))
    assert torch.all(tile.occupancy[core] == 1.0)
    assert torch.all(tile.occupancy[inside & ~core] == 0.0)
    keys = tile.label_keys.reshape(SHAPE)
    assert torch.all(keys[inside] == 4 * 2**32)
    assert torch.all(keys[~inside] == 0)


@pytest.mark.parametrize("device", DEVICES)
def test_band_adds_no_density_and_fills_occupancy(device):
    band = rd.Band(entity=3, d_max_A=12.0, geometry=GEOMETRY)
    params = rd.RenderParams(
        v_size=V_SIZE, ice_density_g_cm3=0.93, band_occupancy="full"
    )
    tile = rd.render_tile(
        [], SHAPE, params, device=device, bands=[band], label_keys=True
    )
    inside = _d_abs(device) <= 12.0
    assert bool(torch.equal(tile.band_mask, inside))
    # no atoms, so the density is exactly the ice outside the band and 0 inside
    assert torch.all(tile.density[inside] == 0.0)
    assert torch.allclose(
        tile.density[~inside],
        torch.full_like(tile.density[~inside], tile.ice_level),
    )
    assert torch.all(tile.occupancy[inside] == 1.0)
    assert torch.all(tile.occupancy[~inside] == 0.0)
    # every band voxel carries the entity key with instance 0, nothing else
    # does
    keys = tile.label_keys.reshape(SHAPE)
    assert torch.all(keys[inside] == 3 * 2**32)
    assert torch.all(keys[~inside] == 0)


@pytest.mark.parametrize("device", DEVICES)
def test_core_mode_fills_only_the_core(device):
    band = rd.Band(entity=3, d_max_A=12.0, geometry=GEOMETRY)
    params = rd.RenderParams(
        v_size=V_SIZE,
        ice_density_g_cm3=0.93,
        band_occupancy="core",
        band_core_A=6.0,
    )
    tile = rd.render_tile(
        [], SHAPE, params, device=device, bands=[band], label_keys=True
    )
    d = _d_abs(device)
    inside, core = d <= 12.0, d <= 6.0
    assert torch.all(tile.occupancy[core] == 1.0)
    assert torch.all(tile.occupancy[inside & ~core] == 0.0)
    assert torch.all(tile.density[core] == 0.0)
    assert torch.allclose(
        tile.density[inside & ~core],
        torch.full_like(tile.density[inside & ~core], tile.ice_level),
    )
    # the label band is still the full band
    assert bool(torch.equal(tile.band_mask, inside))


def test_band_forces_occupancy_over_negative_vdw_ringing():
    """The band overrides, rather than adds to, the smoothed vdW term."""
    atoms = AtomSet(
        xyz=np.zeros((1, 3), dtype=np.float32),
        z=np.array([6], dtype=np.int8),
        vdw_volume_A3=np.array([5000.0], dtype=np.float32),
    )
    inst = rd.Instances(
        atoms=atoms,
        positions=np.array([[80.0, 80.0, 80.0]], dtype=np.float32),
        quaternions=np.array([[1.0, 0.0, 0.0, 0.0]], dtype=np.float32),
        entity=1,
        row_index=np.array([0], dtype=np.int32),
    )
    band = rd.Band(entity=2, d_max_A=30.0, geometry=GEOMETRY)
    params = rd.RenderParams(
        v_size=V_SIZE, ice_density_g_cm3=0.93, band_occupancy="full"
    )
    tile = rd.render_tile(
        [inst], SHAPE, params, device="cpu", bands=[band], label_keys=True
    )
    inside = _d_abs() <= 30.0
    # the sharp single-atom vdW blob rings negative somewhere in the band
    assert torch.all(tile.occupancy[inside] == 1.0)


def test_seed_band_respects_amax():
    key_grid = torch.zeros(8, dtype=torch.int64)
    key_grid[0] = 5 * 2**32 + 7  # a protein row already there
    key_grid[1] = 2 * 2**32 + 3  # a lipid atom of the band's own entity
    band = torch.tensor([True, True, True, False, False, False, False, False])
    labels.seed_band(key_grid, band, entity=2)
    assert key_grid[0] == 5 * 2**32 + 7
    assert key_grid[1] == 2 * 2**32 + 3
    assert key_grid[2] == 2 * 2**32
    assert torch.all(key_grid[3:] == 0)


def test_render_config_band_keys_validate_and_pass_through():
    config = RenderConfig.from_dict(
        {"v_size": 5.0, "band_occupancy": "core", "band_core_A": 12.0}
    )
    params = config.params(0, 1)
    assert params.band_occupancy == "core" and params.band_core_A == 12.0
    with pytest.raises(ValueError):
        RenderConfig.from_dict({"v_size": 5.0, "band_occupancy": "half"})
    with pytest.raises(ValueError):
        RenderConfig.from_dict({"v_size": 5.0, "band_core_A": 0.0})


# ---------------------------------------------------------------- B: core fill
def _carbon(positions, vdw=20.0, entity=1):
    """Return a few carbon atoms as one template, posed once per position."""
    atoms = AtomSet(
        xyz=np.zeros((1, 3), dtype=np.float32),
        z=np.array([6], dtype=np.int8),
        vdw_volume_A3=np.array([vdw], dtype=np.float32),
    )
    positions = np.asarray(positions, dtype=np.float32)
    return rd.Instances(
        atoms=atoms,
        positions=positions,
        quaternions=np.tile(
            np.array([[1.0, 0.0, 0.0, 0.0]], dtype=np.float32),
            (len(positions), 1),
        ),
        entity=entity,
        row_index=np.arange(len(positions), dtype=np.int32),
    )


def test_core_fill_is_off_by_default_and_refused_on_the_footprint_path():
    assert rd.RenderParams(v_size=V_SIZE).band_core_fill is False
    params = rd.RenderParams(
        v_size=V_SIZE, ice_density_g_cm3=0.0, band_core_fill=True
    )
    with pytest.raises(ValueError):
        rd.render_tile([], SHAPE, params, device="cpu", weights="z")
    with pytest.raises(ValueError):
        rd.render_tile(
            [],
            SHAPE,
            rd.RenderParams(
                v_size=V_SIZE,
                band_core_fill=True,
                band_core_fill_density_g_cm3=0.0,
            ),
            device="cpu",
        )


@pytest.mark.parametrize("device", DEVICES)
@pytest.mark.parametrize("mode", ["core", "full"])
def test_core_fill_floors_the_empty_core_at_the_hydrocarbon_level(
    device, mode
):
    """No atoms: the core gets exactly V_hc, the rest of the band and the
    solvent stay as without the fill; occupancy, masks and labels too."""
    band = rd.Band(entity=3, d_max_A=12.0, geometry=GEOMETRY)
    kw = dict(
        v_size=V_SIZE,
        ice_density_g_cm3=0.93,
        band_occupancy=mode,
        band_core_A=6.0,
    )
    off = rd.render_tile(
        [],
        SHAPE,
        rd.RenderParams(**kw),
        device=device,
        bands=[band],
        label_keys=True,
    )
    on = rd.render_tile(
        [],
        SHAPE,
        rd.RenderParams(band_core_fill=True, **kw),
        device=device,
        bands=[band],
        label_keys=True,
    )
    d = _d_abs(device)
    inside, core = d <= 12.0, d <= 6.0
    level = solvent.hydrocarbon_level(solvent.HYDROCARBON_DENSITY_G_CM3)
    assert level == pytest.approx(5.28, abs=0.01)
    assert torch.all(off.density[core] == 0.0)
    assert torch.allclose(
        on.density[core], torch.full_like(on.density[core], level)
    )
    assert torch.equal(on.density[~core], off.density[~core])
    assert torch.equal(on.occupancy, off.occupancy)
    assert torch.equal(on.band_mask, off.band_mask) and torch.equal(
        on.band_fill, off.band_fill
    )
    assert torch.equal(on.label_keys, off.label_keys)
    assert torch.equal(on.atom_occupancy, off.atom_occupancy)
    # the head zone keeps its mode: water in "core", vacuum in "full"
    heads = inside & ~core
    expected = off.ice_level if mode == "core" else 0.0
    assert torch.allclose(
        on.density[heads], torch.full_like(on.density[heads], expected)
    )


@pytest.mark.parametrize("device", DEVICES)
def test_core_fill_is_the_shortfall_against_the_hydrocarbon_occupancy(device):
    """With atoms in the core the fill is V_hc * clip(1 - occ / occ_hc, 0, 1)
    on the atoms' own occupancy: nothing where they pack at the
    continuum's density, and nothing anywhere outside the core."""
    band = rd.Band(entity=1, d_max_A=12.0, geometry=GEOMETRY)
    # a dense clump (occupancy saturates) plus a sparse scatter in the core
    inst = _carbon(
        [[80.0, 80.0, 40.0 + dz] for dz in (-2.0, 0.0, 2.0)]
        + [[80.0, 80.0, 123.0]],
        vdw=400.0,
    )
    kw = dict(
        v_size=V_SIZE,
        ice_density_g_cm3=0.93,
        band_occupancy="core",
        band_core_A=6.0,
    )
    off = rd.render_tile(
        [inst],
        SHAPE,
        rd.RenderParams(**kw),
        device=device,
        bands=[band],
        label_keys=True,
    )
    on = rd.render_tile(
        [inst],
        SHAPE,
        rd.RenderParams(band_core_fill=True, **kw),
        device=device,
        bands=[band],
        label_keys=True,
    )
    core = _d_abs(device) <= 6.0
    rho = solvent.HYDROCARBON_DENSITY_G_CM3
    expected = solvent.hydrocarbon_level(rho) * torch.clamp(
        1.0 - off.atom_occupancy / solvent.hydrocarbon_occupancy(rho), 0.0, 1.0
    )
    added = on.density - off.density
    assert torch.allclose(added[core], expected[core], atol=1e-5)
    assert torch.all(added[~core] == 0.0)
    packed = core & (off.atom_occupancy >= solvent.hydrocarbon_occupancy(rho))
    assert packed.any() and torch.all(added[packed] == 0.0)
    assert (added[core] > 0).any()
    # the fill honours the hydrogen folding of the atoms
    on_nofold = rd.render_tile(
        [inst],
        SHAPE,
        rd.RenderParams(band_core_fill=True, fold_hydrogens=False, **kw),
        device=device,
        bands=[band],
        label_keys=True,
    )
    off_nofold = rd.render_tile(
        [inst],
        SHAPE,
        rd.RenderParams(fold_hydrogens=False, **kw),
        device=device,
        bands=[band],
        label_keys=True,
    )
    ratio = solvent.hydrocarbon_level(
        rho, fold_hydrogens=False
    ) / solvent.hydrocarbon_level(rho)
    assert torch.allclose(
        (on_nofold.density - off_nofold.density)[core],
        ratio * expected[core],
        atol=1e-5,
    )


@pytest.mark.parametrize("device", DEVICES)
def test_core_fill_cedes_the_displaced_lipids_footprint_to_the_ice(device):
    """Where another entity's atoms sit in the band with no lipid
    packing, the band stops drying and the solvent fills; the fill must
    not put hydrocarbon there either."""
    band = rd.Band(entity=1, d_max_A=12.0, geometry=GEOMETRY)
    protein = _carbon([[80.0, 80.0, 40.0]], vdw=400.0, entity=7)
    kw = dict(
        v_size=V_SIZE,
        ice_density_g_cm3=0.93,
        band_occupancy="core",
        band_core_A=6.0,
    )
    off = rd.render_tile(
        [protein],
        SHAPE,
        rd.RenderParams(**kw),
        device=device,
        bands=[band],
        label_keys=True,
    )
    on = rd.render_tile(
        [protein],
        SHAPE,
        rd.RenderParams(band_core_fill=True, **kw),
        device=device,
        bands=[band],
        label_keys=True,
    )
    core = _d_abs(device) <= 6.0
    fp = off.band_footprint
    assert fp.any() and (fp & core).any()
    added = on.density - off.density
    assert torch.all(added[fp] == 0.0)
    assert torch.all(added[~core] == 0.0)
    far = core & ~fp & (off.atom_occupancy == 0.0)
    assert far.any()
    assert torch.allclose(
        added[far],
        torch.full_like(
            added[far],
            solvent.hydrocarbon_level(solvent.HYDROCARBON_DENSITY_G_CM3),
        ),
    )


def test_render_config_core_fill_keys_validate_and_pass_through():
    config = RenderConfig.from_dict({"v_size": 5.0})
    assert config.band_core_fill is False
    params = config.params(0, 1)
    assert (
        params.band_core_fill is False
        and params.band_core_fill_density_g_cm3
        == solvent.HYDROCARBON_DENSITY_G_CM3
    )
    config = RenderConfig.from_dict(
        {
            "v_size": 5.0,
            "band_core_fill": True,
            "band_core_fill_density_g_cm3": 0.8,
        }
    )
    params = config.params(0, 1)
    assert (
        params.band_core_fill is True
        and params.band_core_fill_density_g_cm3 == 0.8
    )
    with pytest.raises(ValueError):
        RenderConfig.from_dict(
            {"v_size": 5.0, "band_core_fill_density_g_cm3": 0.0}
        )


# ----------------------------------------------------------------- supersample
@pytest.mark.parametrize("device", DEVICES)
def test_supersampled_band_fills_at_the_coarse_grid(device):
    band = rd.Band(entity=3, d_max_A=12.0, geometry=GEOMETRY)
    params = rd.RenderParams(
        v_size=V_SIZE,
        ice_density_g_cm3=0.93,
        band_occupancy="full",
        supersample=2,
    )
    tile = rd.render_tile(
        [], SHAPE, params, device=device, bands=[band], label_keys=True
    )
    inside = _d_abs(device) <= 12.0
    assert tuple(tile.band_fill.shape) == SHAPE
    assert tuple(tile.occupancy.shape) == SHAPE
    # The occupancy is clamped on the fine grid and then
    # cropped with the taper, so the band edge rings (1.3 percent
    # alternating at the coarse Nyquist, decaying over ~5 voxels) and
    # the occupancy is 1 only to the ringing, not to 1e-3.
    assert torch.all(tile.band_fill[inside] == 1.0)
    thick = rd.Band(entity=3, d_max_A=30.0, geometry=GEOMETRY)
    tile = rd.render_tile(
        [], SHAPE, params, device=device, bands=[thick], label_keys=True
    )
    core = _d_abs(device) <= 10.0
    print(f"occupancy over the core: min {tile.occupancy[core].min():.6f}")
    assert tuple(tile.band_fill.shape) == SHAPE
    assert torch.all(tile.occupancy[core] >= 0.97)


@pytest.mark.parametrize("device", DEVICES)
def test_supersampled_core_fill_is_cropped_with_the_ice(device):
    """The core fill at ``supersample = 2``: taken on the fine grid and added
    before the Fourier crop, so the tile comes back at the coarse shape,
    the core sits at V_hc and its edge rings exactly as the ice's does."""
    band = rd.Band(entity=3, d_max_A=30.0, geometry=GEOMETRY)
    kw = dict(
        v_size=V_SIZE,
        ice_density_g_cm3=0.93,
        band_occupancy="core",
        band_core_A=20.0,
        supersample=2,
    )
    off = rd.render_tile(
        [],
        SHAPE,
        rd.RenderParams(**kw),
        device=device,
        bands=[band],
        label_keys=True,
    )
    on = rd.render_tile(
        [],
        SHAPE,
        rd.RenderParams(band_core_fill=True, **kw),
        device=device,
        bands=[band],
        label_keys=True,
    )
    level = solvent.hydrocarbon_level(solvent.HYDROCARBON_DENSITY_G_CM3)
    assert tuple(on.density.shape) == SHAPE
    added = (on.density - off.density) / level
    deep = _d_abs(device) <= 12.0
    assert added[deep].mean().item() == pytest.approx(1.0, abs=0.01)
    # With band_fill == core, the ice fills 1 - core: the fill and the ice
    # see the same tapered crop of the same step, ringing included.
    dry = 1.0 - off.density / off.ice_level
    assert torch.allclose(added, dry, atol=1e-5)
    # the taper bounds the overshoot (about 10 percent at the core edge)
    assert added.max().item() <= 1.15
    assert torch.equal(on.occupancy, off.occupancy)
    assert torch.equal(on.band_fill, off.band_fill) and torch.equal(
        on.band_mask, off.band_mask
    )
    assert torch.equal(on.label_keys, off.label_keys)


@pytest.mark.parametrize("device", DEVICES)
@pytest.mark.parametrize("ss", [1, 2])
def test_core_fill_off_leaves_the_render_untouched(device, ss):
    """B off is main's render whatever the B knobs say, at s = 1 and s = 2."""
    band = rd.Band(entity=1, d_max_A=12.0, geometry=GEOMETRY)
    inst = _carbon([[80.0, 80.0, 40.0], [80.0, 80.0, 123.0]], vdw=400.0)
    protein = _carbon([[80.0, 123.0, 80.0]], vdw=400.0, entity=7)
    kw = dict(
        v_size=V_SIZE,
        ice_density_g_cm3=0.93,
        band_occupancy="core",
        band_core_A=6.0,
        supersample=ss,
    )
    ref = rd.render_tile(
        [inst, protein],
        SHAPE,
        rd.RenderParams(**kw),
        device=device,
        bands=[band],
        label_keys=True,
    )
    off = rd.render_tile(
        [inst, protein],
        SHAPE,
        rd.RenderParams(
            band_core_fill=False, band_core_fill_density_g_cm3=0.85, **kw
        ),
        device=device,
        bands=[band],
        label_keys=True,
    )
    for name in (
        "density",
        "occupancy",
        "label_keys",
        "atom_occupancy",
        "band_fill",
        "band_mask",
        "band_footprint",
        "claim_occupancy",
    ):
        assert torch.equal(getattr(off, name), getattr(ref, name)), name
