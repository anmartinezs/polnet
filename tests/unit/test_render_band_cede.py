"""The band label cedes to another entity's own occupancy.

A lipid band (entity 3) on a sphere, a compact "protein" (entity 7) sitting
in it and a lone protein atom elsewhere in it. The label pipeline of
``engine._render_tiles`` is replayed on one tile: inside the band a voxel is
the protein's where the protein's own vdW occupancy reaches the label
threshold, atom centre or not, and the membrane's everywhere else (a lone
atom centre does not outrank it); outside the band, and with no other
entity in the band, the labels are those of the plain grow without the
cede step (``_plain_grow_labels``).
"""

import numpy as np
import pytest
import torch

from polnet.render import density as rd
from polnet.render import labels
from polnet.templates.atoms import AtomSet

DEVICES = ["cpu"] + (["cuda"] if torch.cuda.is_available() else [])
SHAPE = (32, 32, 32)
V_SIZE = 5.0
HALO = 4
THRESHOLD = 0.5
CENTRE = np.array([80.0, 80.0, 80.0])
GEOMETRY = {"type": "sphere", "center_A": CENTRE.tolist(), "radius_A": 40.0}
LIPID, PROTEIN = 3, 7
R_C = 1.70


def _atoms(xyz):
    xyz = np.asarray(xyz, dtype=np.float32).reshape(-1, 3)
    return AtomSet(
        xyz=xyz,
        z=np.full(len(xyz), 6, dtype=np.int8),
        vdw_volume_A3=np.full(
            len(xyz), 4.0 / 3.0 * np.pi * R_C**3, dtype=np.float32
        ),
    )


def _instances(entity, centres, local):
    centres = np.asarray(centres, dtype=np.float32).reshape(-1, 3)
    q = np.tile(
        np.array([1.0, 0.0, 0.0, 0.0], dtype=np.float32), (len(centres), 1)
    )
    return rd.Instances(
        atoms=_atoms(local),
        positions=centres,
        quaternions=q,
        entity=entity,
        row_index=np.arange(len(centres), dtype=np.int32),
    )


ON_SPHERE = CENTRE + np.array([40.0, 0.0, 0.0])  # d = 0
# a dense ball of carbons (1.5 A lattice, r <= 9 A) around ON_SPHERE, its
# central voxel left without an atom centre (a cavity its neighbours fill),
# and one lone carbon
_g = np.arange(-9.0, 9.1, 1.5)
BALL = np.stack(np.meshgrid(_g, _g, _g, indexing="ij"), -1).reshape(-1, 3)
BALL = BALL[np.linalg.norm(BALL, axis=1) <= 9.0]
BALL = BALL[
    np.any(
        np.round((ON_SPHERE + BALL) / V_SIZE) != np.round(ON_SPHERE / V_SIZE),
        axis=1,
    )
]
LONE = CENTRE + np.array([0.0, -41.0, 2.0])  # in the band, far from the ball
LIPID_HEADS = [
    CENTRE + 40.0 * np.array(u) for u in ([0, 0, 1], [0, 0, -1], [0, 1, 0])
]


def _render(instances, device):
    band = rd.Band(entity=LIPID, d_max_A=12.0, geometry=GEOMETRY)
    params = rd.RenderParams(v_size=V_SIZE)
    return rd.render_tile(
        instances, SHAPE, params, device=device, label_keys=True, bands=[band]
    )


def _plain_grow_labels(rendered):
    """Return the labels without the cede step.

    Grow over atoms | band, strip the lipid label off the band.
    """
    mask = (rendered.atom_occupancy >= THRESHOLD) | rendered.band_mask
    entity, instance = labels.grow_labels(
        rendered.label_keys, mask, SHAPE, HALO
    )
    strip = (entity == LIPID) & ~rendered.band_mask
    return torch.where(strip, 0, entity), torch.where(strip, 0, instance)


def _labels(rendered):
    entity, instance = _plain_grow_labels(rendered)
    if rendered.claim_keys is not None:
        entity, instance = labels.cede_band(
            entity,
            instance,
            rendered.band_mask,
            rendered.band_keys,
            rendered.claim_keys,
            rendered.claim_occupancy >= THRESHOLD,
            SHAPE,
            HALO,
            key_table=rendered.key_table,
        )
    return entity, instance


def _voxel(p):
    return tuple(int(v) for v in np.round(np.asarray(p) / V_SIZE))


@pytest.mark.parametrize("device", DEVICES)
def test_band_alone_keeps_no_claim(device):
    rendered = _render(
        [_instances(LIPID, LIPID_HEADS, [[0.0, 0.0, 0.0]])], device
    )
    assert (
        rendered.claim_keys is None
        and rendered.claim_occupancy is None
        and rendered.band_keys is None
    )


@pytest.mark.parametrize("device", DEVICES)
def test_protein_takes_the_band_voxels_its_occupancy_claims(device):
    rendered = _render(
        [
            _instances(LIPID, LIPID_HEADS, [[0.0, 0.0, 0.0]]),
            _instances(PROTEIN, [ON_SPHERE], BALL),
            _instances(PROTEIN, [LONE], [[0.0, 0.0, 0.0]]),
        ],
        device,
    )
    band = rendered.band_mask.cpu()
    occ = rendered.claim_occupancy.cpu()
    entity, instance = (t.cpu() for t in _labels(rendered))
    plain_entity, plain_instance = (
        t.cpu() for t in _plain_grow_labels(rendered)
    )

    claimed = band & (occ >= THRESHOLD)
    assert claimed.sum() > 0
    # every claimed band voxel is the protein's, every other band voxel the
    # membrane's
    assert torch.all(entity[claimed] == PROTEIN)
    assert torch.all(entity[band & ~claimed] == LIPID)
    # the protein gained band voxels without an atom centre of its own
    centres = np.round((ON_SPHERE + BALL) / V_SIZE).astype(int)
    centre_mask = torch.zeros(SHAPE, dtype=torch.bool)
    centre_mask[tuple(torch.as_tensor(centres).T)] = True
    cavity = _voxel(ON_SPHERE)
    assert claimed[cavity] and not centre_mask[cavity]
    assert (claimed & ~centre_mask).sum() > 0
    assert entity[cavity] == PROTEIN and plain_entity[cavity] == LIPID
    assert torch.all(plain_entity[claimed & ~centre_mask] == LIPID)
    # the lone atom: its centre wins the band voxel by amax without the
    # cede step; with it, the voxel is the membrane's
    lone = _voxel(LONE)
    assert band[lone] and occ[lone] < THRESHOLD
    assert (
        plain_entity[lone] == PROTEIN
        and entity[lone] == LIPID
        and instance[lone] == 0
    )
    # the lipid heads keep their own instance ids
    for k, head in enumerate(LIPID_HEADS):
        assert (
            entity[_voxel(head)] == LIPID and instance[_voxel(head)] == k + 1
        )
    # outside the band nothing changes
    assert torch.equal(entity[~band], plain_entity[~band])
    assert torch.equal(instance[~band], plain_instance[~band])


@pytest.mark.parametrize("device", DEVICES)
def test_protein_outside_the_band_changes_nothing(device):
    rendered = _render(
        [
            _instances(LIPID, LIPID_HEADS, [[0.0, 0.0, 0.0]]),
            _instances(
                PROTEIN, [CENTRE], BALL
            ),  # d = -40: well inside the sphere
        ],
        device,
    )
    assert rendered.claim_keys is not None
    entity, instance = _labels(rendered)
    plain_entity, plain_instance = _plain_grow_labels(rendered)
    assert torch.equal(entity, plain_entity) and torch.equal(
        instance, plain_instance
    )


@pytest.mark.parametrize("device", DEVICES)
def test_claim_leaves_the_density_alone(device):
    protein = [_instances(PROTEIN, [ON_SPHERE], BALL)]
    lipids = [_instances(LIPID, LIPID_HEADS, [[0.0, 0.0, 0.0]])]
    with_labels = _render(lipids + protein, device)
    band = rd.Band(entity=LIPID, d_max_A=12.0, geometry=GEOMETRY)
    params = rd.RenderParams(v_size=V_SIZE)
    without = rd.render_tile(
        lipids + protein,
        SHAPE,
        params,
        device=device,
        label_keys=False,
        bands=[band],
    )
    assert torch.equal(with_labels.density, without.density)
    assert torch.equal(with_labels.occupancy, without.occupancy)


# ------------------------------------ the displaced lipids' footprint
def _packed_shell(hole_centre, hole_r, spacing=3.0, half=10.0):
    """Lipid-like carbons filling |d| <= half of the sphere, with a hole.

    The hole has radius hole_r around hole_centre.
    """
    g = np.arange(-60.0, 60.1, spacing)
    pts = np.stack(np.meshgrid(g, g, g, indexing="ij"), -1).reshape(-1, 3)
    d = np.linalg.norm(pts, axis=1) - 40.0
    keep = (np.abs(d) <= half) & (
        np.linalg.norm(pts + CENTRE - hole_centre, axis=1) > hole_r
    )
    return pts[keep]


@pytest.mark.parametrize("device", DEVICES)
@pytest.mark.parametrize("mode", ["core", "full"])
def test_band_drying_lifts_over_the_displaced_lipids_only(device, mode):
    band = rd.Band(entity=LIPID, d_max_A=12.0, geometry=GEOMETRY)
    params = rd.RenderParams(
        v_size=V_SIZE, band_occupancy=mode, band_core_A=10.0
    )
    lipids = _instances(LIPID, [CENTRE], _packed_shell(ON_SPHERE, 22.0))
    protein = _instances(PROTEIN, [ON_SPHERE], BALL)
    with_p = rd.render_tile(
        [lipids, protein],
        SHAPE,
        params,
        device=device,
        label_keys=True,
        bands=[band],
    )
    alone = rd.render_tile(
        [lipids], SHAPE, params, device=device, label_keys=True, bands=[band]
    )
    fp = with_p.band_footprint.cpu()
    assert alone.band_footprint is None
    # the hole the protein left is released, the packed membrane is not
    hole = _voxel(
        ON_SPHERE + np.array([0.0, 15.0, 0.0])
    )  # in the hole, beside the ball
    far = _voxel(
        CENTRE + np.array([-40.0, 0.0, 0.0])
    )  # the intact side of the sphere
    assert fp[hole] and not fp[far]
    assert fp.sum() > 0 and not torch.any(fp & ~with_p.band_mask.cpu())
    # inside the footprint the band does not force the occupancy: ice in
    # what the atoms leave
    assert with_p.band_fill.cpu()[fp].max() == 0.0
    assert with_p.occupancy.cpu()[hole] < 0.5
    # outside it, the band fill is that of the render without the protein
    released = fp & (alone.band_fill.cpu() > 0)
    assert torch.equal(with_p.band_fill.cpu()[~fp], alone.band_fill.cpu()[~fp])
    assert released.sum() > 0
    # the density does not depend on whether labels are asked for
    density_only = rd.render_tile(
        [lipids, protein],
        SHAPE,
        params,
        device=device,
        label_keys=False,
        bands=[band],
    )
    assert torch.equal(density_only.density, with_p.density)
    assert torch.equal(density_only.band_footprint, with_p.band_footprint)


@pytest.mark.parametrize("device", DEVICES)
def test_intact_membrane_with_a_protein_outside_keeps_its_drying(device):
    band = rd.Band(entity=LIPID, d_max_A=12.0, geometry=GEOMETRY)
    params = rd.RenderParams(
        v_size=V_SIZE, band_occupancy="core", band_core_A=10.0
    )
    lipids = _instances(LIPID, [CENTRE], _packed_shell(ON_SPHERE, 0.0))
    protein = _instances(PROTEIN, [CENTRE], BALL)  # d = -40: not in the band
    with_p = rd.render_tile(
        [lipids, protein], SHAPE, params, device=device, bands=[band]
    )
    alone = rd.render_tile(
        [lipids], SHAPE, params, device=device, bands=[band]
    )
    assert not with_p.band_footprint.any()
    assert torch.equal(with_p.band_fill, alone.band_fill)


def test_lipid_packing_threshold_follows_the_render_voxel():
    table = dict(rd.LIPID_PACKING_CORE_MIN)
    for v in (5.0, 10.0):
        assert rd.lipid_packing_min(v) == pytest.approx(
            rd.LIPID_PACKING_FRACTION * table[v]
        )
    # coarser voxels average the packing over more volume: a higher threshold
    assert rd.lipid_packing_min(10.0) > rd.lipid_packing_min(5.0)
    # linear between entries, held at the ends
    mid = 0.5 * (table[10.0] + table[12.5])
    assert rd.lipid_packing_min(11.25) == pytest.approx(
        rd.LIPID_PACKING_FRACTION * mid
    )
    v_lo, v_hi = (
        rd.LIPID_PACKING_CORE_MIN[0][0],
        rd.LIPID_PACKING_CORE_MIN[-1][0],
    )
    assert rd.lipid_packing_min(v_lo / 2) == rd.lipid_packing_min(v_lo)
    assert rd.lipid_packing_min(v_hi * 2) == rd.lipid_packing_min(v_hi)
    # always below the intact core's own minimum: an intact membrane never
    # qualifies
    for v, low in rd.LIPID_PACKING_CORE_MIN:
        assert rd.lipid_packing_min(v) < low
