"""Bands, claims and the lipid footprint at ``supersample = 2``.

The fixtures are those of ``test_render_band_cede``: a sphere band, a
protein ball sitting in it and a lone protein atom. At ``s = 2`` the
band fields live on the fine grid and the labels see them strided.
"""

import numpy as np
import pytest
import torch

from polnet.render import density as rd
from tests.unit import test_render_band_cede as cede

DEVICES = cede.DEVICES
SS = 2


def _render(instances, device, ss=SS):
    band = rd.Band(entity=cede.LIPID, d_max_A=12.0, geometry=cede.GEOMETRY)
    params = rd.RenderParams(v_size=cede.V_SIZE, supersample=ss)
    return rd.render_tile(
        instances,
        cede.SHAPE,
        params,
        device=device,
        label_keys=True,
        bands=[band],
    )


def _scene():
    return [
        cede._instances(cede.LIPID, cede.LIPID_HEADS, [[0.0, 0.0, 0.0]]),
        cede._instances(cede.PROTEIN, [cede.ON_SPHERE], cede.BALL),
        cede._instances(cede.PROTEIN, [cede.LONE], [[0.0, 0.0, 0.0]]),
    ]


@pytest.mark.parametrize("device", DEVICES)
def test_band_fields_have_the_coarse_shape(device):
    rendered = _render(_scene(), device)
    assert tuple(rendered.band_footprint.shape) == cede.SHAPE
    assert tuple(rendered.band_fill.shape) == cede.SHAPE
    assert tuple(rendered.band_mask.shape) == cede.SHAPE
    assert tuple(rendered.claim_occupancy.shape) == cede.SHAPE
    assert tuple(rendered.claim_keys.shape) == (np.prod(cede.SHAPE),)
    assert tuple(rendered.band_keys.shape) == (np.prod(cede.SHAPE),)
    assert tuple(rendered.label_keys.shape) == (np.prod(cede.SHAPE),)
    claim = rendered.claim_occupancy
    assert float(claim.min()) >= 0.0 and float(claim.max()) <= 1.0
    assert float(claim.max()) > 0.0


@pytest.mark.parametrize("device", DEVICES)
def test_strided_band_mask_equals_the_coarse_evaluation(device):
    rendered = _render(_scene(), device)
    d_abs = rd.band_distance(
        cede.GEOMETRY,
        cede.SHAPE,
        (0, 0, 0),
        cede.V_SIZE,
        device,
    ).abs()
    assert torch.equal(rendered.band_mask, d_abs <= 12.0)


@pytest.mark.parametrize("device", DEVICES)
def test_protein_takes_the_band_voxels_at_s2(device):
    rendered = _render(_scene(), device)
    band = rendered.band_mask.cpu()
    occ = rendered.claim_occupancy.cpu()
    entity, instance = (t.cpu() for t in cede._labels(rendered))
    claimed = band & (occ >= cede.THRESHOLD)
    assert claimed.sum() > 0
    assert torch.all(entity[claimed] == cede.PROTEIN)
    assert torch.all(entity[band & ~claimed] == cede.LIPID)
    lone = cede._voxel(cede.LONE)
    assert band[lone] and entity[lone] == cede.LIPID
    for k, head in enumerate(cede.LIPID_HEADS):
        v = cede._voxel(head)
        assert entity[v] == cede.LIPID and instance[v] == k + 1
