"""The band's ``label_box_A`` clips the membrane label and the solvent
override to the placement domain (the margin is unlabelled background ice)."""

import numpy as np
import pytest

from polnet.render import density as rd
from polnet.render import engine
from polnet.sample.membranes import lipids as lp
from polnet.utils import lio

V_SIZE = 10.0
SHAPE = (24, 24, 24)
GEOMETRY = {
    "type": "sphere",
    "center_A": [120.0, 120.0, 120.0],
    "radius_A": 70.0,
}
BOX = ((40.0, 40.0, 40.0), (200.0, 200.0, 200.0))  # offset 4 voxels at 10 A


def test_label_box_a_is_bg_voi():
    box = lp.label_box_a((24, 24, 24), (4, 4, 4), V_SIZE)
    assert box == [[40.0, 40.0, 40.0], [200.0, 200.0, 200.0]]
    # the half-open rule reproduces bg_voi at the construction grid ...
    mask = rd.box_mask(box, SHAPE, (0, 0, 0), V_SIZE, "cpu").numpy()
    bg_voi = np.zeros(SHAPE, dtype=bool)
    bg_voi[4:20, 4:20, 4:20] = True
    assert np.array_equal(mask, bg_voi)
    # ... and at the 5 A render grid (voxel 8 = 40 A in, voxel 40 = 200 A out)
    fine = rd.box_mask(box, (48, 48, 48), (0, 0, 0), 5.0, "cpu").numpy()
    expected = np.zeros((48, 48, 48), dtype=bool)
    expected[8:40, 8:40, 8:40] = True
    assert np.array_equal(fine, expected)
    # an offset tile sees the same voxels
    tile = rd.box_mask(box, (10, 10, 10), (5, 35, 0), 5.0, "cpu").numpy()
    assert np.array_equal(tile, expected[5:15, 35:45, 0:10])


@pytest.mark.parametrize("mode", ["full", "core"])
def test_render_clips_label_and_fill_to_the_box(mode):
    params = rd.RenderParams(
        v_size=V_SIZE,
        ice_density_g_cm3=0.93,
        band_occupancy=mode,
        band_core_A=6.0,
    )
    d = rd.band_distance(GEOMETRY, SHAPE, (0, 0, 0), V_SIZE, "cpu").abs()
    inside = (d <= 12.0).numpy()
    box = rd.box_mask(BOX, SHAPE, (0, 0, 0), V_SIZE, "cpu").numpy()
    assert inside[
        ~box
    ].any(), "the band must reach the margin for the test to mean anything"

    whole = rd.render_tile(
        [],
        SHAPE,
        params,
        device="cpu",
        label_keys=True,
        bands=[rd.Band(entity=3, d_max_A=12.0, geometry=GEOMETRY)],
    )
    clipped = rd.render_tile(
        [],
        SHAPE,
        params,
        device="cpu",
        label_keys=True,
        bands=[
            rd.Band(entity=3, d_max_A=12.0, geometry=GEOMETRY, label_box_A=BOX)
        ],
    )
    # band mask and label: band AND box, nothing else
    assert np.array_equal(clipped.band_mask.numpy(), inside & box)
    keys = clipped.label_keys.reshape(SHAPE).numpy()
    assert np.all(keys[inside & box] == 3 * 2**32)
    assert np.all(keys[~(inside & box)] == 0)
    # margin: background ice, no override
    ice = whole.ice_level
    den_c, den_w = clipped.density.numpy(), whole.density.numpy()
    margin = inside & ~box
    np.testing.assert_allclose(den_c[margin], ice, atol=1e-6)
    assert (
        np.all(den_w[margin & (whole.band_mask.numpy())] < ice)
        if mode == "full"
        else True
    )
    # inside the box nothing changes
    np.testing.assert_array_equal(den_c[box], den_w[box])
    np.testing.assert_array_equal(
        clipped.occupancy.numpy()[box], whole.occupancy.numpy()[box]
    )
    # a band without the key renders the whole band
    assert np.array_equal(whole.band_mask.numpy(), inside)


def _band_entry(tmp_path, field_shape=(6, 5, 4), spacing=V_SIZE, **extra):
    field = np.zeros(field_shape, dtype=np.float32)
    lio.write_mrc(field, tmp_path / "tomo_001_band_001.mrc", v_size=spacing)
    geometry = lp.field_geometry(V_SIZE, (6, 5, 4), None)
    geometry["field"] = "tomo_001_band_001.mrc"
    return {
        "entity": 1,
        "kind": "lipid",
        "d_max_A": 20.0,
        "geometry": geometry,
        **extra,
    }


def test_load_full_bands_reads_label_box_and_tolerates_its_absence(tmp_path):
    entries = [
        _band_entry(
            tmp_path, label_box_A=[[40.0, 40.0, 40.0], [20.0, 10.0, 0.0]]
        ),
        _band_entry(tmp_path),
    ]
    bands = engine._load_full_bands(entries, tmp_path)
    assert bands[0].label_box_A == ((40.0, 40.0, 40.0), (20.0, 10.0, 0.0))
    assert bands[1].label_box_A is None
    assert tuple(bands[0].field.shape) == (6, 5, 4)
    # listing only (render record): no field, no check
    assert engine._load_full_bands(entries)[0].field is None


def test_load_full_bands_rejects_a_mis_sized_field(tmp_path):
    entry = _band_entry(tmp_path, field_shape=(6, 5, 3))
    with pytest.raises(ValueError, match="tomo_001_band_001.mrc.*shape"):
        engine._load_full_bands([entry], tmp_path)


def test_load_full_bands_rejects_a_mis_spaced_field(tmp_path):
    entry = _band_entry(tmp_path, spacing=5.0)
    with pytest.raises(ValueError, match="tomo_001_band_001.mrc.*voxel size"):
        engine._load_full_bands([entry], tmp_path)
