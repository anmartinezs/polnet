"""The two trilinear interpolants of the band field are one interpolant.

``polnet.sample.membranes.lipids.field_values_at`` (numpy; measures the
placed atoms' envelope, hence ``d_max``) and
``polnet.render.density._interpolate_field`` (torch; cuts the band in
the render) are deliberately kept as two implementations. This test
pins them to each other on the same field, at render voxel centres
(coincident nodes, a finer grid, an offset tile) and at arbitrary
intra-voxel points, to float32 rounding.
"""

import numpy as np
import pytest
import torch

from polnet.render import density as rd
from polnet.sample.membranes import lipids as lp

SPACING = 10.0
SHAPE = (9, 7, 5)  # (nx, ny, nz) nodes


@pytest.fixture(scope="module")
def field_xyz():
    rng = np.random.default_rng(7)
    # a smooth-ish signed field with a random component, float32 like the band
    # .mrc
    x, y, z = np.meshgrid(
        *(np.arange(n) * SPACING for n in SHAPE), indexing="ij"
    )
    values = (
        np.sqrt((x - 40.0) ** 2 + (y - 30.0) ** 2 + (z - 20.0) ** 2) - 25.0
    )
    values += rng.normal(0.0, 1.5, size=SHAPE)
    return values.astype(np.float32)


def _torch_at_grid(field_xyz, shape, origin_voxels, v_size):
    tensor = torch.from_numpy(field_xyz.astype(np.float64))
    return rd._interpolate_field(
        tensor, SPACING, shape, origin_voxels, v_size, "cpu"
    ).numpy()


def _numpy_at_grid(field_xyz, shape, origin_voxels, v_size):
    field = lp.field_from_xyz(field_xyz, SPACING)
    idx = np.stack(
        np.meshgrid(*(np.arange(n) for n in shape), indexing="ij"), -1
    ).reshape(-1, 3)
    pts = (idx + np.asarray(origin_voxels, dtype=np.float64)) * v_size
    return lp.field_values_at(field, pts).reshape(shape)


@pytest.mark.parametrize(
    "shape, origin, v_size",
    [
        (SHAPE, (0, 0, 0), SPACING),  # the nodes themselves
        (
            (17, 13, 9),
            (0, 0, 0),
            SPACING / 2,
        ),  # the 5 A render grid over the 10 A field
        (
            (6, 5, 4),
            (3, -2, 1),
            4.0,
        ),  # an offset tile, non-integer ratio, outside the box
        (
            (12, 12, 12),
            (10, 8, 6),
            2.5,
        ),  # far past the box: clamped to the nearest face
    ],
)
def test_render_voxels_agree(field_xyz, shape, origin, v_size):
    a = _torch_at_grid(field_xyz, shape, origin, v_size)
    b = _numpy_at_grid(field_xyz, shape, origin, v_size)
    np.testing.assert_allclose(a, b, rtol=0.0, atol=1e-5)
    # at coincident nodes both return the node value exactly
    if v_size == SPACING and origin == (0, 0, 0):
        np.testing.assert_array_equal(a, field_xyz.astype(np.float64))
        np.testing.assert_array_equal(b, field_xyz.astype(np.float64))


def test_intra_voxel_points_agree(field_xyz):
    """Arbitrary points: evaluate the torch interpolant one point at a time
    (a 1x1x1 tile with a fractional origin) against the numpy one."""
    rng = np.random.default_rng(11)
    extent = (np.asarray(SHAPE) - 1) * SPACING
    pts = (
        rng.uniform(0.0, 1.0, size=(60, 3)) * (extent + 30.0) - 15.0
    )  # 15 A past the box each side
    numpy_vals = lp.field_values_at(lp.field_from_xyz(field_xyz, SPACING), pts)
    tensor = torch.from_numpy(field_xyz.astype(np.float64))
    v_size = 1.0
    torch_vals = np.array(
        [
            rd._interpolate_field(
                tensor, SPACING, (1, 1, 1), tuple(p / v_size), v_size, "cpu"
            ).item()
            for p in pts
        ]
    )
    np.testing.assert_allclose(torch_vals, numpy_vals, rtol=0.0, atol=1e-5)
    # not all points are nodes: the interpolation is actually exercised
    assert np.abs(numpy_vals - np.round(numpy_vals)).max() > 0.0


def test_band_distance_is_the_numpy_interpolant(field_xyz):
    """``band_distance`` (the render entry point) is the same thing."""
    geometry = {"type": "field", "field": "x.mrc", "spacing_A": SPACING}
    shape, origin, v_size = (10, 9, 8), (1, 2, 3), 5.0
    d = rd.band_distance(
        geometry,
        shape,
        origin,
        v_size,
        "cpu",
        field=torch.from_numpy(field_xyz.astype(np.float64)),
    ).numpy()
    np.testing.assert_allclose(
        d,
        _numpy_at_grid(field_xyz, shape, origin, v_size),
        rtol=0.0,
        atol=1e-5,
    )
