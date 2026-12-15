"""Unit tests for ``polnet.render.writer``."""

import mrcfile
import numpy as np
import pytest

from polnet.render import writer as rw
from polnet.utils import lio

BOX_SHAPE_XYZ = (8, 6, 4)
ORIGIN_XYZ = (2, 1, 1)
TILE_SHAPE_XYZ = (3, 2, 2)


@pytest.mark.parametrize("mrc_mode,dtype", [(2, np.float32), (6, np.uint16)])
def test_round_trip_through_lio(tmp_path, mrc_mode, dtype):
    path = tmp_path / f"box_mode{mrc_mode}.mrc"
    rw.create(path, BOX_SHAPE_XYZ, mrc_mode)

    rng = np.random.default_rng(0)
    if dtype is np.uint16:
        tile = rng.integers(1, 100, size=TILE_SHAPE_XYZ).astype(dtype)
    else:
        tile = rng.random(TILE_SHAPE_XYZ).astype(dtype)

    rw.write_tile(path, ORIGIN_XYZ, tile)
    rw.finalize(path, v_size=4.0, label="polnet render: test")

    loaded = lio.load_mrc(path)
    assert loaded.shape == BOX_SHAPE_XYZ

    x0, y0, z0 = ORIGIN_XYZ
    nx, ny, nz = TILE_SHAPE_XYZ
    region = loaded[x0 : x0 + nx, y0 : y0 + ny, z0 : z0 + nz]
    np.testing.assert_array_equal(region, tile)

    # Untouched voxels stay at the fill value.
    assert loaded[0, 0, 0] == 0

    v_size = lio.read_mrc_v_size(path)
    assert v_size == (4.0, 4.0, 4.0)

    with mrcfile.open(path, permissive=True) as mrc:
        labels = [
            label.decode() if isinstance(label, bytes) else label
            for label in mrc.get_labels()
        ]
    assert any("polnet render: test" in label for label in labels)
