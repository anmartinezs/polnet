"""Memory-mapped MRC writer for tiled output.

The renderer writes one tile at a time into a box-sized MRC file
that is created once (:func:`create`) and finalized once all tiles
are written (:func:`finalize`); :func:`write_tile` stores a single
tile in between. PolNet's internal arrays are ``(x, y, z)``
everywhere, while mrcfile's on-disk axis order is ``(z, y, x)``
(:mod:`polnet.utils.lio` cancels the same swap on load and save), so
every tile is transposed before it is stored.
"""

from collections.abc import Sequence
from typing import TYPE_CHECKING

import mrcfile
import numpy as np

if TYPE_CHECKING:
    import os


def create(
    path: "str | os.PathLike", box_shape_xyz: Sequence[int], mrc_mode: int
) -> None:
    """Create a zero-filled, box-sized MRC file, replacing an existing one.

    Args:
        path (str | os.PathLike): Output file path.
        box_shape_xyz (Sequence[int]): ``(nx, ny, nz)`` of the full render
            box, in voxels; the file's data array is ``(nz, ny, nx)``.
        mrc_mode (int): mrcfile mode (2 = float32, 6 = uint16).
    """
    nx, ny, nz = (int(s) for s in box_shape_xyz)
    with mrcfile.new_mmap(
        str(path),
        shape=(nz, ny, nx),
        mrc_mode=mrc_mode,
        fill=0,
        overwrite=True,
    ):
        pass


def write_tile(
    path: "str | os.PathLike", origin_xyz: Sequence[int], tile_xyz: np.ndarray
) -> None:
    """Store one rendered tile into the box-sized MRC file.

    Args:
        path (str | os.PathLike): A file already created by :func:`create`.
        origin_xyz (Sequence[int]): ``(x0, y0, z0)``, the tile's voxel
            origin in the box.
        tile_xyz (np.ndarray): Array of shape ``(nx, ny, nz)``, the tile's
            own axis order. The engine passes the dtype of the file's mode
            (e.g. ``uint16`` for mode 6); another dtype is cast by
            the assignment.
    """
    x0, y0, z0 = (int(o) for o in origin_xyz)
    nx, ny, nz = tile_xyz.shape
    x1, y1, z1 = x0 + nx, y0 + ny, z0 + nz
    with mrcfile.mmap(str(path), mode="r+") as mrc:
        mrc.data[z0:z1, y0:y1, x0:x1] = tile_xyz.transpose(2, 1, 0)


def finalize(path: "str | os.PathLike", v_size: float, label: str) -> None:
    """Set the header and add a label once every tile is written.

    Sets the voxel size, marks the file as a volume (mrcfile's
    ``set_volume``) and appends ``label`` to the header's labels.

    Args:
        path (str | os.PathLike): A file already created by :func:`create`.
        v_size (float): Isotropic voxel size in A.
        label (str): Free-text label appended to the MRC header (e.g.
            ``"polnet render: unit=V ice=4.526 slab_A=2500 h=fold"``).

    Raises:
        ValueError: If ``label`` is longer than 80 bytes, mrcfile's limit.
    """
    with mrcfile.mmap(str(path), mode="r+") as mrc:
        mrc.voxel_size = (v_size, v_size, v_size)
        mrc.set_volume()
        mrc.add_label(label)
