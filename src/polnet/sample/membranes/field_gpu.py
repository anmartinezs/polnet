"""GPU backend of the mesh signed distance field, on NVIDIA Warp.

:func:`mesh_signed_distance_field_gpu` returns the field of
:func:`~polnet.sample.membranes.field.mesh_signed_distance_field` bit
for bit: the mesh is the CPU's (VTK's flying edges), and the midpoint
subdivision, the near mask and the exact nearest-centroid search over a
float64 ``wp.HashGrid`` run on the device with the CPU's roundings
(:mod:`~polnet.sample.membranes._field_warp`). The field is built by
slabs (:func:`~polnet.sample.membranes.tiling.distance_field_by_slabs`),
each within a device-memory budget. Also here: ``_FieldEngine``
(the device state of one slab), :func:`engine_device_bytes` (its memory
bound) and the availability probe re-exported from the packing's GPU
backend (:func:`unavailable_reason`, ``DEVICE``).

:func:`~polnet.sample.membranes.lipids.build_distance_field` calls it
when the field backend resolves to ``gpu`` and runs the CPU route when
the probe or the device fails. Nothing of this module is imported
unless the GPU backend is asked for, and the kernels only once it is available.

All lengths are in A.
"""

from __future__ import annotations

import math
from collections.abc import Sequence
from typing import TYPE_CHECKING

import numpy as np

from .field import (
    COARSE_CELLS,
    DEFAULT_MESH_BOUND_A,
    DEFAULT_MESH_EDGE_A,
    ScalarField,
)
from .packing_gpu import (  # noqa: F401  (re-exported: the same probe)
    DEVICE,
    _init_quietly,
    unavailable_reason,
)

if TYPE_CHECKING:  # annotations only: Warp is imported lazily
    from types import ModuleType

    import warp

#: Hash-grid cells per ``bound``. The query visits the cells overlapping the
#: cube of half-side ``bound`` around a node, ``(2 bound / cell + 1)^3`` of
#: them. Measured at 60 M centroids with the 60 A bound on the 10 A grid: a
#: 10 A cell (13^3 cells per query) beats 20 A (7^3, 5-10 % slower: more
#: foreign candidates) and 5 A (25^3, three times slower: more empty cells
#: probed); the cell never drops below one grid spacing.
CELLS_PER_BOUND = 6

#: Bounds of the hash-grid table size per axis, ``(2 n)^(1/3)`` for ``n``
#: centroids. Measured at 60 M centroids (350^3): 512^3 queries 18 % faster
#: than 256^3 (fewer cells share a hash slot, so fewer foreign candidates
#: per query), 128^3 three times slower; the table costs 8 B per cell.
_GRID_MIN, _GRID_MAX = 256, 768

#: Nodes per launch of the distance kernel (one float64 slab on the device).
_NODE_CHUNK = 32_000_000

#: Centroids per launch of the subdivision kernel (``wp.tid()`` is 32-bit).
_CENTROID_CHUNK = 1 << 30

#: Device memory Warp takes for itself beside an engine's arrays (the radix
#: sort's temporary storage, the grid's descriptor), in bytes: the memory-pool
#: high-water mark exceeded the arrays by 1 MB at 60 M centroids.
_SCRATCH_BYTES = 64 << 20


def _grid_dims(n_centroids: int) -> int:
    """Hash-grid table size per axis for ``n_centroids`` (module constants)."""
    return int(
        min(
            _GRID_MAX,
            max(
                _GRID_MIN,
                round((2.0 * max(int(n_centroids), 1)) ** (1.0 / 3.0)),
            ),
        )
    )


def engine_device_bytes(
    n_centroids: int, n_triangles: int, shape: Sequence[int]
) -> int:
    """Upper bound of the device memory a ``_FieldEngine`` takes.

    Checked against the high-water mark of Warp's memory pool on an RTX 5090
    (bound / measured): 3.92 / 3.86 GiB at 60 M centroids, 3.83 / 3.67 GiB
    for the largest of nine slabs of the tomogram-scale field (57 M) and
    22.83 / 22.74 GiB for that field whole (425 M).

    Args:
        n_centroids (int): The centroids the engine holds.
        n_triangles (int): The triangles they come from.
        shape (Sequence[int]): ``(nz, ny, nx)`` of the whole grid.

    Returns:
        int: The bound, in bytes.
    """
    n = max(int(n_centroids), 0)
    n_z, n_y, n_x = (int(m) for m in shape)
    coarse = math.prod((m - 1) // COARSE_CELLS + 1 for m in (n_z, n_y, n_x))
    launch = min(_NODE_CHUNK, n_z * n_y * n_x)
    # the mesh's upload: 24 B per triangle and, bounded, three vertices of
    # 24 B each; freed before the grid is built
    upload = 24 * 4 * max(int(n_triangles), 0)
    # the hash grid over the centroids: 24 B per point (Warp keeps two int32
    # arrays of 1.5 points, doubled for its radix sort) and 8 B per cell of
    # its table; the two uint8 coarse masks of the whole grid; the float64
    # launch buffer and one launch's uint8 signs
    grid = 24 * n + 8 * _grid_dims(n) ** 3 + 2 * coarse + 9 * launch
    # plus the centroids (24 B each, vec3d) and Warp's own scratch
    return 24 * n + max(upload, grid) + _SCRATCH_BYTES


def _warp() -> tuple[ModuleType, ModuleType]:
    """Return the initialised ``warp`` module and the field kernels.

    Both are imported lazily.
    """
    import warp as wp  # pylint: disable=import-outside-toplevel

    _init_quietly(wp)
    # pylint: disable-next=import-outside-toplevel
    from . import _field_warp as kernels

    return wp, kernels


def _subdivision_levels(
    points: np.ndarray, triangles: np.ndarray, edge_a: float
) -> np.ndarray:
    """Return the midpoint-subdivision level of each triangle.

    The formula of ``field._subdivided_centroids``.

    ``L = ceil(log2(longest edge / edge_a))``, zero when the longest edge is
    already ``edge_a`` or less (and for degenerate triangles).
    """
    tri = points[triangles]
    edges = np.stack(
        (
            np.linalg.norm(tri[:, 1] - tri[:, 0], axis=1),
            np.linalg.norm(tri[:, 2] - tri[:, 1], axis=1),
            np.linalg.norm(tri[:, 0] - tri[:, 2], axis=1),
        ),
        axis=1,
    ).max(axis=1)
    with np.errstate(divide="ignore"):
        levels = np.ceil(np.log2(edges / float(edge_a)))
    levels = np.where(np.isfinite(levels), levels, 0.0)
    return np.clip(levels, 0, None).astype(np.int64)


class _FieldEngine:
    """One shape field's centroids, hash grid and near mask on the device."""

    def __init__(
        self,
        wp: ModuleType,
        kernels: ModuleType,
        device: warp.Device,
        points: np.ndarray,
        triangles: np.ndarray,
        edge_a: float,
        origin: np.ndarray,
        spacing: float,
        shape: tuple[int, int, int],
        bound_a: float,
    ) -> None:
        self.wp, self.kernels, self.device = wp, kernels, device
        self.origin = wp.vec3d(
            float(origin[0]), float(origin[1]), float(origin[2])
        )
        self.spacing, self.bound = float(spacing), float(bound_a)
        self.n_z, self.n_y, self.n_x = (int(n) for n in shape)
        # --- the sub-triangle centroids, one thread each ---
        levels = _subdivision_levels(points, triangles, edge_a)
        counts = 4**levels
        offsets = np.concatenate(([0], np.cumsum(counts, dtype=np.int64)))
        self.n_centroids = int(offsets[-1])
        self.n_triangles = int(len(triangles))
        d_points = wp.array(
            np.ascontiguousarray(points, dtype=np.float64),
            dtype=wp.vec3d,
            device=device,
        )
        d_triangles = wp.array(
            np.ascontiguousarray(triangles, dtype=np.int32),
            dtype=int,
            device=device,
        )
        d_levels = wp.array(levels.astype(np.int32), dtype=int, device=device)
        d_offsets = wp.array(offsets[:-1], dtype=wp.int64, device=device)
        self.centroids = wp.empty(
            self.n_centroids, dtype=wp.vec3d, device=device
        )
        for base in range(0, self.n_centroids, _CENTROID_CHUNK):
            n = min(_CENTROID_CHUNK, self.n_centroids - base)
            wp.launch(
                kernels.subdivide_kernel,
                dim=n,
                inputs=[
                    d_points,
                    d_triangles,
                    d_levels,
                    d_offsets,
                    self.n_triangles,
                    wp.int64(base),
                    self.centroids[base : base + n],
                ],
                device=device,
            )
        del d_points, d_triangles, d_levels, d_offsets
        # --- the hash grid over them ---
        self.grid_dim = _grid_dims(self.n_centroids)
        self.grid = wp.HashGrid(
            self.grid_dim,
            self.grid_dim,
            self.grid_dim,
            device=device,
            dtype=wp.float64,
        )
        self.grid.build(
            self.centroids, max(self.spacing, self.bound / CELLS_PER_BOUND)
        )
        # --- the coarse occupancy, dilated by ceil(bound / coarse cell) cells
        # (Chebyshev, separable) ---
        self.cells_per_coarse = int(COARSE_CELLS)
        coarse = self.cells_per_coarse * self.spacing
        dims = tuple(
            (n - 1) // self.cells_per_coarse + 1
            for n in (self.n_z, self.n_y, self.n_x)
        )
        occupied = wp.zeros(dims, dtype=wp.uint8, device=device)
        scratch = wp.zeros(dims, dtype=wp.uint8, device=device)
        for base in range(0, self.n_centroids, _CENTROID_CHUNK):
            n = min(_CENTROID_CHUNK, self.n_centroids - base)
            wp.launch(
                kernels.occupancy_kernel,
                dim=n,
                inputs=[
                    self.centroids[base : base + n],
                    self.origin,
                    wp.float64(1.0 / coarse),
                    occupied,
                ],
                device=device,
            )
        radius = int(math.ceil(self.bound / coarse))
        wp.launch(
            kernels.dilate_kernel,
            dim=dims,
            inputs=[occupied, radius, 2, scratch],
            device=device,
        )
        wp.launch(
            kernels.dilate_kernel,
            dim=dims,
            inputs=[scratch, radius, 1, occupied],
            device=device,
        )
        wp.launch(
            kernels.dilate_kernel,
            dim=dims,
            inputs=[occupied, radius, 0, scratch],
            device=device,
        )
        self.near = scratch
        del occupied
        self.out = wp.empty(
            min(_NODE_CHUNK, self.n_z * self.n_y * self.n_x),
            dtype=wp.float64,
            device=device,
        )
        wp.synchronize_device(device)

    def box_distances(
        self, lo: np.ndarray, hi: np.ndarray, negative: np.ndarray
    ) -> np.ndarray:
        """Return the ``(nk, nj, ni)`` signed distances of one box of the grid.

        The box is ``lo <= (i, j, k) < hi``; ``negative`` holds its
        ``shape < 0`` flags.

        The nodes take the global grid's coordinates (``origin + spacing *
        i``), so a box reads what the whole field reads at its nodes; the
        box must fit :attr:`out` (one launch: at most ``_NODE_CHUNK`` nodes).
        """
        wp, kernels = self.wp, self.kernels
        i_0, j_0, k_0 = (int(v) for v in lo)
        n_i, n_j, n_k = (int(hi[a] - lo[a]) for a in range(3))
        n = n_k * n_j * n_i
        if n > len(self.out):
            raise ValueError(
                f"a box of {n} nodes exceeds the launch buffer of "
                f"{len(self.out)}"
            )
        d_negative = wp.array(
            np.ascontiguousarray(negative, dtype=np.uint8).ravel(),
            dtype=wp.uint8,
            device=self.device,
        )
        wp.launch(
            kernels.distance_kernel,
            dim=n,
            inputs=[
                self.grid.id,
                self.centroids,
                self.origin,
                wp.float64(self.spacing),
                i_0,
                j_0,
                k_0,
                n_i,
                n_j,
                self.near,
                self.cells_per_coarse,
                wp.float64(self.bound),
                d_negative,
                self.out[:n],
            ],
            device=self.device,
        )
        return self.out[:n].numpy().reshape(n_k, n_j, n_i)


def mesh_signed_distance_field_gpu(
    shape: ScalarField,
    *,
    edge_a: float = DEFAULT_MESH_EDGE_A,
    bound_a: float = DEFAULT_MESH_BOUND_A,
    device: str = DEVICE,
    budget_bytes: int | None = None,
) -> ScalarField:
    """Return the mesh signed distance field on the GPU, bit for bit the CPU's.

    Same arguments, returns and errors as
    :func:`~polnet.sample.membranes.field.mesh_signed_distance_field`. The
    mesh is contoured on the CPU (0.3 s at 350^3 nodes); on the device, the
    84-94 % of nodes farther than ``bound_a`` from the surface are settled
    by a coarse occupancy mask without a query, the others by an exact
    search in float64. The field is built by slabs
    (:func:`~polnet.sample.membranes.tiling.distance_field_by_slabs`), no
    slab's engine exceeding ``budget_bytes`` of device memory when the
    surface allows it, and assembled on the host. The caller is expected to
    have checked :func:`unavailable_reason`; a device failure propagates as
    an exception for the caller to fall back on.

    Measured on an RTX 5090 with one engine for the whole grid: 4.3 s at
    350^3 nodes (60 M centroids, 4.0 GB of device memory) against 72 s on
    the CPU route, and 12.6 s at 550^3 (160 M, 10.5 GB) against 197 s, with
    host peaks of 2.4 and 7.0 GiB against 10.4 and 26.6 GiB. A
    tomogram-scale field (1000 x 1000 x 500 nodes, 425 M centroids) would
    take 22.7 GiB in one engine (:func:`engine_device_bytes`); by slabs it
    takes nine of them, 42 s and at most 3.7 GiB of Warp's pool.

    Args:
        shape (ScalarField): The shape field, on the grid the distance is
            wanted on.
        edge_a (float): Target longest edge of a sub-triangle, in A.
        bound_a (float): Saturation distance, in A.
        device (str): The CUDA device.
        budget_bytes (int | None): Device memory a slab may take;
            :data:`~polnet.sample.membranes.tiling.DEFAULT_FIELD_SLAB_BYTES`
            when ``None``.

    Returns:
        ScalarField: Signed distances in A, float64, on the same grid
        as ``shape``.

    Raises:
        ValueError: If ``edge_a`` or ``bound_a`` is not strictly positive,
            or if ``shape`` has no zero level set on its grid.
    """
    # pylint: disable-next=import-outside-toplevel
    from .tiling import distance_field_by_slabs

    field, _ = distance_field_by_slabs(
        shape,
        edge_a=edge_a,
        bound_a=bound_a,
        budget_bytes=budget_bytes,
        backend="gpu",
        device=device,
    )
    return field


__all__ = [
    "DEVICE",
    "engine_device_bytes",
    "mesh_signed_distance_field_gpu",
    "unavailable_reason",
]
