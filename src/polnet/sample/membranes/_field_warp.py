"""Warp kernels of the GPU mesh distance field.

The kernels :mod:`~polnet.sample.membranes.field_gpu` launches:
:func:`subdivide_kernel` (the sub-triangle centroids),
:func:`occupancy_kernel` and :func:`dilate_kernel` (the near mask) and
:func:`distance_kernel` (the signed distance of a box of nodes).

Everything here is float64 and the module is compiled **without
floating-point contraction** (``fuse_fp = False``: no fused
multiply-adds), so the node coordinates, the midpoint subdivision and
the squared distances round exactly as numpy and scipy's ``cKDTree``
round them on the CPU, and the field is the CPU field bit for bit
(pinned by ``tests/unit/test_field_gpu.py`` and measured on 43 M and
166 M nodes). The kernels of
:mod:`~polnet.sample.membranes._packing_warp` keep Warp's default
contraction, hence the two modules. Importing this one imports Warp:
only ``field_gpu`` does, once the backend is found available.
"""

from __future__ import annotations

import warp as wp

wp.set_module_options({"fuse_fp": False})


@wp.kernel
def subdivide_kernel(
    points: wp.array(dtype=wp.vec3d),
    triangles: wp.array2d(dtype=int),
    level: wp.array(dtype=int),
    offset: wp.array(dtype=wp.int64),
    n_triangles: int,
    base: wp.int64,
    out: wp.array(dtype=wp.vec3d),
):
    """Compute centroid ``base + tid`` of the midpoint subdivision.

    The subdivision of ``field._subdivided_centroids``, one thread each.

    Triangle ``t`` owns the centroids ``offset[t] <= m < offset[t + 1]``
    (``4 ** level[t]`` of them; found by bisection). The ``level[t]`` base-4
    digits of ``m - offset[t]`` pick, split by split, the child the
    centroid belongs to -- ``(a, ab, ca)``, ``(ab, b, bc)``, ``(ca, bc, c)``,
    ``(ab, bc, ca)`` in the CPU's order, least significant digit first --
    and the centroid is the mean of the final vertices, the same operations
    in the same order as the numpy recursion.
    """
    m = base + wp.int64(wp.tid())
    lo = int(0)
    hi = n_triangles - 1
    while lo < hi:
        mid = (lo + hi + 1) / 2
        if offset[mid] <= m:
            lo = mid
        else:
            hi = mid - 1
    t = lo
    k = m - offset[t]
    a = points[triangles[t, 0]]
    b = points[triangles[t, 1]]
    c = points[triangles[t, 2]]
    for _ in range(level[t]):
        child = int(k & wp.int64(3))
        k = k >> wp.int64(2)
        ab = wp.float64(0.5) * (a + b)
        bc = wp.float64(0.5) * (b + c)
        ca = wp.float64(0.5) * (c + a)
        if child == 0:
            b = ab
            c = ca
        elif child == 1:
            a = ab
            c = bc
        elif child == 2:
            a = ca
            b = bc
        else:
            a = ab
            b = bc
            c = ca
    out[wp.tid()] = (a + b + c) / wp.float64(3.0)


@wp.kernel
def occupancy_kernel(
    centroids: wp.array(dtype=wp.vec3d),
    origin: wp.vec3d,
    inv_cell: wp.float64,
    occupied: wp.array3d(dtype=wp.uint8),
):
    """Mark the coarse cell of every centroid (every writer writes 1).

    The cell is ``floor((c - origin) / cell)``.
    """
    m = wp.tid()
    p = centroids[m] - origin
    i = wp.clamp(int(wp.floor(p[0] * inv_cell)), 0, occupied.shape[2] - 1)
    j = wp.clamp(int(wp.floor(p[1] * inv_cell)), 0, occupied.shape[1] - 1)
    k = wp.clamp(int(wp.floor(p[2] * inv_cell)), 0, occupied.shape[0] - 1)
    occupied[k, j, i] = wp.uint8(1)


@wp.kernel
def dilate_kernel(
    src: wp.array3d(dtype=wp.uint8),
    radius: int,
    axis: int,
    dst: wp.array3d(dtype=wp.uint8),
):
    """Run one separable pass of a Chebyshev dilation by ``radius`` cells.

    Along ``axis`` (2 = x, 1 = y, 0 = z); three passes make the dilation.
    """
    k, j, i = wp.tid()
    hit = int(0)
    for s in range(-radius, radius + 1):
        ii = i
        jj = j
        kk = k
        if axis == 2:
            ii = i + s
        elif axis == 1:
            jj = j + s
        else:
            kk = k + s
        if (
            ii >= 0
            and ii < src.shape[2]
            and jj >= 0
            and jj < src.shape[1]
            and kk >= 0
            and kk < src.shape[0]
        ):
            if src[kk, jj, ii] != wp.uint8(0):
                hit = 1
    dst[k, j, i] = wp.uint8(hit)


@wp.kernel
def distance_kernel(
    grid: wp.uint64,
    centroids: wp.array(dtype=wp.vec3d),
    origin: wp.vec3d,
    spacing: wp.float64,
    i0: int,
    j0: int,
    k0: int,
    ni: int,
    nj: int,
    near: wp.array3d(dtype=wp.uint8),
    cells_per_coarse: int,
    bound: wp.float64,
    negative: wp.array(dtype=wp.uint8),
    out: wp.array(dtype=wp.float64),
):
    """Compute the signed distance of one node of a box of the grid.

    Node ``(i0 + ii, j0 + jj, k0 + kk)``, one thread per node.

    ``min(nearest centroid distance, bound)`` with the sign of
    ``negative`` (``shape < 0``), as ``mesh_signed_distance_field`` computes
    it: ``bound`` straight away when the node's coarse cell is not in the
    dilated occupancy mask, else the exact minimum over the hash grid's
    candidates within the cube of half-side ``bound``. The box is ``ni x
    nj`` nodes per z-plane from ``(i0, j0, k0)``: a whole z-slab of the
    grid for the global field, a block's crop for the tiling.

    The search is exact: the hash grid query is a broad phase by cells
    (every centroid of the cells overlapping that cube, a superset of
    the ball), the smallest squared distance over them is kept in
    float64, and a minimum ``<= bound`` is the true nearest because
    every centroid within ``bound`` was visited. With ``k = ceil(bound
    / cell)`` cells of dilation, a node and a centroid in coarse cells
    ``k + 1`` or more apart along some axis are more than ``k * cell >=
    bound`` apart, so the CPU saturates the nodes outside the mask too.
    """
    tid = wp.tid()
    kk = tid / (nj * ni)
    rem = tid - kk * (nj * ni)
    jj = rem / ni
    ii = rem - jj * ni
    i = i0 + ii
    j = j0 + jj
    k = k0 + kk
    p = wp.vec3d(
        origin[0] + spacing * wp.float64(i),
        origin[1] + spacing * wp.float64(j),
        origin[2] + spacing * wp.float64(k),
    )
    result = bound
    if near[
        k / cells_per_coarse, j / cells_per_coarse, i / cells_per_coarse
    ] != wp.uint8(0):
        best = wp.float64(0.0)
        found = int(0)
        for m in wp.hash_grid_query(grid, p, bound):
            d = p - centroids[m]
            r2 = d[0] * d[0] + d[1] * d[1] + d[2] * d[2]
            if found == 0 or r2 < best:
                best = r2
                found = 1
        if found != 0:
            result = wp.min(wp.sqrt(best), bound)
    if negative[tid] != wp.uint8(0):
        result = -result
    out[tid] = result
