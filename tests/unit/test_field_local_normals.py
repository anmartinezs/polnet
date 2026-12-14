"""``field.gradient_normals_local``: the normals without the volume gradient.

They are the normals of ``gradient_normals_at``, bit for bit.
"""

import numpy as np
import pytest

from polnet.sample.membranes.field import (
    ScalarField,
    _stencil_corner_gradients,
    gradient_normals_at,
    gradient_normals_local,
    marching_cubes,
)


def _bits(a: np.ndarray) -> np.ndarray:
    return np.ascontiguousarray(a, dtype=np.float64).view(np.uint64)


def _random_field(shape, spacing, seed, dtype=np.float32) -> ScalarField:
    rng = np.random.default_rng(seed)
    return ScalarField(
        values=rng.standard_normal(shape).astype(dtype),
        origin=rng.uniform(-50.0, 50.0, size=3),
        spacing=spacing,
    )


def _points_everywhere(field: ScalarField, n: int, seed: int) -> np.ndarray:
    """Draw random points over the box, some on the faces and some outside.

    A share of them lie on the faces; those outside test the clamped corners.
    """
    rng = np.random.default_rng(seed)
    n_z, n_y, n_x = field.values.shape
    hi = np.asarray(field.origin) + field.spacing * (
        np.array([n_x, n_y, n_z]) - 1
    )
    pts = rng.uniform(field.origin, hi, size=(n, 3))
    pts[: n // 8, 0] = field.origin[0]
    pts[n // 8 : n // 4, 1] = hi[1]
    pts[n // 4 : 3 * n // 8, 2] = field.origin[2]
    pts[3 * n // 8 : n // 2, 2] = hi[2]
    pts[n // 2 : n // 2 + n // 16] -= 2.5 * field.spacing  # below node 0
    pts[n // 2 + n // 16 : n // 2 + n // 8] += (
        2.5 * field.spacing
    )  # beyond the last node
    return pts


def _stencil_at_nodes(field: ScalarField, k, j, i) -> np.ndarray:
    """``_stencil_corner_gradients`` read at the nodes themselves.

    Both corners of every axis on the node ``(k, j, i)``, so the first
    corner gradient is the node's own: ``(P, 3)`` as ``(gx, gy, gz)``.
    """
    corners = ((i, i, None), (j, j, None), (k, k, None))
    return _stencil_corner_gradients(
        field.values, float(field.spacing), corners
    )[0]


@pytest.mark.parametrize("shape", [(3, 3, 3), (7, 9, 11), (12, 5, 4)])
@pytest.mark.parametrize("dtype", [np.float32, np.float64])
def test_the_stencil_is_the_cached_gradient_at_every_node(shape, dtype):
    field = _random_field(shape, 3.5, seed=1, dtype=dtype)
    K, J, I = np.meshgrid(*(np.arange(n) for n in shape), indexing="ij")
    local = _stencil_at_nodes(field, K.ravel(), J.ravel(), I.ravel())
    assert np.array_equal(
        _bits(local), _bits(field.grid_gradient.reshape(-1, 3))
    )


def test_the_stencil_refuses_an_axis_numpy_refuses():
    field = _random_field((2, 5, 5), 1.0, seed=2)
    zero = np.zeros(1, int)
    with pytest.raises(ValueError):
        _stencil_at_nodes(field, zero, zero, zero)
    with pytest.raises(ValueError):
        field.grid_gradient  # numpy.gradient, edge_order=2


@pytest.mark.parametrize("shape", [(3, 4, 5), (9, 7, 11), (40, 6, 13)])
@pytest.mark.parametrize("rows", [1, 2, 3, 8, 100])
def test_slab_route_matches_the_cached_gradient_bit_for_bit(shape, rows):
    field = _random_field(shape, 2.0, seed=3)
    pts = _points_everywhere(field, 4096, seed=4)
    # 4096 * 128 >= nodes for these grids: the many-points (slab) route
    assert 4096 * 128 >= field.values.size
    local = gradient_normals_local(field, pts, rows=rows)
    assert np.array_equal(_bits(local), _bits(gradient_normals_at(field, pts)))


def test_node_route_matches_the_cached_gradient_bit_for_bit():
    field = _random_field((30, 31, 32), 4.0, seed=5)
    pts = _points_everywhere(field, 64, seed=6)
    assert 64 * 128 < field.values.size  # the few-points (node) route
    local = gradient_normals_local(field, pts)
    assert np.array_equal(_bits(local), _bits(gradient_normals_at(field, pts)))


def test_local_normals_leave_the_cache_alone():
    field = _random_field((9, 9, 9), 1.0, seed=7)
    gradient_normals_local(field, _points_everywhere(field, 2000, seed=8))
    gradient_normals_local(field, _points_everywhere(field, 3, seed=9))
    assert "grid_gradient" not in field.__dict__


def test_mesh_normals_of_a_sphere_field_are_the_cached_ones():
    n, v = 24, 10.0
    x = v * np.arange(n)
    zz, yy, xx = np.meshgrid(x, x, x, indexing="ij")
    c = 0.5 * v * (n - 1)
    d = np.sqrt((xx - c) ** 2 + (yy - c) ** 2 + (zz - c) ** 2) - 0.35 * v * n
    field = ScalarField(
        values=d.astype(np.float32), origin=np.zeros(3), spacing=v
    )
    points, _ = marching_cubes(field, 0.0)
    assert len(points) > 1000
    local = gradient_normals_local(field, points)
    assert np.array_equal(
        _bits(local), _bits(gradient_normals_at(field, points))
    )
    radial = (points - c) / np.linalg.norm(points - c, axis=1, keepdims=True)
    assert np.mean(np.sum(local * radial, axis=1)) > 0.99
