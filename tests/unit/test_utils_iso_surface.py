"""Unit tests for :func:`polnet.utils.utils.iso_surface`."""

import numpy as np
import pytest

from polnet.utils.utils import iso_surface


def _ball(n=24, radius=7.0):
    """Return a solid ball of ones, clear of the edges of an n^3 volume."""
    axis = np.arange(n) - (n - 1) / 2.0
    x, y, z = np.meshgrid(axis, axis, axis, indexing="ij")
    return (x * x + y * y + z * z <= radius * radius).astype(np.float32)


def _n_boundary_edges(poly):
    """Count the triangle edges of ``poly`` used by a single triangle."""
    edges = {}
    for i in range(poly.GetNumberOfCells()):
        ids = poly.GetCell(i).GetPointIds()
        tri = [ids.GetId(j) for j in range(3)]
        for a, b in ((0, 1), (1, 2), (2, 0)):
            key = (min(tri[a], tri[b]), max(tri[a], tri[b]))
            edges[key] = edges.get(key, 0) + 1
    return sum(1 for count in edges.values() if count == 1)


class TestIsoSurfaceClosed:
    def test_default_is_the_marching_cubes_surface(self):
        surf = iso_surface(_ball(), 0.5)
        assert surf.GetNumberOfCells() > 0
        # A ball clear of the volume's edges comes out watertight.
        assert _n_boundary_edges(surf) == 0

    def test_closed_false_is_the_default(self):
        default = iso_surface(_ball(), 0.5)
        explicit = iso_surface(_ball(), 0.5, closed=False)
        assert explicit.GetNumberOfPoints() == default.GetNumberOfPoints()
        assert explicit.GetNumberOfCells() == default.GetNumberOfCells()

    def test_closed_true_is_not_implemented(self):
        with pytest.raises(NotImplementedError, match="closed=True"):
            iso_surface(_ball(), 0.5, closed=True)
