"""Unit tests for merge_polys, the array-preserving vtkPolyData merge."""

import numpy as np
import pytest
import vtk
from vtk.util.numpy_support import vtk_to_numpy

from polnet.utils.poly import MERGE_FILL_INT, merge_polys

# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------


def _poly_with_points(coords):
    """Build a vtkPolyData with one vertex per coordinate, no arrays."""
    poly = vtk.vtkPolyData()
    points = vtk.vtkPoints()
    verts = vtk.vtkCellArray()
    for c in coords:
        pid = points.InsertNextPoint(*c)
        verts.InsertNextCell(1)
        verts.InsertCellPoint(pid)
    poly.SetPoints(points)
    poly.SetVerts(verts)
    return poly


def _int_array(name, values):
    arr = vtk.vtkIntArray()
    arr.SetName(name)
    for v in values:
        arr.InsertNextValue(int(v))
    return arr


def _float_array(name, values):
    arr = vtk.vtkFloatArray()
    arr.SetName(name)
    for v in values:
        arr.InsertNextValue(float(v))
    return arr


# ---------------------------------------------------------------------------
# Point-data array only on one side
# ---------------------------------------------------------------------------


class TestPointArrayOnOneSide:
    def test_only_on_poly_1_survives_padded_on_poly_2(self):
        poly_1 = _poly_with_points([(0, 0, 0), (1, 1, 1)])
        poly_1.GetPointData().AddArray(_int_array("act_end", [1, 2]))
        poly_2 = _poly_with_points([(2, 2, 2)])

        out = merge_polys(poly_1, poly_2)

        arr = out.GetPointData().GetArray("act_end")
        assert arr is not None
        vals = vtk_to_numpy(arr)
        assert list(vals) == [1, 2, MERGE_FILL_INT]

    def test_only_on_poly_2_survives_padded_on_poly_1(self):
        poly_1 = _poly_with_points([(0, 0, 0)])
        poly_2 = _poly_with_points([(1, 1, 1), (2, 2, 2)])
        poly_2.GetPointData().AddArray(_int_array("act_end", [1, 2]))

        out = merge_polys(poly_1, poly_2)

        arr = out.GetPointData().GetArray("act_end")
        assert arr is not None
        vals = vtk_to_numpy(arr)
        assert list(vals) == [MERGE_FILL_INT, 1, 2]


# ---------------------------------------------------------------------------
# Cell-data array only on one side
# ---------------------------------------------------------------------------


class TestCellArrayOnOneSide:
    def test_only_on_poly_1_survives_padded_on_poly_2(self):
        poly_1 = _poly_with_points([(0, 0, 0), (1, 1, 1)])
        poly_1.GetCellData().AddArray(_int_array("net_type", [1, 1]))
        poly_2 = _poly_with_points([(2, 2, 2)])

        out = merge_polys(poly_1, poly_2)

        arr = out.GetCellData().GetArray("net_type")
        assert arr is not None
        vals = vtk_to_numpy(arr)
        assert list(vals) == [1, 1, MERGE_FILL_INT]

    def test_only_on_poly_2_survives_padded_on_poly_1(self):
        poly_1 = _poly_with_points([(0, 0, 0)])
        poly_2 = _poly_with_points([(1, 1, 1), (2, 2, 2)])
        poly_2.GetCellData().AddArray(_int_array("net_type", [2, 2]))

        out = merge_polys(poly_1, poly_2)

        arr = out.GetCellData().GetArray("net_type")
        assert arr is not None
        vals = vtk_to_numpy(arr)
        assert list(vals) == [MERGE_FILL_INT, 2, 2]


# ---------------------------------------------------------------------------
# Float padding
# ---------------------------------------------------------------------------


class TestFloatArrayPaddedWithNaN:
    def test_float_array_padded_with_nan(self):
        poly_1 = _poly_with_points([(0, 0, 0)])
        poly_1.GetPointData().AddArray(_float_array("score", [3.5]))
        poly_2 = _poly_with_points([(1, 1, 1)])

        out = merge_polys(poly_1, poly_2)

        arr = out.GetPointData().GetArray("score")
        vals = vtk_to_numpy(arr)
        assert vals[0] == pytest.approx(3.5)
        assert np.isnan(vals[1])


# ---------------------------------------------------------------------------
# Same name / same type on both sides
# ---------------------------------------------------------------------------


class TestArraysOnBothSides:
    def test_same_name_same_type_concatenates_unchanged(self):
        poly_1 = _poly_with_points([(0, 0, 0), (1, 1, 1)])
        poly_1.GetPointData().AddArray(_int_array("act_end", [2, 0]))
        poly_2 = _poly_with_points([(2, 2, 2)])
        poly_2.GetPointData().AddArray(_int_array("act_end", [1]))

        out = merge_polys(poly_1, poly_2)

        arr = out.GetPointData().GetArray("act_end")
        vals = vtk_to_numpy(arr)
        assert list(vals) == [2, 0, 1]

    def test_same_name_different_type_dropped_and_warns(self, caplog):
        poly_1 = _poly_with_points([(0, 0, 0)])
        poly_1.GetPointData().AddArray(_int_array("bar", [1]))
        poly_2 = _poly_with_points([(1, 1, 1)])
        poly_2.GetPointData().AddArray(_float_array("bar", [2.0]))

        with caplog.at_level("WARNING", logger="polnet"):
            out = merge_polys(poly_1, poly_2)

        assert out.GetPointData().GetArray("bar") is None
        assert any("bar" in rec.message for rec in caplog.records)


# ---------------------------------------------------------------------------
# No mutation of caller inputs
# ---------------------------------------------------------------------------


class TestInputsNotMutated:
    def test_poly_2_gains_no_new_array(self):
        poly_1 = _poly_with_points([(0, 0, 0)])
        poly_1.GetPointData().AddArray(_int_array("act_end", [1]))
        poly_2 = _poly_with_points([(1, 1, 1)])

        merge_polys(poly_1, poly_2)

        assert poly_2.GetPointData().GetNumberOfArrays() == 0
        assert poly_1.GetPointData().GetNumberOfArrays() == 1


# ---------------------------------------------------------------------------
# One side empty
# ---------------------------------------------------------------------------


class TestOneSideEmpty:
    def test_other_sides_arrays_survive(self):
        poly_1 = _poly_with_points([(0, 0, 0), (1, 1, 1)])
        poly_1.GetPointData().AddArray(_int_array("act_end", [1, 2]))
        poly_2 = vtk.vtkPolyData()  # zero points, zero cells

        out = merge_polys(poly_1, poly_2)

        assert out.GetNumberOfPoints() == 2
        arr = out.GetPointData().GetArray("act_end")
        assert arr is not None
        assert list(vtk_to_numpy(arr)) == [1, 2]


# ---------------------------------------------------------------------------
# Type errors
# ---------------------------------------------------------------------------


class TestTypeErrors:
    def test_non_polydata_first_arg_raises(self):
        with pytest.raises(TypeError):
            merge_polys("not_a_polydata", vtk.vtkPolyData())

    def test_non_polydata_second_arg_raises(self):
        with pytest.raises(TypeError):
            merge_polys(vtk.vtkPolyData(), "not_a_polydata")
