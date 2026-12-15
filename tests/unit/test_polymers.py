"""Unit tests for Monomer primitives."""

import numpy as np
import pytest

from polnet.sample.polymers.monomer import Monomer
from polnet.utils.poly import poly_center_mass

# ---------------------------------------------------------------------------
# Monomer
# ---------------------------------------------------------------------------


class TestMonomerConstruction:
    def test_requires_vtk_polydata(self):
        with pytest.raises(TypeError):
            Monomer("not_a_polydata", diam=10.0)

    def test_requires_positive_diameter(self, minimal_vtk_sphere):
        with pytest.raises(ValueError):
            Monomer(minimal_vtk_sphere, diam=0.0)

    def test_requires_positive_diameter_negative(self, minimal_vtk_sphere):
        with pytest.raises(ValueError):
            Monomer(minimal_vtk_sphere, diam=-5.0)

    def test_trans_list_initially_empty(self, minimal_vtk_sphere):
        m = Monomer(minimal_vtk_sphere, diam=10.0)
        assert m.trans_list == []


class TestMonomerTransformations:
    def test_translate_moves_center_of_mass(self, minimal_vtk_sphere):
        m = Monomer(minimal_vtk_sphere, diam=10.0)
        cm_before = m.center_mass.copy()
        m.translate([10.0, 0.0, 0.0])
        cm_after = m.center_mass
        assert cm_after[0] == pytest.approx(cm_before[0] + 10.0, abs=0.5)

    def test_multiple_transforms_recorded_in_order(self, minimal_vtk_sphere):
        m = Monomer(minimal_vtk_sphere, diam=10.0)
        m.translate([1.0, 0.0, 0.0])
        m.rotate_q([1.0, 0.0, 0.0, 0.0])
        m.translate([2.0, 0.0, 0.0])
        assert [t[0] for t in m.trans_list] == ["t", "r", "t"]

    def test_get_copy_returns_independent_monomer(self, minimal_vtk_sphere):
        m = Monomer(minimal_vtk_sphere, diam=10.0)
        copy = m.get_copy()
        # Translate original; copy should be unaffected
        m.translate([100.0, 0.0, 0.0])
        assert copy.center_mass[0] != pytest.approx(m.center_mass[0], abs=50.0)

    def test_cached_center_mass_matches_vtk_after_mixed_transforms(
        self, minimal_vtk_sphere
    ):
        m = Monomer(minimal_vtk_sphere, diam=10.0)
        # 90 deg around X
        m.rotate_q(
            np.asarray([np.cos(np.pi / 4), np.sin(np.pi / 4), 0.0, 0.0])
        )
        m.translate([12.3, -4.5, 7.8])
        # Arbitrary non-axis-aligned unit quaternion
        q = np.asarray([0.5, 0.5, 0.5, 0.5])
        m.rotate_q(q)
        m.translate([-3.2, 11.1, 0.4])
        cached = m.center_mass
        recomputed = np.asarray(poly_center_mass(m.vtp))
        assert np.allclose(cached, recomputed, atol=1e-6)

    def test_center_mass_snapshot_semantics_across_translate(
        self, minimal_vtk_sphere
    ):
        m = Monomer(minimal_vtk_sphere, diam=10.0)
        snap = m.center_mass
        snap_value = snap.copy()
        m.translate([50.0, 0.0, 0.0])
        # The reference returned before the translation is not mutated.
        assert np.allclose(snap, snap_value)


class TestMonomerBounds:
    def test_point_in_bounds_center(self, minimal_vtk_sphere):
        m = Monomer(minimal_vtk_sphere, diam=10.0)
        cm = m.center_mass
        assert m.point_in_bounds(cm)

    def test_point_not_in_bounds_far_away(self, minimal_vtk_sphere):
        m = Monomer(minimal_vtk_sphere, diam=10.0)
        assert not m.point_in_bounds([1e6, 1e6, 1e6])


class TestMonomerVOI:
    def test_overlap_voi_raises_for_nonbool_voi(self, minimal_vtk_sphere):
        m = Monomer(minimal_vtk_sphere, diam=10.0)
        voi = np.ones((50, 50, 50), dtype=np.uint8)
        with pytest.raises(TypeError):
            m.overlap_voi(voi)

    def test_overlap_voi_raises_for_zero_v_size(self, minimal_vtk_sphere):
        m = Monomer(minimal_vtk_sphere, diam=10.0)
        voi = np.ones((50, 50, 50), dtype=bool)
        with pytest.raises(ValueError):
            m.overlap_voi(voi, v_size=0.0)

    def test_overlap_voi_all_true_does_not_overlap(self, minimal_vtk_sphere):
        m = Monomer(minimal_vtk_sphere, diam=10.0)
        voi = np.ones((200, 200, 200), dtype=bool)
        # Place monomer at centre of a large all-True VOI
        m.translate([1000.0, 1000.0, 1000.0])
        assert not m.overlap_voi(voi, v_size=10.0)
