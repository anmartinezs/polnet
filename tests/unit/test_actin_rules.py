"""Unit tests for the derived-quantities layer, ``actin.rules``.

Covers the azimuth step, the helix period and the intra-filament
overlap floor, per the ``rules.py`` module contract.
"""

import numpy as np
import pytest
import vtk

from polnet.sample.filaments.actin.factory import load_actin_subunit
from polnet.sample.filaments.actin.rules import (
    azimuth_step_deg,
    intra_overlap_floor,
    period_from_twist,
)
from polnet.sample.polymers import Monomer
from polnet.utils.poly import poly_diam

# ---------------------------------------------------------------------------
# azimuth_step_deg
# ---------------------------------------------------------------------------


def test_azimuth_step_deg_of_f_actin_twist():
    assert azimuth_step_deg(-166.62) == pytest.approx(193.38, abs=1e-9)


def test_azimuth_step_deg_is_idempotent_on_its_own_output():
    assert azimuth_step_deg(193.38) == pytest.approx(193.38, abs=1e-9)


@pytest.mark.parametrize("twist_deg", [0.0, 720.0])
def test_azimuth_step_deg_zero_modulo_360_raises(twist_deg):
    with pytest.raises(ValueError):
        azimuth_step_deg(twist_deg)


# ---------------------------------------------------------------------------
# period_from_twist
# ---------------------------------------------------------------------------


def test_period_from_twist_matches_doc_sec4():
    # H = 360 * Delta z / Delta zeta ~ 51.7 A.
    assert period_from_twist(27.77, -166.62) == pytest.approx(51.696, abs=1e-2)


# ---------------------------------------------------------------------------
# intra_overlap_floor -- synthetic ellipsoid (copied from
# test_actin_network.py's m_surf fixture; not imported across test
# modules)
# ---------------------------------------------------------------------------


@pytest.fixture(scope="module")
def m_surf():
    """Return an actin-shaped ellipsoid standing in for the subunit surface."""
    src = vtk.vtkSphereSource()
    src.SetRadius(1.0)
    src.SetThetaResolution(24)
    src.SetPhiResolution(24)
    src.Update()
    xf = vtk.vtkTransform()
    xf.Scale(25.0, 25.0, 36.0)
    flt = vtk.vtkTransformPolyDataFilter()
    flt.SetTransform(xf)
    flt.SetInputData(src.GetOutput())
    flt.Update()
    return flt.GetOutput()


def _reference_floor(m_surf, mz_len, hp_len, margin_vertices=1):
    """Recompute the floor with ``Monomer.overlap_fraction`` directly.

    Independent re-derivation of ``intra_overlap_floor``'s own
    construction, so the module-under-test result can be checked
    against it rather than against itself.
    """
    from polnet.sample.filaments.actin import frames

    z = np.asarray((0.0, 0.0, 1.0))
    astep = frames.spin_step_deg(mz_len, hp_len)
    diam = poly_diam(m_surf)

    candidate = Monomer(m_surf, diam)
    candidate.rotate_q(frames.place_frame(z, 0.0))

    n_vertices = m_surf.GetNumberOfPoints()
    fractions = []
    k = 1
    while k * mz_len <= candidate.diameter:
        earlier = Monomer(m_surf, diam)
        earlier.rotate_q(frames.place_frame(z, -k * astep))
        earlier.translate((0.0, 0.0, -k * mz_len))
        fractions.append(candidate.overlap_fraction(earlier))
        k += 1

    if not fractions:
        return 0.0
    return min(1.0, max(fractions) + margin_vertices / n_vertices)


class TestIntraOverlapFloorSyntheticEllipsoid:
    def test_in_open_unit_interval(self, m_surf):
        hp_len = period_from_twist(27.8, -166.62)
        floor = intra_overlap_floor(m_surf, 27.8, hp_len)
        assert 0.0 < floor <= 1.0

    def test_matches_independent_recomputation(self, m_surf):
        hp_len = period_from_twist(27.8, -166.62)
        floor = intra_overlap_floor(m_surf, 27.8, hp_len)
        assert floor == pytest.approx(_reference_floor(m_surf, 27.8, hp_len))

    def test_larger_mz_len_gives_smaller_or_equal_floor(self, m_surf):
        hp_len_small = period_from_twist(27.8, -166.62)
        hp_len_large = period_from_twist(60.0, -166.62)
        floor_small = intra_overlap_floor(m_surf, 27.8, hp_len_small)
        floor_large = intra_overlap_floor(m_surf, 60.0, hp_len_large)
        assert floor_large <= floor_small


# ---------------------------------------------------------------------------
# intra_overlap_floor -- real template
# ---------------------------------------------------------------------------


class TestIntraOverlapFloorRealTemplate:
    @pytest.mark.parametrize(
        "iso, lo",
        [
            # The production envelope (data/in_flms/actin.flms):
            # consecutive subunits interdigitate, so the floor
            # is well above the one-vertex margin alone.
            (0.1, 0.10),
            # The conftest fixture's looser envelope barely
            # interdigitates; the floor is dominated by the margin.
            (0.3, 0.0),
        ],
    )
    def test_floor_is_in_a_plausible_range(
        self, actin_params, registry, iso, lo
    ):
        """The floor is the largest neighbour fraction plus one vertex.

        The value depends on the decimated envelope (33 vertices at
        iso 0.1), so only the range is pinned.
        """
        params = dict(actin_params, ACT_MMER_ISO=iso)
        subunit = load_actin_subunit(params, 10.0, registry)
        mz_len = params["HX_MZ_LEN"]
        hp_len = period_from_twist(mz_len, params["ACT_TWIST_DEG"])
        floor = intra_overlap_floor(subunit.vtp, mz_len, hp_len)
        print(f"intra_overlap_floor (real template, iso={iso}): {floor}")
        assert lo < floor < 0.35
        n_points = subunit.vtp.GetNumberOfPoints()
        assert floor >= 1.0 / n_points


# ---------------------------------------------------------------------------
# Monomer.overlap_fraction
# ---------------------------------------------------------------------------


class TestMonomerOverlapFraction:
    def test_identical_monomers_give_one(self, m_surf):
        """A monomer fully nested inside an identical one gives 1.0.

        Two bit-identical surfaces put every vertex of b exactly on
        a's boundary, where vtkSelectEnclosedPoints' ray-casting
        inside/outside test is ill-conditioned (about 63% "inside"
        on this fixture, not the geometric 100%). b is shrunk by a
        fraction well above that numerical noise floor so its
        vertices are strictly interior, which is what "identical
        monomers" is testing: full containment, not bitwise
        coincidence.
        """
        diam = poly_diam(m_surf)
        a = Monomer(m_surf, diam)
        xf = vtk.vtkTransform()
        xf.Scale(0.99, 0.99, 0.99)
        flt = vtk.vtkTransformPolyDataFilter()
        flt.SetTransform(xf)
        flt.SetInputData(m_surf)
        flt.Update()
        b = Monomer(flt.GetOutput(), diam)
        assert a.overlap_fraction(b) == pytest.approx(1.0)

    def test_far_apart_monomers_give_zero(self, m_surf):
        diam = poly_diam(m_surf)
        a = Monomer(m_surf, diam)
        b = Monomer(m_surf, diam)
        b.translate((1.0e5, 0.0, 0.0))
        assert a.overlap_fraction(b) == pytest.approx(0.0)
