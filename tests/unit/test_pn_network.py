"""Unit tests for the ``over_tolerance`` range of the SAWLC networks.

``over_tolerance`` is a fraction: the overlap tests compare it with
the share of a monomer's surface vertices that overlap, which lies in
``[0, 1]``. :class:`NetSAWLC` validates it, and the two membrane
networks, :class:`NetSAWLCPoly` and :class:`NetSAWLCPolyField`,
inherit that check, so the three constructors are tested alike.
"""

import numpy as np
import pytest
import vtk

from polnet.sample.membranes.field import ScalarField
from polnet.sample.pms.pm_field import NetSAWLCPolyField
from polnet.sample.pms.pm_network import NetSAWLCPoly
from polnet.sample.pns.pn_network import NetSAWLC
from polnet.sample.pns.swalc import SAWLC

V_SIZE = 10.0
SHAPE = (16, 16, 16)


def _sphere(radius):
    """Return a closed sphere surface of the given radius, in A."""
    source = vtk.vtkSphereSource()
    source.SetRadius(radius)
    source.SetThetaResolution(12)
    source.SetPhiResolution(12)
    source.Update()
    return source.GetOutput()


def _make_cytosolic(over_tolerance):
    return NetSAWLC(
        voi=np.ones(SHAPE, dtype=bool),
        v_size=V_SIZE,
        l_length=30.0,
        m_surf=_sphere(10.0),
        max_p_length=200.0,
        occ=1.0,
        over_tolerance=over_tolerance,
    )


def _make_on_mesh(over_tolerance):
    return NetSAWLCPoly(
        voi=np.ones(SHAPE, dtype=bool),
        v_size=V_SIZE,
        l_length=30.0,
        m_surf=_sphere(10.0),
        max_p_length=200.0,
        occ=1.0,
        poly=_sphere(50.0),
        over_tolerance=over_tolerance,
    )


def _make_on_field(over_tolerance):
    field = ScalarField(
        values=np.zeros(SHAPE, dtype=np.float64),
        origin=np.zeros(3),
        spacing=V_SIZE,
    )
    return NetSAWLCPolyField(
        voi=np.ones(SHAPE, dtype=bool),
        v_size=V_SIZE,
        l_length=30.0,
        m_surf=_sphere(10.0),
        max_p_length=200.0,
        occ=1.0,
        poly=_sphere(50.0),
        field=field,
        d_max=20.0,
        over_tolerance=over_tolerance,
    )


@pytest.fixture(
    params=[_make_cytosolic, _make_on_mesh, _make_on_field],
    ids=["NetSAWLC", "NetSAWLCPoly", "NetSAWLCPolyField"],
)
def make_net(request):
    """Build one of the three SAWLC networks from an over_tolerance."""
    return request.param


class TestOverToleranceRange:
    # 0.25 is the largest PMER_OVER_TOL of the shipped .pns / .pms
    # files; 0 and 1 are the two ends of the closed range.
    @pytest.mark.parametrize("value", [0, 0.0, 0.01, 0.25, 1, 1.0])
    def test_accepts_a_fraction(self, make_net, value):
        make_net(value)

    # In PolNet 1.x the constructor accepted any value up to 100,
    # and every value above 1 turned the overlap rejection off.
    @pytest.mark.parametrize("value", [1.0001, 1.5, 25, 100])
    def test_rejects_above_one(self, make_net, value):
        with pytest.raises(ValueError, match=r"over_tolerance.*\[0, 1\]"):
            make_net(value)

    @pytest.mark.parametrize("value", [-0.01, -1])
    def test_rejects_below_zero(self, make_net, value):
        with pytest.raises(ValueError, match=r"over_tolerance.*\[0, 1\]"):
            make_net(value)


class TestSAWLCSeed:
    """The seed position of :class:`SAWLC` is any array-like of 3 numbers."""

    def test_the_default_seed_is_the_origin(self):
        chain = SAWLC(30.0, _sphere(10.0))
        assert chain.num_monomers == 1
        centre = chain.get_mmer_center(0)
        assert centre.dtype == np.float64
        np.testing.assert_array_equal(centre, (0.0, 0.0, 0.0))

    @pytest.mark.parametrize("seed", [(40, 50, 60), [40.0, 50.0, 60.0]])
    def test_a_tuple_or_a_list_is_converted_to_a_float_array(self, seed):
        chain = SAWLC(30.0, _sphere(10.0), seed)
        centre = chain.get_mmer_center(0)
        assert isinstance(centre, np.ndarray) and centre.dtype == np.float64
        np.testing.assert_array_equal(centre, (40.0, 50.0, 60.0))

    def test_a_float64_array_is_held_as_given(self):
        seed = np.array([40.0, 50.0, 60.0])
        chain = SAWLC(30.0, _sphere(10.0), seed)
        assert chain.get_mmer_center(0) is seed

    def test_a_seed_without_three_elements_is_refused(self):
        with pytest.raises(ValueError, match="exactly 3 elements"):
            SAWLC(30.0, _sphere(10.0), (0.0, 0.0))
