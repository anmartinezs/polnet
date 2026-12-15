"""Unit tests for Network's owner-tagged collision cache.

Covers Network.placed_monomer_owner, Network.append_monomers, and the
exclude_pmer keyword on Monomer.overlap_net, using a minimal concrete
Polymer/Network pair (Network and Polymer are abstract) and sphere
Monomers built from the shared minimal_vtk_sphere fixture.
"""

import numpy as np
import pytest

from polnet.sample.polymers.monomer import Monomer
from polnet.sample.polymers.network import Network
from polnet.sample.polymers.polymer import Polymer
from polnet.utils.poly import poly_diam

V_SIZE = 1.0
VOI_SHAPE = (50, 50, 50)


class _DummyPolymer(Polymer):
    """Concrete Polymer with no chain-growth logic, for cache tests."""

    def set_reference(self):
        pass

    def gen_new_monomer(self):
        pass


class _DummyNetwork(Network):
    """Concrete Network with no build logic, for cache tests."""

    def build_network(self):
        pass


def _make_network():
    voi = np.ones(VOI_SHAPE, dtype=bool)
    return _DummyNetwork(voi, V_SIZE)


def _sphere_monomer(surf, center):
    m = Monomer(surf, diam=poly_diam(surf))
    m.translate(np.asarray(center, dtype=float))
    return m


def _make_polymer(surf, centers):
    """Return a _DummyPolymer with one sphere Monomer per center in centers."""
    p = _DummyPolymer(surf)
    for c in centers:
        m = _sphere_monomer(surf, c)
        r = np.asarray(c, dtype=float)
        t = np.asarray([0.0, 0.0, 1.0])
        q = np.asarray([1.0, 0.0, 0.0, 0.0])
        p.add_monomer(r, t, q, m)
    return p


# ---------------------------------------------------------------------------
# placed_monomer_owner
# ---------------------------------------------------------------------------


class TestPlacedMonomerOwner:
    def test_one_entry_per_cached_monomer_with_owner_index(
        self, minimal_vtk_sphere
    ):
        net = _make_network()
        poly0 = _make_polymer(
            minimal_vtk_sphere, [(0.0, 0.0, 0.0), (20.0, 0.0, 0.0)]
        )
        net.add_polymer(poly0)
        poly1 = _make_polymer(minimal_vtk_sphere, [(100.0, 0.0, 0.0)])
        net.add_polymer(poly1)

        owners = net.placed_monomer_owner
        centers, _diams, mmers = net.placed_monomer_geom
        assert owners.shape == (len(mmers),)
        assert centers.shape[0] == owners.shape[0]
        assert list(owners) == [0, 0, 1]


# ---------------------------------------------------------------------------
# append_monomers
# ---------------------------------------------------------------------------


class TestAppendMonomers:
    def test_extends_the_four_caches_and_bookkeeping(self, minimal_vtk_sphere):
        net = _make_network()
        poly0 = _make_polymer(minimal_vtk_sphere, [(0.0, 0.0, 0.0)])
        net.add_polymer(poly0)
        occ_before = net.polymer_occupancy

        new_mmers = [
            _sphere_monomer(minimal_vtk_sphere, (5.0, 0.0, 0.0)),
            _sphere_monomer(minimal_vtk_sphere, (10.0, 0.0, 0.0)),
        ]
        for m in new_mmers:
            poly0.add_monomer(
                m.center_mass,
                np.asarray([0.0, 0.0, 1.0]),
                np.asarray([1.0, 0.0, 0.0, 0.0]),
                m,
            )
        net.append_monomers(0, new_mmers)

        centers, diams, mmers = net.placed_monomer_geom
        owners = net.placed_monomer_owner
        assert centers.shape[0] == 3
        assert diams.shape[0] == 3
        assert len(mmers) == 3
        assert owners.shape[0] == 3
        assert list(owners) == [0, 0, 0]
        assert net._pl_nmmers[0] == 3

        expected_added_vol = sum(m.vol for m in new_mmers)
        expected_occ = occ_before + 100.0 * (expected_added_vol / net._vol)
        assert net.polymer_occupancy == pytest.approx(expected_occ)

    def test_rejects_out_of_range_index(self, minimal_vtk_sphere):
        net = _make_network()
        poly0 = _make_polymer(minimal_vtk_sphere, [(0.0, 0.0, 0.0)])
        net.add_polymer(poly0)
        m = _sphere_monomer(minimal_vtk_sphere, (5.0, 0.0, 0.0))
        with pytest.raises(IndexError):
            net.append_monomers(1, [m])
        with pytest.raises(IndexError):
            net.append_monomers(-1, [m])

    def test_rejects_non_monomer_element(self, minimal_vtk_sphere):
        net = _make_network()
        poly0 = _make_polymer(minimal_vtk_sphere, [(0.0, 0.0, 0.0)])
        net.add_polymer(poly0)
        with pytest.raises(TypeError):
            net.append_monomers(0, ["not_a_monomer"])

    def test_empty_iterable_is_a_no_op(self, minimal_vtk_sphere):
        net = _make_network()
        poly0 = _make_polymer(minimal_vtk_sphere, [(0.0, 0.0, 0.0)])
        net.add_polymer(poly0)
        centers_before, diams_before, mmers_before = net.placed_monomer_geom
        owners_before = net.placed_monomer_owner.copy()
        nmmers_before = list(net._pl_nmmers)
        occ_before = net.polymer_occupancy

        net.append_monomers(0, [])

        centers_after, diams_after, mmers_after = net.placed_monomer_geom
        assert np.array_equal(centers_before, centers_after)
        assert np.array_equal(diams_before, diams_after)
        assert mmers_before == mmers_after
        assert np.array_equal(owners_before, net.placed_monomer_owner)
        assert list(net._pl_nmmers) == nmmers_before
        assert net.polymer_occupancy == pytest.approx(occ_before)


# ---------------------------------------------------------------------------
# Monomer.overlap_net(exclude_pmer=...)
# ---------------------------------------------------------------------------


class TestOverlapNetExcludePmer:
    def _net_with_two_owners(self, surf):
        net = _make_network()
        # Polymer 0 owns a monomer overlapping the probe below (radius
        # 5 sphere, 2 A off-center: well inside, not boundary-exact).
        poly0 = _make_polymer(surf, [(2.0, 0.0, 0.0)])
        net.add_polymer(poly0)
        # Polymer 1 owns a monomer far away (no overlap).
        poly1 = _make_polymer(surf, [(1000.0, 1000.0, 1000.0)])
        net.add_polymer(poly1)
        return net

    def test_exclude_pmer_skips_the_owning_polymer(self, minimal_vtk_sphere):
        net = self._net_with_two_owners(minimal_vtk_sphere)
        probe = Monomer(minimal_vtk_sphere, diam=poly_diam(minimal_vtk_sphere))
        assert probe.overlap_net(net, exclude_pmer=0) is False

    def test_no_exclude_still_detects_overlap(self, minimal_vtk_sphere):
        net = self._net_with_two_owners(minimal_vtk_sphere)
        probe = Monomer(minimal_vtk_sphere, diam=poly_diam(minimal_vtk_sphere))
        assert probe.overlap_net(net) is True
        assert probe.overlap_net(net, exclude_pmer=None) is True

    def test_excluding_another_polymer_still_detects_overlap(
        self, minimal_vtk_sphere
    ):
        net = self._net_with_two_owners(minimal_vtk_sphere)
        probe = Monomer(minimal_vtk_sphere, diam=poly_diam(minimal_vtk_sphere))
        assert probe.overlap_net(net, exclude_pmer=1) is True


# ---------------------------------------------------------------------------
# insert_density_svol: argument checks
# ---------------------------------------------------------------------------


class TestInsertDensitySvolChecks:
    """``m_svol`` is one 3-D array or a sequence of them."""

    @pytest.mark.parametrize("shape", [(4,), (4, 4), (2, 4, 4, 4)])
    def test_an_array_that_is_not_3d_is_refused(self, shape):
        net = _make_network()
        tomo = np.zeros(VOI_SHAPE, dtype=np.float32)
        with pytest.raises(TypeError, match="m_svol must be a 3-D"):
            net.insert_density_svol(np.ones(shape, dtype=np.float32), tomo)

    def test_a_value_that_is_no_array_and_no_sequence_is_refused(self):
        net = _make_network()
        tomo = np.zeros(VOI_SHAPE, dtype=np.float32)
        with pytest.raises(TypeError, match="m_svol must be"):
            net.insert_density_svol(1.0, tomo)

    def test_a_3d_array_and_a_list_of_them_are_accepted(self):
        net = _make_network()
        tomo = np.zeros(VOI_SHAPE, dtype=np.float32)
        svol = np.ones((4, 4, 4), dtype=np.float32)
        net.insert_density_svol(svol, tomo)
        net.insert_density_svol([svol, svol], tomo)
        assert not tomo.any()
