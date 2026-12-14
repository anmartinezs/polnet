"""Unit tests for decorations/decorate.py and the NetMT decoration pass.

Covers :func:`decorate_polymer` (VOI, inter-polymer and
intra-host collision order, ``exclude_pmer``) directly, plus
``NetMT(decorations=...)`` end to end: the
post-pass runs after placement, is reproducible under a fixed seed,
adds nothing at ``prob = 0``, and a ``"vertex"`` species never
decorates the seam protofilament or the last dimer of a PF.
"""

import random

import numpy as np
import pytest

from polnet.sample.filaments.footprint_unit import FootprintUnit
from polnet.sample.filaments.mt import (
    DecorationSpec,
    MTDimer,
    MTLatticeParams,
    MTPolymer,
    NetMT,
    decorate_polymer,
    place_lumen,
)
from polnet.sample.polymers import OverlapTolerance
from polnet.utils.affine import rot_to_quat
from tests.conftest import mt_dimer_blob

V_SIZE = 10.0
TOL0 = OverlapTolerance.uniform(0.0)

# ---------------------------------------------------------------------------
# Fixtures
# ---------------------------------------------------------------------------


def _voi(shape=(120, 120, 120)):
    return np.ones(shape, dtype=bool)


def _offset_blob(shape=(24, 24, 24), sigma=2.0, offset_x=5.0):
    """Return a Gaussian blob offset ``offset_x`` voxels along local +x.

    Standing in for a decoration species footprint: the unit
    surface built from this array is centred away from the origin,
    landing on the MAP once posed with a lattice site's own
    (rotation, centre) -- clear of the host dimer's own surface,
    which ``mt_dimer_blob`` centres on the origin. At ``v_size =
    10``, ``offset_x = 5`` puts the blob about 50 A radially outward.
    """
    cx = (shape[0] - 1) / 2.0 + offset_x
    cy = (shape[1] - 1) / 2.0
    cz = (shape[2] - 1) / 2.0
    xs, ys, zs = np.indices(shape).astype(np.float32)
    r2 = (
        ((xs - cx) / sigma) ** 2
        + ((ys - cy) / sigma) ** 2
        + ((zs - cz) / sigma) ** 2
    )
    return np.exp(-0.5 * r2).astype(np.float32)


@pytest.fixture(scope="module")
def dimer():
    return MTDimer(tomo=mt_dimer_blob(), v_size=V_SIZE, mmer_iso=0.3)


@pytest.fixture(scope="module")
def unit():
    return FootprintUnit(tomo=_offset_blob(), v_size=V_SIZE, mmer_iso=0.3)


@pytest.fixture(scope="module")
def lattice():
    return MTLatticeParams(
        n_pf=6,
        start=3,
        mon_len=40.0,
        mon_width=50.0,
        st_pitch=float("inf"),
        st_hand=0,
    )


def _host(dimer, lattice, n_dimers=5, p0=(400.0, 400.0, 400.0)):
    return MTPolymer(
        dimer, lattice, n_dimers=n_dimers, p0=np.asarray(p0, dtype=float)
    )


@pytest.fixture(scope="module")
def lumen_unit():
    """Return a small, centred Gaussian-sphere footprint (``offset_x = 0``).

    Standing in for a lumen species footprint: unlike
    ``unit`` above (centred away from the origin, so it lands on the
    MAP once posed with a *site*'s own pose), this one is centred at
    the dimer-frame origin, so its isosurface is a small sphere --
    what a candidate looks like once posed by ``place_lumen`` at a
    ``lumen_sites`` pose, with no MAP-alignment offset to carry.
    Sized (empirically, against this module's ``dimer``/``lattice``
    fixtures) so it clears the wall on the lattice axis but reaches
    it when centred on a host dimer's own centroid.
    """
    return FootprintUnit(
        tomo=_offset_blob(shape=(20, 20, 20), sigma=1.5, offset_x=0.0),
        v_size=V_SIZE,
        mmer_iso=0.3,
    )


def _axis_pose(host, s):
    """World ``(position, quaternion)`` on ``host``'s own axis at ``s``."""
    pos_w, rot_w = host.lattice_to_world(
        np.array([[0.0, 0.0, s]]), np.eye(3)[None]
    )
    return pos_w[0], rot_to_quat(rot_w[0])


# ---------------------------------------------------------------------------
# decorate_polymer: direct unit tests
# ---------------------------------------------------------------------------


class TestDecoratePolymer:
    def test_every_site_placed_in_a_free_voi(self, dimer, lattice, unit):
        net = NetMT(_voi(), V_SIZE, dimer, lattice, 5, 100.0)
        host = _host(dimer, lattice)
        net.add_polymer(host)
        host_idx = 0
        site_indices = list(range(host.num_lattice_mmers))

        placed = decorate_polymer(
            host,
            unit,
            1,
            site_indices,
            _voi(),
            V_SIZE,
            TOL0,
            net,
            host_idx,
        )

        assert len(placed) == len(site_indices)
        assert host.decoration_indices.size == len(site_indices)
        for k, idx in zip(site_indices, host.decoration_indices):
            np.testing.assert_array_equal(
                host.get_mmer_center(int(idx)), host.get_mmer_center(k)
            )
            np.testing.assert_array_equal(
                host.get_mmer_rotation(int(idx)), host.get_mmer_rotation(k)
            )

    def test_voi_blocked_site_stays_bare(self, dimer, lattice, unit):
        net = NetMT(_voi(), V_SIZE, dimer, lattice, 5, 100.0)
        host = _host(dimer, lattice)
        net.add_polymer(host)
        host_idx = 0
        voi_false = np.zeros(_voi().shape, dtype=bool)

        placed = decorate_polymer(
            host,
            unit,
            1,
            list(range(host.num_lattice_mmers)),
            voi_false,
            V_SIZE,
            TOL0,
            net,
            host_idx,
        )

        assert placed == []
        assert host.decoration_indices.size == 0

    def test_intra_repeat_site_places_nothing_second_time(
        self, dimer, lattice, unit
    ):
        net = NetMT(_voi(), V_SIZE, dimer, lattice, 5, 100.0)
        host = _host(dimer, lattice)
        net.add_polymer(host)
        host_idx = 0
        k = 2

        first = decorate_polymer(
            host, unit, 1, [k], _voi(), V_SIZE, TOL0, net, host_idx
        )
        assert len(first) == 1

        second = decorate_polymer(
            host, unit, 1, [k], _voi(), V_SIZE, TOL0, net, host_idx
        )
        assert second == []
        assert host.decoration_indices.size == 1

    def test_exclude_pmer_keeps_host_dimers_from_blocking(
        self, dimer, lattice, unit
    ):
        net = NetMT(_voi(), V_SIZE, dimer, lattice, 5, 100.0)
        host = _host(dimer, lattice)
        net.add_polymer(host)
        host_idx = 0
        k = 2

        # Without exclusion, the host's own dimer at k sits right on
        # the candidate's footprint and blocks it (see the report:
        # host and candidate share the same site pose).
        blocked = decorate_polymer(
            host, unit, 1, [k], _voi(), V_SIZE, TOL0, net, None
        )
        assert blocked == []
        assert host.decoration_indices.size == 0

        placed = decorate_polymer(
            host, unit, 1, [k], _voi(), V_SIZE, TOL0, net, host_idx
        )
        assert len(placed) == 1

    def test_other_polymer_blocks_decoration(self, dimer, lattice, unit):
        net = NetMT(_voi(), V_SIZE, dimer, lattice, 5, 100.0)
        host = _host(dimer, lattice)
        net.add_polymer(host)
        host_idx = 0
        # A second, independent polymer whose own dimer at the same
        # site index sits at the same site pose as the host's.
        blocker = _host(dimer, lattice)
        net.add_polymer(blocker)
        k = 2

        placed = decorate_polymer(
            host, unit, 1, [k], _voi(), V_SIZE, TOL0, net, host_idx
        )

        assert placed == []
        assert host.decoration_indices.size == 0


# ---------------------------------------------------------------------------
# place_lumen: direct unit tests
# ---------------------------------------------------------------------------


class TestPlaceLumen:
    def test_axis_midlength_particle_is_accepted(
        self, dimer, lattice, lumen_unit
    ):
        net = NetMT(_voi(), V_SIZE, dimer, lattice, 5, 100.0)
        host = _host(dimer, lattice)
        net.add_polymer(host)
        species = [(lumen_unit, 5, "lum")]
        r, q = _axis_pose(host, 2 * lattice.dimer_step)  # mid-length

        placed = place_lumen(
            host,
            species,
            np.array([r]),
            np.array([q]),
            np.array([0]),
            _voi(),
            V_SIZE,
            TOL0,
            net,
            0,
        )

        assert len(placed) == 1
        assert host.decoration_indices.size == 1
        idx = int(host.decoration_indices[0])
        assert host.get_mmer_id(idx) == 5
        assert host.get_mmer_code(idx) == "lum"

    def test_particle_at_host_dimer_centre_is_rejected(
        self, dimer, lattice, lumen_unit
    ):
        # This is the behaviour that distinguishes place_lumen from
        # decorate_polymer: the host's own lattice
        # dimers are tested, since the lumen inset is only an
        # estimate. A candidate centred exactly on a host dimer's own
        # centroid must be rejected.
        net = NetMT(_voi(), V_SIZE, dimer, lattice, 5, 100.0)
        host = _host(dimer, lattice)
        net.add_polymer(host)
        species = [(lumen_unit, 5, "lum")]
        r = host.get_mmer_center(2)
        q = host.get_mmer_rotation(2)

        placed = place_lumen(
            host,
            species,
            np.array([r]),
            np.array([q]),
            np.array([0]),
            _voi(),
            V_SIZE,
            TOL0,
            net,
            0,
        )

        assert placed == []
        assert host.decoration_indices.size == 0

    def test_voi_false_leaves_every_particle_bare(
        self, dimer, lattice, lumen_unit
    ):
        net = NetMT(_voi(), V_SIZE, dimer, lattice, 5, 100.0)
        host = _host(dimer, lattice)
        net.add_polymer(host)
        species = [(lumen_unit, 5, "lum")]
        r, q = _axis_pose(host, 2 * lattice.dimer_step)
        voi_false = np.zeros(_voi().shape, dtype=bool)

        placed = place_lumen(
            host,
            species,
            np.array([r]),
            np.array([q]),
            np.array([0]),
            voi_false,
            V_SIZE,
            TOL0,
            net,
            0,
        )

        assert placed == []
        assert host.decoration_indices.size == 0

    def test_second_particle_at_same_pose_rejected_by_intra_host(
        self, dimer, lattice, lumen_unit
    ):
        net = NetMT(_voi(), V_SIZE, dimer, lattice, 5, 100.0)
        host = _host(dimer, lattice)
        net.add_polymer(host)
        species = [(lumen_unit, 5, "lum")]
        r, q = _axis_pose(host, 2 * lattice.dimer_step)
        positions = np.vstack([[r], [r]])
        quats = np.vstack([[q], [q]])

        placed = place_lumen(
            host,
            species,
            positions,
            quats,
            np.array([0, 0]),
            _voi(),
            V_SIZE,
            TOL0,
            net,
            0,
        )

        assert len(placed) == 1
        assert host.decoration_indices.size == 1

    def test_species_idx_out_of_range_raises(self, dimer, lattice, lumen_unit):
        net = NetMT(_voi(), V_SIZE, dimer, lattice, 5, 100.0)
        host = _host(dimer, lattice)
        net.add_polymer(host)
        species = [(lumen_unit, 5, "lum")]
        r, q = _axis_pose(host, 2 * lattice.dimer_step)

        with pytest.raises(ValueError):
            place_lumen(
                host,
                species,
                np.array([r]),
                np.array([q]),
                np.array([1]),
                _voi(),
                V_SIZE,
                TOL0,
                net,
                0,
            )


# ---------------------------------------------------------------------------
# NetMT(decorations=...): construction validation
# ---------------------------------------------------------------------------


class TestNetMTDecorationsValidation:
    def test_rejects_non_decoration_spec(self, dimer, lattice, unit):
        with pytest.raises(TypeError, match="DecorationSpec"):
            NetMT(
                _voi(),
                V_SIZE,
                dimer,
                lattice,
                4,
                5.0,
                decorations=[({"not": "a spec"}, unit)],
            )

    def test_rejects_unit_without_vtp(self, dimer, lattice):
        spec = DecorationSpec(
            code="x", site="dimer", prob=0.5, coverage=(0.1, 0.2), run=(2, 4)
        )
        with pytest.raises(TypeError, match="vtp"):
            NetMT(
                _voi(),
                V_SIZE,
                dimer,
                lattice,
                4,
                5.0,
                decorations=[(spec, object())],
            )


# ---------------------------------------------------------------------------
# NetMT(decorations=...): end-to-end pass
# ---------------------------------------------------------------------------


class TestNetMTDecorationPass:
    def test_prob_zero_draws_nothing_and_lattice_is_unchanged(
        self, dimer, lattice, unit
    ):
        spec0 = DecorationSpec(
            code="x", site="dimer", prob=0.0, coverage=(0.5, 0.5), run=(2, 2)
        )

        random.seed(11)
        np.random.seed(11)
        net_plain = NetMT(_voi(), V_SIZE, dimer, lattice, 4, 5.0)
        net_plain.build_network()

        random.seed(11)
        np.random.seed(11)
        net_dec = NetMT(
            _voi(), V_SIZE, dimer, lattice, 4, 5.0, decorations=[(spec0, unit)]
        )
        net_dec.build_network()

        assert net_dec.num_pmers == net_plain.num_pmers
        for p_plain, p_dec in zip(net_plain.pmers_list, net_dec.pmers_list):
            assert p_dec.num_mmers == p_plain.num_mmers
            assert p_dec.decoration_indices.size == 0

    def test_decorations_placed_grow_occupancy_and_owner_bookkeeping(
        self, dimer, lattice, unit
    ):
        spec = DecorationSpec(
            code="x", site="dimer", prob=1.0, coverage=(1.0, 1.0), run=(50, 50)
        )

        random.seed(5)
        np.random.seed(5)
        net_plain = NetMT(_voi(), V_SIZE, dimer, lattice, 5, 5.0)
        net_plain.build_network()

        random.seed(5)
        np.random.seed(5)
        net_dec = NetMT(
            _voi(), V_SIZE, dimer, lattice, 5, 5.0, decorations=[(spec, unit)]
        )
        net_dec.build_network()

        assert net_dec.num_pmers == net_plain.num_pmers
        total_decorations = sum(
            p.decoration_indices.size for p in net_dec.pmers_list
        )
        assert total_decorations > 0
        assert net_dec.placed_monomer_owner.shape[0] == net_dec.num_mmers
        assert net_dec.polymer_occupancy > net_plain.polymer_occupancy

    def test_seeded_builds_are_reproducible(self, dimer, lattice, unit):
        spec = DecorationSpec(
            code="x", site="dimer", prob=0.7, coverage=(0.5, 0.8), run=(2, 5)
        )

        def _build():
            random.seed(23)
            np.random.seed(23)
            net = NetMT(
                _voi(),
                V_SIZE,
                dimer,
                lattice,
                5,
                5.0,
                decorations=[(spec, unit)],
            )
            net.build_network()
            return net

        net1 = _build()
        net2 = _build()

        counts1 = [p.decoration_indices.size for p in net1.pmers_list]
        counts2 = [p.decoration_indices.size for p in net2.pmers_list]
        assert counts1 == counts2
        for p1, p2 in zip(net1.pmers_list, net2.pmers_list):
            for i1, i2 in zip(p1.decoration_indices, p2.decoration_indices):
                np.testing.assert_array_equal(
                    p1.get_mmer_center(int(i1)), p2.get_mmer_center(int(i2))
                )

    def test_vertex_species_excludes_seam_pf_and_last_dimer(
        self, dimer, lattice, unit
    ):
        spec = DecorationSpec(
            code="v",
            site="vertex",
            prob=1.0,
            coverage=(1.0, 1.0),
            run=(50, 50),
        )

        random.seed(9)
        np.random.seed(9)
        net = NetMT(
            _voi(), V_SIZE, dimer, lattice, 6, 5.0, decorations=[(spec, unit)]
        )
        net.build_network()

        assert net.num_pmers >= 1
        n_pf = lattice.n_pf
        total = 0
        for p in net.pmers_list:
            k_lattice = p.num_lattice_mmers
            max_n = p.site_mask.shape[1]
            for idx in p.decoration_indices:
                total += 1
                dcenter = p.get_mmer_center(int(idx))
                matches = [
                    k
                    for k in range(k_lattice)
                    if np.array_equal(p.get_mmer_center(k), dcenter)
                ]
                assert len(matches) == 1
                k = matches[0]
                pf = int(p.pf_indices[k])
                dim = int(p.dimer_indices[k])
                assert pf < n_pf - 1
                assert dim < max_n - 1
        assert total > 0
