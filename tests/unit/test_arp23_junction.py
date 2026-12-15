"""Unit tests for the Arp2/3 branch-junction geometry.

Covers the frame conventions and per-branch invariants that the
fitted geometry (``arp23/geom.py``) and its placement code
(:class:`~polnet.sample.filaments.actin.network.NetHelixFiberB`)
must honour.

Networks are built with the real, PDB-derived subunit and Arp2/3
templates (registry codes ``8f8p_monomer`` / ``7tpt_arp23``, via
``actin_params`` / ``registry`` from ``tests/conftest.py``) rather
than a stand-in surface, because several of the assertions below
(the dock gap against one monomer diameter, the tilt magnitude
recovered from placed rotations) need the real production geometry
to be
meaningful.

``HelixFiber.gen_new_monomer`` stores the composite of the
tangent-alignment quaternion and the per-step helical spin, so
``Branch.frame`` differs in azimuth between the monomers of a
mother. The azimuth test below measures this end to end off a grown
fiber's own frames rather than injecting synthetic ones.
"""

import math
import random

import numpy as np
import pytest

from polnet.sample.filaments.actin import (
    Branch,
    HelixFiber,
    HxParamGenBranched,
)
from polnet.sample.filaments.actin.arp23.geom import (
    ACT_LOCAL_AZIMUTH,
    ARP_POSE_Q,
    ARP_POSE_T,
    DAUGHTER_AXIS,
    DAUGHTER_RADIAL,
    DAUGHTER_SEED,
    POLARITY,
)
from polnet.sample.filaments.actin.arp23.junction import assemble_junction
from polnet.sample.filaments.actin.rules import period_from_twist
from polnet.sample.filaments.flms_factory import FlmsFactory
from polnet.utils.affine import (
    angle_axis_to_quat,
    quat_mult,
    quat_to_mat,
    rot_to_quat,
    rot_vect_quat,
    vector_module,
)
from polnet.utils.poly import poly_diam
from polnet.utils.utils import points_distance, wrap_angle
from tests.conftest import ACTIN_PARAMS

V_SIZE = 10.0

# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------


def _fresh_net(actin_params, registry, arp_tilt_std_deg=0.0):
    """Construct a real, fully-wired NetHelixFiberB without building it.

    Used by tests that only need the network's own placement methods
    (which do not depend on any prior ``build_network()`` state).
    """
    params = dict(actin_params)
    params["ACT_ARP_TILT_STD_DEG"] = arp_tilt_std_deg
    fiber_units, _, NetworkCls, net_kwargs = FlmsFactory.create(
        "actin",
        params,
        V_SIZE,
        occ=params["HX_PMER_OCC"],
        registry=registry,
    )
    net = NetworkCls(
        voi=np.ones((10, 10, 10), dtype=bool), v_size=V_SIZE, **net_kwargs
    )
    return net, fiber_units


def _build_net(
    actin_params,
    registry,
    arp_tilt_std_deg,
    seed,
    a_bprop=1.0,
    voi_shape=(200, 200, 200),
):
    """Build a real branched actin network with branching forced on.

    A_BPROP is forced high and the VOI is a cube well above the 2000
    A minimum a branching build needs (a thin VOI makes
    overlap_voi dominate branch rejection and hides the junction
    geometry this file is testing).
    """
    random.seed(seed)
    np.random.seed(seed)
    params = dict(actin_params)
    params["ACT_ARP_TILT_STD_DEG"] = arp_tilt_std_deg
    params["A_BPROP"] = a_bprop
    fiber_units, _, NetworkCls, net_kwargs = FlmsFactory.create(
        "actin",
        params,
        V_SIZE,
        occ=params["HX_PMER_OCC"],
        registry=registry,
    )
    net = NetworkCls(
        voi=np.ones(voi_shape, dtype=bool), v_size=V_SIZE, **net_kwargs
    )
    net.set_min_nmmer(params["HX_MIN_NMMER"])
    net.build_network()
    return net, fiber_units


def _measure_tilts(net):
    """Recover each branch's assembly-tilt magnitude |J|.

    ``assemble_junction`` (``arp23/junction.py``) composes
    ``M . J . ARP_POSE_Q``, so the placed complex carries
    ``R_arp == frame @ R(J) @ R(ARP_POSE_Q)`` and ``R(J)`` is
    recovered as ``frame.T @ R_arp @ R(ARP_POSE_Q).T``. Taking that
    rotation's angle gives |J| regardless of J's axis, so this is
    agnostic to the tilt axis convention and reads only the
    magnitude.
    """
    r_pose_q = quat_to_mat(ARP_POSE_Q)
    tilts = []
    for b in net.branch_list:
        daughter = net._pl[b.t_pmer_id]
        r_arp = quat_to_mat(daughter.get_mmer_rotation(0))
        r_j = b.frame.T @ r_arp @ r_pose_q.T
        tr = np.clip((np.trace(r_j) - 1.0) / 2.0, -1.0, 1.0)
        tilts.append(math.degrees(math.acos(tr)))
    return np.asarray(tilts)


@pytest.fixture(scope="module")
def junction_std0(registry):
    return _build_net(
        dict(ACTIN_PARAMS), registry, arp_tilt_std_deg=0.0, seed=0
    )


@pytest.fixture(scope="module")
def junction_std7(registry):
    return _build_net(
        dict(ACTIN_PARAMS), registry, arp_tilt_std_deg=7.0, seed=0
    )


# ---------------------------------------------------------------------------
# Polarity
# ---------------------------------------------------------------------------


class TestPolarityPinned:
    """A silent 8F8P/7TPT mirror at a future re-bake must not survive
    unnoticed."""

    def test_polarity_is_matched(self):
        assert POLARITY == "matched"

    def test_daughter_axis_matches_the_fit(self):
        # Independent literal copy of arp23.geom.DAUGHTER_AXIS at
        # authoring time: a re-bake that silently mirrors the
        # junction changes the source constant but not this one, so
        # the two diverge instead of the assertion staying vacuously
        # true against itself.
        expected = np.array((0.8590095137, -0.3709058298, 0.3528902390))
        np.testing.assert_allclose(DAUGHTER_AXIS, expected, atol=1e-6)


# ---------------------------------------------------------------------------
# The complex lands where the fit says
# ---------------------------------------------------------------------------


class TestComplexLandsWhereFitSays:
    def test_offset_from_anchor_matches_arp_pose_t(self, junction_std0):
        net, _ = junction_std0
        assert len(net.branch_list) > 0
        for b in net.branch_list:
            daughter = net._pl[b.t_pmer_id]
            arp_center = daughter.get_mmer_center(0)
            offset_world = arp_center - b.anchor
            offset_s = b.frame.T @ offset_world
            assert np.linalg.norm(offset_s - ARP_POSE_T) < 1.0


# ---------------------------------------------------------------------------
# Subunit 3 docks
# ---------------------------------------------------------------------------


class TestSubunit3Docks:
    def test_gap_below_one_monomer_diameter(self, junction_std0):
        net, units = junction_std0
        assert len(net.branch_list) > 0
        actin_diam = poly_diam(units[0].unit.vtp)
        for b in net.branch_list:
            daughter = net._pl[b.t_pmer_id]
            gap = points_distance(
                daughter.get_mmer_center(0), daughter.get_mmer_center(1)
            )
            assert gap < actin_diam


# ---------------------------------------------------------------------------
# The azimuth follows the mother's phase
# ---------------------------------------------------------------------------


class TestBranchAzimuthFollowsMotherPhase:
    """Two branch sites at different points on a mother's helical
    curve carry different ``frame`` values (``mother_frame`` in
    ``arp23/junction.py``); the complex's placement must follow that
    -- not draw a fresh, independent azimuth per branch.

    Grows a real mother fiber and branches at consecutive monomer
    indices, taking each ``Branch.frame`` from that monomer's own
    stored rotation, so the measurement runs through the whole
    production path. The complex's azimuth about the mother axis
    must then advance by the mother's helical twist per step
    (``360 * HX_MZ_LEN / period_from_twist(...)``, i.e. the derived
    step is exactly -166.62 degrees).

    A uniform, frame-independent draw gives an azimuth difference
    uncorrelated with the mother's phase; a ``gen_uni_s2_sample``
    draw would be exactly that, and would fail this. So would a
    stored rotation that omits the helical spin --
    the advance would read 0 at every index.
    """

    def test_complex_azimuth_advances_with_the_mother_phase(
        self, actin_params, registry
    ):
        net, fiber_units = _fresh_net(
            actin_params, registry, arp_tilt_std_deg=0.0
        )
        hp_astep = wrap_angle(
            360.0
            * actin_params["HX_MZ_LEN"]
            / period_from_twist(
                actin_params["HX_MZ_LEN"], actin_params["ACT_TWIST_DEG"]
            )
        )

        random.seed(3)
        mother = HelixFiber(
            fiber_units[0].unit.vtp,
            5000.0,
            period_from_twist(
                actin_params["HX_MZ_LEN"], actin_params["ACT_TWIST_DEG"]
            ),
            actin_params["HX_MZ_LEN"],
            (1300.0, 1300.0, 1300.0),
        )
        for _ in range(10):
            data = mother.gen_new_monomer(0.25, None, V_SIZE)
            if data is None:
                break
            mother.add_monomer(*data)
        assert mother.num_mmers >= 6

        rz = quat_to_mat(angle_axis_to_quat(ACT_LOCAL_AZIMUTH, 0.0, 0.0, 1.0))
        # pylint: disable=protected-access
        gen_branch_seed = net._NetHelixFiberB__gen_branch_seed

        azimuths, tangents = [], []
        for m_id in range(2, 6):
            anchor = np.asarray(mother.get_mmer_center(m_id))
            frame = (
                quat_to_mat(np.asarray(mother.get_mmer_rotation(m_id))) @ rz
            )
            branch = Branch(
                point=np.asarray(mother.get_monomer(m_id).center_mass),
                s_pmer_id=0,
                s_mmer_id=m_id,
                anchor=anchor,
                frame=frame,
            )
            _, _, _, arp_r, _ = gen_branch_seed(branch)
            tangent = np.asarray(mother.get_mmer_tangent(m_id), dtype=float)
            tangent = tangent / vector_module(tangent)
            offset = arp_r - anchor
            offset = offset - np.dot(offset, tangent) * tangent
            azimuths.append(offset / vector_module(offset))
            tangents.append(tangent)

        for i in range(len(azimuths) - 1):
            u_0, u_1, axis = azimuths[i], azimuths[i + 1], tangents[i]
            step = math.degrees(
                math.atan2(
                    float(np.dot(np.cross(u_0, u_1), axis)),
                    float(np.dot(u_0, u_1)),
                )
            )
            assert abs(wrap_angle(step - hp_astep)) < 1.0


# ---------------------------------------------------------------------------
# The seed's radial matches the fit
# ---------------------------------------------------------------------------


class TestSeedRadialMatchesDaughterFit:
    """Pins the daughter seed monomer's radial to the 7TPT fit.

    With a wrong decomposition axis in ``seed_azimuth_for_radial``,
    the seed monomer's stored radial would miss ``DAUGHTER_RADIAL``
    by up to 180 degrees.
    Builds the daughter ``HelixFiber`` the way ``NetHelixFiberB``
    does (``p0=seed_p, vz=seed_v, rot_rand=False, az0=az0``, no
    ``pre_mmer``, so the actin seed is monomer 0) and reads its
    stored rotation directly, rather than re-deriving it through
    ``seed_azimuth_for_radial`` again.
    """

    def test_seed_monomer_radial_and_tangent(self, actin_params, registry):
        fiber_units, _, _, _ = FlmsFactory.create(
            "actin",
            actin_params,
            V_SIZE,
            occ=actin_params["HX_PMER_OCC"],
            registry=registry,
        )

        anchor = np.asarray((120.0, -40.0, 65.0))
        frame = quat_to_mat(angle_axis_to_quat(53.0, 0.3, -0.7, 0.9))
        tilt_deg, tilt_phi = 5.0, 1.1
        pose = assemble_junction(anchor, frame, tilt_deg, tilt_phi)

        daughter = HelixFiber(
            fiber_units[0].unit.vtp,
            5000.0,
            period_from_twist(
                actin_params["HX_MZ_LEN"], actin_params["ACT_TWIST_DEG"]
            ),
            actin_params["HX_MZ_LEN"],
            pose.seed_p,
            vz=pose.seed_v,
            rot_rand=False,
            az0=pose.az0,
        )

        q_mmer0 = np.asarray(daughter.get_mmer_rotation(0))
        local_radial = rot_vect_quat(
            np.asarray((1.0, 0.0, 0.0)),
            angle_axis_to_quat(ACT_LOCAL_AZIMUTH, 0.0, 0.0, 1.0),
        )
        achieved_radial = rot_vect_quat(local_radial, q_mmer0)

        q_mj = quat_mult(
            angle_axis_to_quat(
                tilt_deg, math.cos(tilt_phi), math.sin(tilt_phi), 0.0
            ),
            rot_to_quat(frame),
        )
        expected_radial = rot_vect_quat(DAUGHTER_RADIAL, q_mj)
        np.testing.assert_allclose(achieved_radial, expected_radial, atol=1e-6)

        tangent = np.asarray(daughter.get_mmer_tangent(0), dtype=float)
        tangent_n = tangent / vector_module(tangent)
        seed_v_n = pose.seed_v / vector_module(pose.seed_v)
        assert np.dot(tangent_n, seed_v_n) > 1.0 - 1e-9


# ---------------------------------------------------------------------------
# The assembly tilt
# ---------------------------------------------------------------------------


class TestAssemblyTilt:
    def test_zero_std_gives_zero_tilt(self, junction_std0):
        net, _ = junction_std0
        assert len(net.branch_list) > 0
        tilts = _measure_tilts(net)
        assert np.all(tilts < 1e-6)

    def test_nonzero_std_gives_a_spread_of_tilts(self, actin_params, registry):
        tilts = []
        for seed in range(3):
            net, _ = _build_net(
                actin_params, registry, arp_tilt_std_deg=7.0, seed=seed
            )
            tilts.append(_measure_tilts(net))
        tilts = np.concatenate(tilts)
        assert len(tilts) >= 20

        # gen_arp_tilt_angle(std) is the actual source of the
        # tilt magnitude (NetHelixFiberB.__gen_branch_seed); cross-
        # checking against a fresh sample from that same call is
        # what this test can honestly assert -- the network's
        # end-to-end achieved tilt must match what its own generator
        # produces, both magnitude and spread.
        random.seed(999)
        gen = HxParamGenBranched()
        reference = np.array(
            [gen.gen_arp_tilt_angle(7.0) for _ in range(2000)]
        )
        assert tilts.mean() > 0.0
        assert tilts.std() > 0.0
        assert abs(tilts.mean() - reference.mean()) < 3.0
        assert abs(tilts.std() - reference.std()) < 3.0

    def test_complex_to_daughter_relationship_invariant_under_tilt(
        self, actin_params, registry
    ):
        """The complex and its daughter
        move together, so the distance between them is fixed
        regardless of the (random) tilt applied to the pair."""
        expected_gap = vector_module(DAUGHTER_SEED - ARP_POSE_T)
        for arp_tilt_std_deg, seed in ((0.0, 0), (7.0, 1)):
            net, _ = _build_net(
                actin_params,
                registry,
                arp_tilt_std_deg=arp_tilt_std_deg,
                seed=seed,
            )
            assert len(net.branch_list) > 0
            for b in net.branch_list:
                daughter = net._pl[b.t_pmer_id]
                gap = points_distance(
                    daughter.get_mmer_center(0), daughter.get_mmer_center(1)
                )
                assert abs(gap - expected_gap) < 1e-6


# ---------------------------------------------------------------------------
# Mixed-species bookkeeping
# ---------------------------------------------------------------------------


class TestMixedSpeciesBookkeeping:
    def test_monomer_0_is_arp23_rest_is_actin(self, junction_std7):
        net, _ = junction_std7
        assert len(net.branch_list) > 0
        for b in net.branch_list:
            daughter = net._pl[b.t_pmer_id]
            assert daughter.get_mmer_id(0) == 1
            assert daughter.get_mmer_code(0) == "arp23"
            for m_id in range(1, daughter.num_monomers):
                assert daughter.get_mmer_id(m_id) == 0
