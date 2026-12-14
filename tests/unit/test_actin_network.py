"""Unit tests for actin branch-junction geometry.

Covers the seed-direction contract of :class:`HelixFiber` and the
branch-site geometry of :class:`NetHelixFiberB`: a daughter fiber
leaves its mother at a prescribed angle, seeded off the mother's
axis rather than inside it.
"""

import math
import random

import numpy as np
import pytest
import vtk

from polnet.sample.filaments.actin import (
    HelixFiber,
    HxParamGenBranched,
    NetHelixFiberB,
)
from polnet.sample.filaments.actin.arp23.geom import (
    ARP_POSE_T,
    BRANCH_ANGLE_DEG,
)
from polnet.sample.polymers import OverlapTolerance
from polnet.utils.affine import vector_module

V_SIZE = 10.0

# Actin-like helix geometry (see data/in_flms/actin.flms).
HP_LEN, MZ_LEN = 51.7, 27.8
MIN_P_LEN = 17.7e4


# A stand-in subunit surface interdigitates more than the real
# decimated isosurface, so it needs a looser tolerance than the 0.25
# the pipeline ships.
OVER_TOL = 0.5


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


def _fiber(m_surf, vz, rot_rand=False, p0=(0.0, 0.0, 0.0)):
    return HelixFiber(
        m_surf,
        MIN_P_LEN,
        HP_LEN,
        MZ_LEN,
        p0,
        vz=vz,
        rot_rand=rot_rand,
    )


def _growth_dir(fiber):
    """Return the unit direction of the fiber's first growth step."""
    data = fiber.gen_new_monomer(over_tolerance=1.0)
    t = np.asarray(data[1], dtype=float)
    return t / vector_module(t)


# ---------------------------------------------------------------------------
# HelixFiber seed direction
# ---------------------------------------------------------------------------


class TestHelixFiberSeedDirection:
    """``vz`` must actually aim the fiber when ``rot_rand`` is False."""

    @pytest.mark.parametrize(
        "vz",
        [
            (0.0, 0.0, 1.0),
            (1.0, 0.0, 0.0),
            (0.0, 1.0, 0.0),
            (0.577, 0.577, 0.577),
            (-0.3, 0.8, -0.5),
        ],
    )
    def test_grows_along_vz(self, m_surf, vz):
        vz_u = np.asarray(vz, dtype=float)
        vz_u = vz_u / vector_module(vz_u)
        # One WLC step separates seed from measure, and its turn
        # angle is a random Rayleigh-ish draw (kappa =
        # MIN_P_LEN / MZ_LEN ~= 6367, sigma ~= 1 deg) -- seeded
        # for reproducibility, and 5 deg
        # comfortably covers its ~p99.9 tail (measured ~2.7 deg over
        # 20000 draws at this kappa).
        np.random.seed(0)
        got = _growth_dir(_fiber(m_surf, vz))
        ang = math.degrees(math.acos(np.clip(np.dot(vz_u, got), -1.0, 1.0)))
        assert ang < 5.0

    def test_antiparallel_vz_is_handled(self, m_surf):
        """vz opposite the un-referenced tangent has no unique axis."""
        np.random.seed(0)
        base = _growth_dir(_fiber(m_surf, (0.0, 1.0, 0.0)))
        np.random.seed(1)
        got = _growth_dir(_fiber(m_surf, -base))
        ang = math.degrees(math.acos(np.clip(np.dot(-base, got), -1.0, 1.0)))
        assert ang < 5.0

    def test_zero_vz_raises(self, m_surf):
        with pytest.raises(ValueError):
            _fiber(m_surf, (0.0, 0.0, 0.0))

    def test_rot_rand_ignores_vz(self, m_surf):
        """Random seeding must stay random regardless of vz."""
        random.seed(0)
        np.random.seed(0)
        a = _growth_dir(_fiber(m_surf, (0.0, 0.0, 1.0), rot_rand=True))
        np.random.seed(1)
        b = _growth_dir(_fiber(m_surf, (0.0, 0.0, 1.0), rot_rand=True))
        assert not np.allclose(a, b, atol=1e-3)


# ---------------------------------------------------------------------------
# OverlapTolerance routing
# ---------------------------------------------------------------------------


class TestGenNewMonomerToleranceRouting:
    """``gen_new_monomer`` must route ``.intra`` -- not ``.inter`` or
    ``.boundary`` -- to ``overlap_polymer``, the same-polymer test."""

    def test_routes_intra_field_to_overlap_polymer(self, m_surf, monkeypatch):
        fiber = _fiber(m_surf, vz=(0.0, 0.0, 1.0))
        captured = {}

        def fake_overlap_polymer(self, monomer, over_tolerance=0):
            captured["over_tolerance"] = over_tolerance
            return False

        monkeypatch.setattr(
            HelixFiber, "overlap_polymer", fake_overlap_polymer
        )
        tolerance = OverlapTolerance(intra=0.37, inter=0.6, boundary=0.9)
        data = fiber.gen_new_monomer(tolerance)
        assert data is not None
        assert captured["over_tolerance"] == pytest.approx(0.37)


# ---------------------------------------------------------------------------
# Branch angle sampling
# ---------------------------------------------------------------------------


class TestArpTiltSampling:
    def test_zero_std_gives_no_tilt(self):
        gen = HxParamGenBranched()
        assert gen.gen_arp_tilt_angle(0.0) == 0.0

    def test_half_normal_mean_and_spread(self):
        """The draw is the absolute value of a normal about zero, so
        its mean is ``std * sqrt(2 / pi)`` and its standard deviation
        ``std * sqrt(1 - 2 / pi)``."""
        random.seed(0)
        gen = HxParamGenBranched()
        vals = [gen.gen_arp_tilt_angle(7.0) for _ in range(4000)]
        assert all(v >= 0.0 for v in vals)
        assert abs(np.mean(vals) - 7.0 * math.sqrt(2.0 / math.pi)) < 0.5
        assert abs(np.std(vals) - 7.0 * math.sqrt(1.0 - 2.0 / math.pi)) < 0.5

    def test_stays_below_180(self):
        random.seed(0)
        gen = HxParamGenBranched()
        # A huge spread must still never reach 180 degrees.
        vals = [gen.gen_arp_tilt_angle(500.0) for _ in range(2000)]
        assert all(0.0 <= v < 180.0 for v in vals)
        assert max(vals) > 179.0


# ---------------------------------------------------------------------------
# Network-level junction geometry
# ---------------------------------------------------------------------------


def _net(m_surf, **kwargs):
    kw = dict(
        m_surf=m_surf,
        # No dedicated Arp2/3 template is needed to exercise the
        # assembly-tilt / seeding geometry this file covers, so the
        # same stand-in surface doubles as arp_surf (see
        # test_arp23_unit.py / test_arp23_junction.py for the real
        # unit backed by the 7tpt_arp23 template).
        arp_surf=m_surf,
        gen_hfib_params=HxParamGenBranched(),
        occ=2.0,
        min_p_len=MIN_P_LEN,
        hp_len=HP_LEN,
        mz_len=MZ_LEN,
        over_tolerance=OVER_TOL,
        b_prop=0.5,
        max_p_branch=5,
    )
    kw.update(kwargs)
    return NetHelixFiberB(
        voi=np.ones((200, 200, 200), dtype=bool), v_size=V_SIZE, **kw
    )


def _build(m_surf, seed, **kwargs):
    random.seed(seed)
    np.random.seed(seed)
    net = _net(m_surf, **kwargs)
    net.set_min_nmmer(30)
    net.build_network()
    return net


@pytest.fixture(scope="module")
def net_seed0(m_surf):
    return _build(m_surf, seed=0)


@pytest.fixture(scope="module")
def net_seed1(m_surf):
    return _build(m_surf, seed=1)


@pytest.fixture(scope="module")
def net_seed2(m_surf):
    return _build(m_surf, seed=2)


@pytest.fixture(scope="module")
def net_seed0_std0(m_surf):
    return _build(m_surf, seed=0, arp_tilt_std_deg=0.0)


class TestBranchNetworkValidation:
    """Validation of the constructor arguments. The branch geometry
    is the fitted BRANCH_ANGLE_DEG / DAUGHTER_SEED of arp23/geom.py,
    so ``arp_surf`` is the required branch argument."""

    def test_arp_surf_none_raises(self, m_surf):
        with pytest.raises(TypeError):
            _net(m_surf, arp_surf=None)

    @pytest.mark.parametrize("b_prop", [-0.1, 1.5])
    def test_b_prop_outside_unit_interval_raises(self, m_surf, b_prop):
        with pytest.raises(ValueError, match=r"b_prop must be in \[0, 1\]"):
            _net(m_surf, b_prop=b_prop)

    def test_b_prop_one_is_valid(self, m_surf):
        _net(m_surf, b_prop=1.0)


class TestSkeletonEndLabels:
    def test_label_count_mismatch_raises(self, m_surf, monkeypatch):
        """``get_skel`` writes one end label per skeleton point; a
        polymer that gives a different number of labels is an error."""
        net = _build(m_surf, seed=0, occ=0.05, b_prop=0, max_p_branch=0)
        assert net.num_pmers > 0
        net.get_skel()
        monkeypatch.setattr(
            net._pl[0], "end_labels", lambda: np.zeros(1, dtype=int)
        )
        with pytest.raises(RuntimeError, match="end labels"):
            net.get_skel()


@pytest.mark.slow
class TestBranchJunctionGeometry:
    """A daughter must leave its mother at the configured angle."""

    @staticmethod
    def _junction_angles(net):
        """Angle between the mother's tangent and the daughter's growth.

        The daughter's mmer_id 1 monomer (index 1, the actin seed --
        index 0 is the Arp2/3 complex) stores the growth direction
        the junction geometry computed, so its tangent -- rather than
        a position difference between two placed monomers -- is what
        matches ``BRANCH_ANGLE_DEG`` exactly under a zero assembly
        tilt.
        """
        angles = []
        for b in net.branch_list:
            mother = net._pl[b.s_pmer_id]
            daughter = net._pl[b.t_pmer_id]
            t_m = np.asarray(mother.get_mmer_tangent(b.s_mmer_id), dtype=float)
            t_m = t_m / vector_module(t_m)
            v = np.asarray(daughter.get_mmer_tangent(1), dtype=float)
            v = v / vector_module(v)
            angles.append(
                math.degrees(math.acos(np.clip(np.dot(t_m, v), -1.0, 1.0)))
            )
        return angles

    def test_junction_angle_matches_config(
        self, net_seed0, net_seed1, net_seed2
    ):
        """Measured mother/daughter angles track the fitted branch angle."""
        angles = []
        for net in (net_seed0, net_seed1, net_seed2):
            angles += self._junction_angles(net)
        assert len(angles) >= 10
        assert abs(np.mean(angles) - BRANCH_ANGLE_DEG) < 4.0

    def test_deterministic_angle_when_std_zero(self, net_seed0_std0):
        angles = self._junction_angles(net_seed0_std0)
        assert len(angles) > 0
        assert all(abs(a - BRANCH_ANGLE_DEG) < 2.0 for a in angles)

    def test_daughter_seeded_off_the_mother_axis(self, net_seed0_std0):
        """The Arp2/3 complex sits off the mother's axis by the
        fitted ARP_POSE_T offset, anchored at the on-axis point
        (Branch.anchor), not the surface centroid (Branch.point)."""
        net = net_seed0_std0
        assert len(net.branch_list) > 0
        for b in net.branch_list:
            start = net._pl[b.t_pmer_id].get_mmer_center(0)
            offset = float(np.linalg.norm(start - b.anchor))
            assert abs(offset - float(vector_module(ARP_POSE_T))) < 1e-6

    def test_no_duplicate_branch_records(
        self, net_seed0, net_seed1, net_seed2
    ):
        """Every entry of ``branch_list`` is a distinct Branch object
        with a distinct (mother, subunit, daughter) key."""
        for net in (net_seed0, net_seed1, net_seed2):
            ids = [id(b) for b in net.branch_list]
            assert len(ids) == len(set(ids))
            keys = [
                (b.s_pmer_id, b.s_mmer_id, b.t_pmer_id)
                for b in net.branch_list
            ]
            assert len(keys) == len(set(keys))

    def test_every_branch_target_is_a_real_polymer(self, net_seed0):
        net = net_seed0
        assert len(net.branch_list) > 0
        for b in net.branch_list:
            assert b.t_pmer_id is not None
            assert 0 <= b.t_pmer_id < len(net._pl)
            assert b.t_pmer_id != b.s_pmer_id


@pytest.mark.slow
class TestBranchSiteSelection:
    """A branch site is an actin subunit of the mother, never its
    Arp2/3 row."""

    @pytest.mark.parametrize("seed", range(6))
    def test_branch_site_is_never_the_arp23_row(self, m_surf, seed):
        """With seed 5 a site draw that does not start at
        ``first_actin`` puts a branch on row 0 of a daughter, the
        Arp2/3 complex."""
        net = _build(m_surf, seed=seed)
        assert len(net.branch_list) > 0
        for b in net.branch_list:
            mother = net._pl[b.s_pmer_id]
            assert b.s_mmer_id >= mother.first_actin, (
                f"seed {seed}: branch on polymer {b.s_pmer_id} "
                f"row {b.s_mmer_id} < first_actin {mother.first_actin}"
            )

    def test_daughters_do_host_branches(self, m_surf):
        """The exclusion removes one row, not the daughters: over the
        same seeds at least one branch still sits on a daughter."""
        on_daughter = 0
        for seed in range(6):
            net = _build(m_surf, seed=seed)
            daughters = {b.t_pmer_id for b in net.branch_list}
            on_daughter += sum(
                1 for b in net.branch_list if b.s_pmer_id in daughters
            )
        assert on_daughter > 0


class TestPersistenceLengthDraw:
    """``gen_persistence_length`` is fixed unless a spread is set."""

    def test_zero_scale_is_exact_and_draws_nothing(self):
        gen = HxParamGenBranched()
        np.random.seed(7)
        before = np.random.get_state()[1].copy()
        assert gen.gen_persistence_length(MIN_P_LEN) == MIN_P_LEN
        assert gen.gen_persistence_length(MIN_P_LEN, 0.0) == MIN_P_LEN
        assert np.array_equal(np.random.get_state()[1], before)

    def test_positive_scale_is_a_shifted_exponential(self):
        gen = HxParamGenBranched()
        np.random.seed(11)
        scale = 5.0e4
        draws = np.array(
            [gen.gen_persistence_length(MIN_P_LEN, scale) for _ in range(4000)]
        )
        assert draws.min() >= MIN_P_LEN
        assert abs(draws.mean() - (MIN_P_LEN + scale)) < 0.05 * scale
        assert abs(draws.std() - scale) < 0.05 * scale

    def test_network_rejects_negative_scale(self, m_surf):
        with pytest.raises(ValueError):
            _net(m_surf, p_len_scale=-1.0)

    def test_network_forwards_scale_to_the_draw(self, m_surf, monkeypatch):
        seen = []

        def _spy(self, min_p, scale=0.0):
            seen.append((min_p, scale))
            return min_p

        monkeypatch.setattr(HxParamGenBranched, "gen_persistence_length", _spy)
        random.seed(0)
        np.random.seed(0)
        net = _net(m_surf, p_len_scale=123.0, occ=0.2)
        net.set_min_nmmer(30)
        net.build_network()
        assert seen
        assert all(s == (MIN_P_LEN, 123.0) for s in seen)


def test_max_tries_caps_the_placement_attempts(m_surf):
    """A small ``max_tries`` stops the build with fewer filaments."""
    kw = dict(occ=50.0, b_prop=0, max_p_branch=0)
    few = _build(m_surf, 0, max_tries=3, **kw)
    many = _build(m_surf, 0, max_tries=12, **kw)
    assert few.tries_used == 3 and many.tries_used == 12
    assert len(few.pmers_list) < len(many.pmers_list)
    with pytest.raises(ValueError):
        _net(m_surf, max_tries=0)
