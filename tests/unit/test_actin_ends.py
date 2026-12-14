"""Filament polarity.

Covers the pin of the convention to the 8F8P PDB coordinates, the pure
:mod:`~polnet.sample.filaments.actin.ends.polarity` API
(:class:`EndSite`, :func:`end_sites`, :func:`end_labels`), the
:class:`~polnet.sample.filaments.actin.filament.HelixFiber`
``barbed_site`` / ``pointed_site`` / ``end_labels`` surface on both a
seeded fiber and a branch daughter, the daughter-grows-towards-the-
barbed-end fact already fitted into ``arp23/geom.py``, and the
``act_end`` array ``NetHelixFiberB.get_skel`` adds to the skeleton.
"""

import random
from pathlib import Path

import numpy as np
import pytest

from polnet.sample.filaments.actin.arp23.geom import DAUGHTER_AXIS
from polnet.sample.filaments.actin.ends.polarity import (
    ACT_END_STR,
    END_BARBED,
    END_INTERIOR,
    END_POINTED,
    END_POINTED_ARP,
    EndSite,
    end_labels,
    end_sites,
)
from polnet.sample.filaments.actin.factory import load_actin_subunit
from polnet.sample.filaments.actin.filament import HelixFiber
from polnet.sample.filaments.actin.rules import period_from_twist
from polnet.sample.filaments.flms_factory import FlmsFactory
from polnet.utils.affine import rot_vect_quat
from tests.conftest import ACTIN_PARAMS

REPO_ROOT = Path(__file__).resolve().parents[2]
PDB_PATH = REPO_ROOT / "data" / "templates" / "pdbs" / "8f8p_monomer.pdb"

V_SIZE = 10.0


# ---------------------------------------------------------------------------
# a. The convention is a measured fact: pin it to the 8F8P PDB (chain C,
#    as the actin template pdbs/8f8p_monomer.pdb holds it).
# ---------------------------------------------------------------------------


def _parse_chain_c_ca(pdb_path):
    """Fixed-column parse of chain C's CA atoms (no Biopython).

    Returns:
        dict[int, numpy.ndarray]: residue number -> (x, y, z).
    """
    ca = {}
    with open(pdb_path) as fh:
        for line in fh:
            if not line.startswith("ATOM  "):
                continue
            if line[12:16].strip() != "CA":
                continue
            if line[21] != "C":
                continue
            resnum = int(line[22:26])
            xyz = (
                float(line[30:38]),
                float(line[38:46]),
                float(line[46:54]),
            )
            ca[resnum] = np.asarray(xyz)
    return ca


def _subdomain_z_centroid(ca, centroid, ranges):
    """Mean z of the CA atoms whose residue number falls in ranges,
    relative to ``centroid``."""
    pts = [ca[r] for r in ca if any(lo <= r <= hi for lo, hi in ranges)]
    pts = np.asarray(pts)
    return float((pts.mean(axis=0) - centroid)[2])


@pytest.fixture(scope="class")
def subdomain_z(request):
    if not PDB_PATH.exists():
        pytest.skip(f"{PDB_PATH} not found")
    ca = _parse_chain_c_ca(PDB_PATH)
    centroid = np.asarray(list(ca.values())).mean(axis=0)
    return {
        "SD1": _subdomain_z_centroid(ca, centroid, request.cls.SD1),
        "SD2": _subdomain_z_centroid(ca, centroid, request.cls.SD2),
        "SD3": _subdomain_z_centroid(ca, centroid, request.cls.SD3),
        "SD4": _subdomain_z_centroid(ca, centroid, request.cls.SD4),
    }


class TestPolarityPinnedToPDB:
    """SD2 and SD4 face the pointed end (z < 0 of the
    subunit centroid), SD1 and SD3 face the barbed end (z > 0)."""

    SD1 = ((1, 32), (70, 144), (338, 375))
    SD2 = ((33, 69),)
    SD3 = ((145, 180), (270, 337))
    SD4 = ((181, 269),)

    EXPECTED = {"SD1": 3.7, "SD2": -22.4, "SD3": 12.5, "SD4": -11.3}

    def test_sd2_and_sd4_face_the_pointed_end(self, subdomain_z):
        assert subdomain_z["SD2"] < 0
        assert subdomain_z["SD4"] < 0

    def test_sd1_and_sd3_face_the_barbed_end(self, subdomain_z):
        assert subdomain_z["SD1"] > 0
        assert subdomain_z["SD3"] > 0

    def test_matches_the_measured_table_within_1_angstrom(self, subdomain_z):
        for name, expected in self.EXPECTED.items():
            assert abs(subdomain_z[name] - expected) < 1.0


# ---------------------------------------------------------------------------
# b. end_sites / end_labels, pure, synthetic arrays.
# ---------------------------------------------------------------------------


def _straight_arrays(n):
    """n monomers stacked along +z 1 A apart, all unit quats."""
    centres = np.stack([np.asarray((0.0, 0.0, float(i))) for i in range(n)])
    quats = np.tile(np.asarray((1.0, 0.0, 0.0, 0.0)), (n, 1))
    return centres, quats


class TestEndSitesSynthetic:
    def test_indices_and_kinds(self):
        centres, quats = _straight_arrays(5)
        barbed, pointed = end_sites(centres, quats, first_actin=0)
        assert isinstance(barbed, EndSite)
        assert isinstance(pointed, EndSite)
        assert barbed.kind == "barbed"
        assert pointed.kind == "pointed"
        np.testing.assert_allclose(barbed.point, centres[-1])
        np.testing.assert_allclose(pointed.point, centres[0])
        assert barbed.occupied is False
        assert pointed.occupied is False

    def test_daughter_pointed_end_is_occupied(self):
        centres, quats = _straight_arrays(5)
        barbed, pointed = end_sites(centres, quats, first_actin=1)
        np.testing.assert_allclose(pointed.point, centres[1])
        assert pointed.occupied is True
        assert barbed.occupied is False

    def test_axis_is_r_q_ez(self):
        centres, quats = _straight_arrays(3)
        quats[-1] = np.asarray((0.7071067812, 0.7071067812, 0.0, 0.0))
        barbed, _ = end_sites(centres, quats, first_actin=0)
        expected = rot_vect_quat(np.asarray((0.0, 0.0, 1.0)), quats[-1])
        np.testing.assert_allclose(barbed.axis, expected, atol=1e-9)

    def test_returns_copies_not_views(self):
        centres, quats = _straight_arrays(3)
        barbed, _ = end_sites(centres, quats, first_actin=0)
        barbed.point[0] = 999.0
        assert centres[-1][0] != 999.0

    def test_rejects_bad_centres_shape(self):
        with pytest.raises(ValueError):
            end_sites(np.zeros((5, 2)), np.zeros((5, 4)), first_actin=0)

    def test_rejects_bad_quats_shape(self):
        with pytest.raises(ValueError):
            end_sites(np.zeros((5, 3)), np.zeros((5, 3)), first_actin=0)

    def test_rejects_first_actin_out_of_range(self):
        with pytest.raises(ValueError):
            end_sites(np.zeros((3, 3)), np.zeros((3, 4)), first_actin=3)

    def test_rejects_negative_first_actin(self):
        with pytest.raises(ValueError):
            end_sites(np.zeros((3, 3)), np.zeros((3, 4)), first_actin=-1)


class TestEndLabelsSynthetic:
    def test_seeded_filament(self):
        labels = end_labels(5, first_actin=0)
        assert labels.dtype == np.int32
        np.testing.assert_array_equal(labels, [2, 0, 0, 0, 1])

    def test_branch_daughter(self):
        labels = end_labels(5, first_actin=1)
        np.testing.assert_array_equal(labels, [0, 3, 0, 0, 1])

    def test_single_actin_row_is_barbed(self):
        # A lone actin unit: growth is what defines the barbed end.
        np.testing.assert_array_equal(end_labels(1, first_actin=0), [1])
        np.testing.assert_array_equal(end_labels(2, first_actin=1), [0, 1])

    def test_rejects_out_of_range_first_actin(self):
        with pytest.raises(ValueError):
            end_labels(2, first_actin=2)
        with pytest.raises(ValueError):
            end_labels(2, first_actin=-1)


# ---------------------------------------------------------------------------
# c. A grown, seeded HelixFiber (first_actin == 0).
# ---------------------------------------------------------------------------


@pytest.fixture
def grown_fiber(actin_params, registry):
    subunit = load_actin_subunit(actin_params, V_SIZE, registry)
    mz_len = actin_params["HX_MZ_LEN"]
    hp_len = period_from_twist(mz_len, actin_params["ACT_TWIST_DEG"])
    fiber = HelixFiber(
        subunit.vtp,
        actin_params["HX_MIN_P_LEN"],
        hp_len,
        mz_len,
        (0, 0, 0),
        vz=(0, 0, 1),
        rot_rand=False,
    )
    for _ in range(8):
        data = fiber.gen_new_monomer(over_tolerance=1.0)
        assert data is not None
        fiber.add_monomer(*data)
    return fiber


class TestSeededFiberEnds:
    def test_first_actin_is_zero(self, grown_fiber):
        assert grown_fiber.first_actin == 0

    def test_barbed_site_is_the_last_row(self, grown_fiber):
        last = grown_fiber.num_mmers - 1
        np.testing.assert_allclose(
            grown_fiber.barbed_site.point,
            np.asarray(grown_fiber.get_mmer_center(last)),
        )

    def test_pointed_site_is_row_zero(self, grown_fiber):
        np.testing.assert_allclose(
            grown_fiber.pointed_site.point,
            np.asarray(grown_fiber.get_mmer_center(0)),
        )
        assert grown_fiber.pointed_site.occupied is False

    def test_barbed_axis_parallel_to_stored_tangent(self, grown_fiber):
        last = grown_fiber.num_mmers - 1
        tangent = np.asarray(grown_fiber.get_mmer_tangent(last), dtype=float)
        tangent = tangent / np.linalg.norm(tangent)
        assert np.dot(grown_fiber.barbed_site.axis, tangent) > 0.999

    def test_end_labels_has_one_barbed_one_pointed_no_arp(self, grown_fiber):
        labels = grown_fiber.end_labels()
        assert (labels == END_BARBED).sum() == 1
        assert (labels == END_POINTED).sum() == 1
        assert (labels == END_POINTED_ARP).sum() == 0


# ---------------------------------------------------------------------------
# d. A branched net: daughters report first_actin == 1, occupied
#    pointed ends; mothers keep the seeded-fiber pattern.
# ---------------------------------------------------------------------------


def _build_branched_net(actin_params, registry, seed, a_bprop=1.0):
    random.seed(seed)
    np.random.seed(seed)
    params = dict(actin_params)
    params["ACT_ARP_TILT_STD_DEG"] = 0.0
    params["A_BPROP"] = a_bprop
    _, _, NetworkCls, net_kwargs = FlmsFactory.create(
        "actin",
        params,
        V_SIZE,
        occ=params["HX_PMER_OCC"],
        registry=registry,
    )
    net = NetworkCls(
        voi=np.ones((200, 200, 200), dtype=bool),
        v_size=V_SIZE,
        **net_kwargs,
    )
    net.set_min_nmmer(params["HX_MIN_NMMER"])
    net.build_network()
    return net


@pytest.fixture(scope="module")
def branched_net(registry):
    net = _build_branched_net(dict(ACTIN_PARAMS), registry, seed=0)
    assert len(net.branch_list) > 0
    return net


class TestBranchedNetPolarity:
    def test_daughters_and_mothers(self, branched_net):
        n_daughters, n_mothers = 0, 0
        for pol in branched_net._pl:
            labels = pol.end_labels()
            if pol.get_mmer_id(0) == 1:
                n_daughters += 1
                assert pol.first_actin == 1
                assert pol.pointed_site.occupied is True
                assert (labels == END_BARBED).sum() == 1
                assert (labels == END_POINTED_ARP).sum() == 1
                assert (labels == END_POINTED).sum() == 0
            else:
                n_mothers += 1
                assert pol.first_actin == 0
                assert pol.pointed_site.occupied is False
                assert (labels == END_BARBED).sum() == 1
                assert (labels == END_POINTED).sum() == 1
        assert n_daughters > 0
        assert n_mothers > 0


# ---------------------------------------------------------------------------
# e. Daughters grow towards the mother's barbed end (7TPT fit).
# ---------------------------------------------------------------------------


def test_daughter_axis_points_towards_the_mothers_barbed_end():
    assert DAUGHTER_AXIS[2] > 0


# ---------------------------------------------------------------------------
# f. get_skel carries the act_end point array.
# ---------------------------------------------------------------------------


class TestSkeletonActEndArray:
    def test_counts_match_the_polymer_count(self, branched_net):
        n_pol = len(branched_net._pl)
        skel = branched_net.get_skel()
        arr = skel.GetPointData().GetArray(ACT_END_STR)
        assert arr is not None
        vals = np.asarray(
            [arr.GetTuple1(i) for i in range(arr.GetNumberOfTuples())]
        )
        assert (vals == END_BARBED).sum() == n_pol
        assert (
            (vals == END_POINTED) | (vals == END_POINTED_ARP)
        ).sum() == n_pol

    def test_sphere_glyphs_fill_interior_only(self, branched_net):
        skel = branched_net.get_skel(verts_rad=5.0)
        arr = skel.GetPointData().GetArray(ACT_END_STR)
        assert arr is not None
        vals = np.asarray(
            [arr.GetTuple1(i) for i in range(arr.GetNumberOfTuples())]
        )
        assert np.all(vals == END_INTERIOR)
