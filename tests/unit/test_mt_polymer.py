"""Unit tests for MTPolymer: full-lattice microtubule as a Polymer.

Tests under the ``Polymer`` contract live in
``test_tubule_polymer_contract.py``; this file keeps only the
MT-only tests (curl, ``p0_does_not_affect_rotations``, the
per-PF index tests, and the real-tubulin smoke tests).
"""

import numpy as np
import pytest
import vtk

from polnet.sample.filaments.mt import (
    Jitter,
    MTBend,
    MTDimer,
    MTLatticeParams,
    MTPolymer,
    PFCurl,
    mt_transforms,
)
from polnet.sample.polymers import Monomer, Polymer
from polnet.templates import cache as template_cache
from polnet.utils.affine import quat_to_mat
from polnet.utils.poly import poly_diam, poly_volume
from polnet.utils.utils import (
    ENCLOSED_VOL_FIELD_STR,
    poly_recorded_volume,
)
from tests.conftest import mt_dimer_blob

# ---------------------------------------------------------------------------
# Fixtures
# ---------------------------------------------------------------------------


@pytest.fixture(scope="module")
def dimer():
    blob = mt_dimer_blob(shape=(32, 32, 64), sigma=(4.0, 4.0, 10.0))
    return MTDimer(tomo=blob, v_size=5.0, mmer_iso=0.3)


@pytest.fixture
def small_lattice():
    return MTLatticeParams(
        n_pf=6,
        start=3,
        mon_len=40.0,
        mon_width=50.0,
        st_pitch=float("inf"),
        st_hand=0,
    )


# ---------------------------------------------------------------------------
# Construction & validation
# ---------------------------------------------------------------------------


class TestConstructValidation:
    def test_rejects_wrong_curl_length(self, dimer, small_lattice):
        with pytest.raises(ValueError):
            MTPolymer(
                dimer,
                small_lattice,
                n_dimers=4,
                curl_per_pf=[PFCurl()] * (small_lattice.n_pf - 1),
            )

    def test_accepts_matching_curl_length(self, dimer, small_lattice):
        poly = MTPolymer(
            dimer,
            small_lattice,
            n_dimers=4,
            curl_per_pf=[PFCurl()] * small_lattice.n_pf,
        )
        assert poly.num_mmers == small_lattice.n_pf * 4


# ---------------------------------------------------------------------------
# Monomer count and index arrays
# ---------------------------------------------------------------------------


class TestCounts:
    def test_num_mmers_is_n_pf_times_n_dimers(self, dimer, small_lattice):
        poly = MTPolymer(dimer, small_lattice, n_dimers=5)
        assert poly.num_mmers == small_lattice.n_pf * 5

    def test_pf_indices_shape(self, dimer, small_lattice):
        poly = MTPolymer(dimer, small_lattice, n_dimers=4)
        assert poly.pf_indices.shape == (small_lattice.n_pf * 4,)

    def test_dimer_indices_shape(self, dimer, small_lattice):
        poly = MTPolymer(dimer, small_lattice, n_dimers=4)
        assert poly.dimer_indices.shape == (small_lattice.n_pf * 4,)

    def test_pf_indices_cover_all_pfs(self, dimer, small_lattice):
        poly = MTPolymer(dimer, small_lattice, n_dimers=4)
        assert set(np.unique(poly.pf_indices).tolist()) == set(
            range(small_lattice.n_pf)
        )


# ---------------------------------------------------------------------------
# Translation and rotation of the whole lattice
# ---------------------------------------------------------------------------


class TestBaseTransform:
    def test_p0_does_not_affect_rotations(self, dimer, small_lattice):
        a = MTPolymer(dimer, small_lattice, n_dimers=3)
        b = MTPolymer(dimer, small_lattice, n_dimers=3, p0=(10.0, 0.0, 0.0))
        for k in range(a.num_mmers):
            np.testing.assert_allclose(
                a.get_mmer_rotation(k),
                b.get_mmer_rotation(k),
                atol=1e-10,
            )


# ---------------------------------------------------------------------------
# lattice_to_world
# ---------------------------------------------------------------------------


class TestLatticeToWorld:
    def test_identity_when_no_p0_no_base_q_no_bend(self, dimer, small_lattice):
        poly = MTPolymer(dimer, small_lattice, n_dimers=3)
        positions = np.array([[0.0, 0.0, 0.0], [12.0, -7.0, 25.0]])
        rotations = np.stack([np.eye(3), np.eye(3)])
        pos_w, rot_w = poly.lattice_to_world(positions, rotations)
        np.testing.assert_array_equal(pos_w, positions)
        np.testing.assert_array_equal(rot_w, rotations)

    def test_matches_manual_rigid_transform(self, dimer, small_lattice):
        p0 = np.array([100.0, -50.0, 30.0])
        base_q = np.array([0.5, 0.5, 0.5, 0.5])  # a 120-deg axis rotation
        poly = MTPolymer(
            dimer, small_lattice, n_dimers=3, p0=p0, base_q=base_q
        )
        rng = np.random.default_rng(0)
        positions = rng.normal(size=(4, 3))
        # A handful of distinct rotations, built from random quaternions.
        qs = rng.normal(size=(4, 4))
        qs /= np.linalg.norm(qs, axis=1, keepdims=True)
        rotations = np.stack([quat_to_mat(q) for q in qs])

        pos_w, rot_w = poly.lattice_to_world(positions, rotations)

        base_R = np.asarray(quat_to_mat(base_q / np.linalg.norm(base_q)))
        expected_pos = np.stack([p0 + base_R @ p for p in positions])
        expected_rot = np.stack([base_R @ R for R in rotations])
        np.testing.assert_allclose(pos_w, expected_pos, atol=1e-10)
        np.testing.assert_allclose(rot_w, expected_rot, atol=1e-10)

    def test_bend_matches_bent_polymer_build(self, dimer, small_lattice):
        # The straight-lattice (pre-bend) dimer poses from mt_transforms,
        # carried through lattice_to_world with the same bend, must
        # reproduce a polymer built with that bend directly.
        n = 6
        bend = MTBend(
            kappa_max=1.0 / 3000.0, phi=0.4, onset_arc=0.0, ramp_length=200.0
        )
        p0 = np.array([10.0, 20.0, -5.0])
        base_q = np.array([1.0, 0.3, -0.2, 0.1])

        straight_pos, straight_rot, _, _ = mt_transforms(
            small_lattice, n_dimers=n
        )
        poly = MTPolymer(
            dimer,
            small_lattice,
            n_dimers=n,
            p0=p0,
            base_q=base_q,
            bend=bend,
        )
        pos_w, rot_w = poly.lattice_to_world(straight_pos, straight_rot)

        for k in range(poly.num_mmers):
            np.testing.assert_allclose(
                pos_w[k], poly.get_mmer_center(k), atol=1e-9
            )
            expected_R = quat_to_mat(poly.get_mmer_rotation(k))
            np.testing.assert_allclose(rot_w[k], expected_R, atol=1e-9)

    def test_rejects_bad_positions_shape(self, dimer, small_lattice):
        poly = MTPolymer(dimer, small_lattice, n_dimers=3)
        with pytest.raises(ValueError):
            poly.lattice_to_world(np.zeros((3, 2)), np.stack([np.eye(3)] * 3))

    def test_rejects_mismatched_rotations_shape(self, dimer, small_lattice):
        poly = MTPolymer(dimer, small_lattice, n_dimers=3)
        with pytest.raises(ValueError):
            poly.lattice_to_world(np.zeros((3, 3)), np.stack([np.eye(3)] * 2))


# ---------------------------------------------------------------------------
# Lattice disorder (jitter)
# ---------------------------------------------------------------------------


class TestJitter:
    def _anchors(self, poly):
        return np.stack(
            [poly.get_mmer_center(k) for k in range(poly.num_mmers)]
        )

    def test_jitter_none_matches_unperturbed(self, dimer, small_lattice):
        a = MTPolymer(dimer, small_lattice, n_dimers=4)
        b = MTPolymer(dimer, small_lattice, n_dimers=4, jitter=None)
        np.testing.assert_array_equal(self._anchors(a), self._anchors(b))

    def test_inactive_jitter_matches_unperturbed(self, dimer, small_lattice):
        a = MTPolymer(dimer, small_lattice, n_dimers=4)
        b = MTPolymer(
            dimer, small_lattice, n_dimers=4, jitter=Jitter(0.0, 0.0)
        )
        np.testing.assert_array_equal(self._anchors(a), self._anchors(b))

    def test_active_jitter_changes_anchors_but_not_indices(
        self, dimer, small_lattice
    ):
        np.random.seed(0)
        plain = MTPolymer(dimer, small_lattice, n_dimers=4)
        np.random.seed(0)
        jittered = MTPolymer(
            dimer,
            small_lattice,
            n_dimers=4,
            jitter=Jitter(sigma_trans_A=2.0, sigma_rot_deg=2.0),
        )
        assert not np.allclose(self._anchors(plain), self._anchors(jittered))
        assert jittered.num_mmers == plain.num_mmers
        np.testing.assert_array_equal(jittered.pf_indices, plain.pf_indices)
        np.testing.assert_array_equal(
            jittered.dimer_indices, plain.dimer_indices
        )

    def test_rejects_wrong_jitter_type(self, dimer, small_lattice):
        with pytest.raises(TypeError, match="jitter"):
            MTPolymer(dimer, small_lattice, n_dimers=3, jitter="not-a-jitter")

    def test_jitter_property_roundtrip(self, dimer, small_lattice):
        j = Jitter(sigma_trans_A=1.0, sigma_rot_deg=1.0)
        poly = MTPolymer(dimer, small_lattice, n_dimers=3, jitter=j)
        assert poly.jitter is j

    def test_same_seed_gives_same_jittered_build(self, dimer, small_lattice):
        j = Jitter(sigma_trans_A=1.5, sigma_rot_deg=1.5)
        np.random.seed(42)
        a = MTPolymer(dimer, small_lattice, n_dimers=4, jitter=j)
        np.random.seed(42)
        b = MTPolymer(dimer, small_lattice, n_dimers=4, jitter=j)
        np.testing.assert_array_equal(self._anchors(a), self._anchors(b))


# ---------------------------------------------------------------------------
# Per-PF skeleton
# ---------------------------------------------------------------------------


class TestSkeleton:
    def test_one_polyline_per_pf(self, dimer, small_lattice):
        poly = MTPolymer(dimer, small_lattice, n_dimers=5)
        skel = poly.get_skel()
        assert skel.GetLines().GetNumberOfCells() == small_lattice.n_pf

    @staticmethod
    def _line_point_counts(skel):
        lines = skel.GetLines()
        lines.InitTraversal()
        id_list = vtk.vtkIdList()
        counts = []
        while lines.GetNextCell(id_list):
            counts.append(id_list.GetNumberOfIds())
        return counts

    def test_ragged_end_still_one_polyline_per_pf(self, dimer, small_lattice):
        n_seq = [5, 3, 4, 5, 2, 6]
        poly = MTPolymer(dimer, small_lattice, n_dimers=n_seq)
        skel = poly.get_skel()
        assert skel.GetLines().GetNumberOfCells() == small_lattice.n_pf
        assert sorted(self._line_point_counts(skel)) == sorted(n_seq)

    def test_interior_hole_splits_pf_into_two_polylines(
        self, dimer, small_lattice
    ):
        n = 6
        mask = np.ones((small_lattice.n_pf, n), dtype=bool)
        mask[0, 3] = False  # PF 0: sites 0,1,2 | 4,5 (hole at 3).
        poly = MTPolymer(dimer, small_lattice, n_dimers=n, site_mask=mask)
        skel = poly.get_skel()
        # The other n_pf - 1 PFs are unbroken (one line each); PF 0
        # splits into two.
        assert skel.GetLines().GetNumberOfCells() == small_lattice.n_pf + 1
        counts = self._line_point_counts(skel)
        assert 3 in counts and 2 in counts


# ---------------------------------------------------------------------------
# Per-PF lengths and site mask
# ---------------------------------------------------------------------------


class TestPerPFLengthsAndSiteMask:
    def test_per_pf_count_matches_sequence(self, dimer, small_lattice):
        n_seq = [5, 3, 4, 5, 2, 6]
        poly = MTPolymer(dimer, small_lattice, n_dimers=n_seq)
        np.testing.assert_array_equal(poly.n_dimers_per_pf, n_seq)
        assert poly.num_mmers == sum(n_seq)

    def test_site_mask_shape_and_true_count(self, dimer, small_lattice):
        n_seq = [5, 3, 4, 5, 2, 6]
        poly = MTPolymer(dimer, small_lattice, n_dimers=n_seq)
        assert poly.site_mask.shape == (small_lattice.n_pf, max(n_seq))
        assert int(poly.site_mask.sum()) == poly.num_mmers

    def test_site_mask_with_hole(self, dimer, small_lattice):
        n = 5
        mask = np.ones((small_lattice.n_pf, n), dtype=bool)
        mask[2, 2] = False
        poly = MTPolymer(dimer, small_lattice, n_dimers=n, site_mask=mask)
        assert poly.num_mmers == small_lattice.n_pf * n - 1
        assert int(poly.site_mask.sum()) == poly.num_mmers
        np.testing.assert_array_equal(poly.site_mask, mask)


# ---------------------------------------------------------------------------
# Cached volume with a site mask
# ---------------------------------------------------------------------------


class TestVolWithSiteMask:
    def test_vol_equals_monomer_count_times_dimer_volume(
        self, dimer, small_lattice
    ):
        n = 6
        mask = np.ones((small_lattice.n_pf, n), dtype=bool)
        mask[1, 2] = False
        mask[3, 5] = False
        poly = MTPolymer(dimer, small_lattice, n_dimers=n, site_mask=mask)
        expected = poly_recorded_volume(dimer.vtp) * poly.num_mmers
        assert poly.vol == pytest.approx(expected, rel=1e-12)


# ---------------------------------------------------------------------------
# Which volume the polymer adds up
# ---------------------------------------------------------------------------


class TestVolIsTheEnclosedVolume:
    """The dimer surface is decimated, hence open.

    Measuring it gives a biased volume; the volume the dimer encloses
    is recorded on the surface, and that is the one the polymer reads.
    """

    def test_vol_is_the_recorded_volume_not_the_measured_one(
        self, dimer, small_lattice
    ):
        recorded = poly_recorded_volume(dimer.vtp)
        measured = poly_volume(dimer.vtp)
        assert recorded is not None
        # The fixture tells the two apart.
        assert abs(measured - recorded) > 1e-3 * recorded
        poly = MTPolymer(dimer, small_lattice, n_dimers=4)
        assert poly.vol == pytest.approx(recorded * poly.num_mmers, rel=1e-12)

    def test_vol_equals_the_sum_over_the_monomers(self, dimer, small_lattice):
        poly = MTPolymer(dimer, small_lattice, n_dimers=3)
        m, r, q = _posed_decoration(poly, 4, dimer)
        poly.add_decoration(4, m, mmer_id=1)
        m, r, q = _posed_lumen(dimer, r=(1.0, 2.0, 3.0))
        poly.add_lumen(r, q, m, mmer_id=2)
        assert poly.vol == pytest.approx(Polymer.vol.fget(poly), rel=1e-12)

    def test_surface_without_record_is_measured(self, small_lattice):
        blob = mt_dimer_blob(shape=(32, 32, 64), sigma=(4.0, 4.0, 10.0))
        bare = MTDimer(tomo=blob, v_size=5.0, mmer_iso=0.3)
        bare.vtp.GetFieldData().RemoveArray(ENCLOSED_VOL_FIELD_STR)
        assert poly_recorded_volume(bare.vtp) is None
        poly = MTPolymer(bare, small_lattice, n_dimers=4)
        expected = poly_volume(bare.vtp) * poly.num_mmers
        assert poly.vol == pytest.approx(expected, rel=1e-12)


# ---------------------------------------------------------------------------
# Jitter on a masked build
# ---------------------------------------------------------------------------


class TestJitterWithSiteMask:
    def test_jitter_keeps_num_mmers_and_indices(self, dimer, small_lattice):
        n = 6
        mask = np.ones((small_lattice.n_pf, n), dtype=bool)
        mask[2, 3] = False
        np.random.seed(0)
        plain = MTPolymer(dimer, small_lattice, n_dimers=n, site_mask=mask)
        np.random.seed(0)
        jittered = MTPolymer(
            dimer,
            small_lattice,
            n_dimers=n,
            site_mask=mask,
            jitter=Jitter(sigma_trans_A=2.0, sigma_rot_deg=2.0),
        )
        assert jittered.num_mmers == plain.num_mmers
        np.testing.assert_array_equal(jittered.pf_indices, plain.pf_indices)
        np.testing.assert_array_equal(
            jittered.dimer_indices, plain.dimer_indices
        )


# ---------------------------------------------------------------------------
# Decorations (add_decoration)
# ---------------------------------------------------------------------------


def _posed_decoration(poly, k, dimer, mmer_diam=None):
    """Build a Monomer posed at lattice site ``k``'s own pose.

    Stands in for what ``decorations.decorate.decorate_polymer``
    builds; reuses ``dimer.vtp`` as the decoration surface since
    ``add_decoration`` does not inspect it.
    """
    r = poly.get_mmer_center(k).copy()
    q = poly.get_mmer_rotation(k).copy()
    m = Monomer(dimer.vtp, poly_diam(dimer.vtp))
    m.rotate_q(q)
    m.translate(r)
    return m, r, q


class TestAddDecoration:
    def test_grows_num_mmers_and_marks_pf_dim_minus_one(
        self, dimer, small_lattice
    ):
        poly = MTPolymer(dimer, small_lattice, n_dimers=3)
        n0 = poly.num_mmers
        m, r, q = _posed_decoration(poly, 2, dimer)
        poly.add_decoration(2, m, mmer_id=1, code="deco")
        assert poly.num_mmers == n0 + 1
        assert poly.pf_indices[-1] == -1
        assert poly.dimer_indices[-1] == -1

    def test_decoration_indices_and_num_lattice_mmers(
        self, dimer, small_lattice
    ):
        poly = MTPolymer(dimer, small_lattice, n_dimers=3)
        n0 = poly.num_mmers
        m, r, q = _posed_decoration(poly, 0, dimer)
        poly.add_decoration(0, m, mmer_id=1)
        np.testing.assert_array_equal(poly.decoration_indices, [n0])
        assert poly.num_lattice_mmers == n0

    def test_vol_grows_by_monomer_volume(self, dimer, small_lattice):
        poly = MTPolymer(dimer, small_lattice, n_dimers=3)
        vol0 = poly.vol
        m, r, q = _posed_decoration(poly, 4, dimer)
        poly.add_decoration(4, m, mmer_id=1)
        assert poly.vol == pytest.approx(vol0 + m.vol, rel=1e-12)
        assert m.vol == poly_recorded_volume(dimer.vtp)

    def test_get_skel_line_count_unchanged(self, dimer, small_lattice):
        poly = MTPolymer(dimer, small_lattice, n_dimers=3)
        n_lines0 = poly.get_skel().GetNumberOfLines()
        m, r, q = _posed_decoration(poly, 5, dimer)
        poly.add_decoration(5, m, mmer_id=1)
        assert poly.get_skel().GetNumberOfLines() == n_lines0

    def test_center_and_id_match_site(self, dimer, small_lattice):
        poly = MTPolymer(dimer, small_lattice, n_dimers=3)
        n0 = poly.num_mmers
        m, r, q = _posed_decoration(poly, 3, dimer)
        poly.add_decoration(3, m, mmer_id=7)
        np.testing.assert_array_equal(poly.get_mmer_center(n0), r)
        assert poly.get_mmer_id(n0) == 7

    def test_bad_k_raises_index_error(self, dimer, small_lattice):
        poly = MTPolymer(dimer, small_lattice, n_dimers=3)
        m, r, q = _posed_decoration(poly, 0, dimer)
        with pytest.raises(IndexError):
            poly.add_decoration(poly.num_mmers, m, mmer_id=1)
        with pytest.raises(IndexError):
            poly.add_decoration(-1, m, mmer_id=1)


# ---------------------------------------------------------------------------
# Lumen particles (add_lumen)
# ---------------------------------------------------------------------------


def _posed_lumen(dimer, r, q=(1.0, 0.0, 0.0, 0.0)):
    """Build a Monomer posed at an arbitrary world pose ``(r, q)``.

    Stands in for what ``decorations.decorate.place_lumen`` builds;
    reuses ``dimer.vtp`` as the particle surface since ``add_lumen``
    does not inspect it.
    """
    r = np.asarray(r, dtype=float)
    q = np.asarray(q, dtype=float)
    m = Monomer(dimer.vtp, poly_diam(dimer.vtp))
    m.rotate_q(q)
    m.translate(r)
    return m, r, q


class TestAddLumen:
    def test_grows_num_mmers_and_marks_pf_dim_minus_one(
        self, dimer, small_lattice
    ):
        poly = MTPolymer(dimer, small_lattice, n_dimers=3)
        n0 = poly.num_mmers
        m, r, q = _posed_lumen(dimer, r=(5.0, -3.0, 40.0))
        poly.add_lumen(r, q, m, mmer_id=1, code="lum")
        assert poly.num_mmers == n0 + 1
        assert poly.pf_indices[-1] == -1
        assert poly.dimer_indices[-1] == -1

    def test_decoration_indices_and_num_lattice_mmers_unchanged(
        self, dimer, small_lattice
    ):
        poly = MTPolymer(dimer, small_lattice, n_dimers=3)
        n0 = poly.num_mmers
        m, r, q = _posed_lumen(dimer, r=(0.0, 0.0, 0.0))
        poly.add_lumen(r, q, m, mmer_id=2)
        np.testing.assert_array_equal(poly.decoration_indices, [n0])
        assert poly.num_lattice_mmers == n0

    def test_vol_grows_by_monomer_volume(self, dimer, small_lattice):
        poly = MTPolymer(dimer, small_lattice, n_dimers=3)
        vol0 = poly.vol
        m, r, q = _posed_lumen(dimer, r=(1.0, 2.0, 3.0))
        poly.add_lumen(r, q, m, mmer_id=1)
        assert poly.vol == pytest.approx(vol0 + m.vol, rel=1e-12)
        assert m.vol == poly_recorded_volume(dimer.vtp)

    def test_bad_mmer_id_raises(self, dimer, small_lattice):
        poly = MTPolymer(dimer, small_lattice, n_dimers=3)
        m, r, q = _posed_lumen(dimer, r=(0.0, 0.0, 0.0))
        with pytest.raises(ValueError):
            poly.add_lumen(r, q, m, mmer_id=0)

    def test_get_skel_line_count_unchanged(self, dimer, small_lattice):
        poly = MTPolymer(dimer, small_lattice, n_dimers=3)
        n_lines0 = poly.get_skel().GetNumberOfLines()
        m, r, q = _posed_lumen(dimer, r=(0.0, 0.0, 40.0))
        poly.add_lumen(r, q, m, mmer_id=1)
        assert poly.get_skel().GetNumberOfLines() == n_lines0


# ---------------------------------------------------------------------------
# Real tubulin (6dpv_dimer_tails registry entry) integration smoke test
# ---------------------------------------------------------------------------


@pytest.fixture(scope="class")
def tub_dimer(registry):
    footprint = template_cache.footprint(registry, "6dpv_dimer_tails", 10.0)
    return MTDimer(tomo=footprint, v_size=10.0, mmer_iso=0.3)


class TestRealTubulin:
    def test_canonical_mt_lattice_builds(self, tub_dimer):
        params = MTLatticeParams()  # N=14, start=3, mon_len=40, mon_width=50
        poly = MTPolymer(tub_dimer, params, n_dimers=8)
        assert poly.num_mmers == params.n_pf * 8

    def test_canonical_mt_positions_finite(self, tub_dimer):
        params = MTLatticeParams()
        poly = MTPolymer(tub_dimer, params, n_dimers=8)
        anchors = np.stack(
            [poly.get_mmer_center(k) for k in range(poly.num_mmers)]
        )
        assert np.isfinite(anchors).all()
