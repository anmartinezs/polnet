"""Shared MTPolymer contract tests.

A single ``variant`` fixture (one ``"mt"`` entry) supplies a
``Variant.make`` that builds the polymer class, so the test bodies below
can take another singlet-only sibling (e.g. a second MT lattice shape)
later without rewriting.
"""

from collections.abc import Callable
from dataclasses import dataclass

import numpy as np
import pytest
import vtk

from polnet.sample.filaments.mt import MTDimer, MTLatticeParams, MTPolymer
from polnet.utils.affine import quat_to_mat
from polnet.utils.utils import poly_recorded_volume
from tests.conftest import mt_dimer_blob

# ---------------------------------------------------------------------------
# Variant fixture
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class Variant:
    name: str
    make: Callable  # make(n_dimers, **kwargs) -> Polymer
    units_per_dimer: int  # monomers placed per lattice dimer index
    n_pf: int  # polylines get_skel emits: one per protofilament
    bad_lattice: dict  # a non-MTLatticeParams stand-in


@pytest.fixture(scope="module")
def dimer():
    blob = mt_dimer_blob(shape=(32, 32, 64), sigma=(4.0, 4.0, 10.0))
    return MTDimer(tomo=blob, v_size=5.0, mmer_iso=0.3)


@pytest.fixture(params=["mt"], scope="module")
def variant(request, dimer):
    lattice = MTLatticeParams(
        n_pf=6,
        start=3,
        mon_len=40.0,
        mon_width=50.0,
        st_pitch=float("inf"),
        st_hand=0,
    )

    def make(n_dimers, dimer=dimer, lattice=lattice, **kw):
        return MTPolymer(dimer, lattice, n_dimers, **kw)

    return Variant(
        name="mt",
        make=make,
        units_per_dimer=lattice.n_pf,
        n_pf=lattice.n_pf,
        bad_lattice={"n_pf": 6},
    )


# ---------------------------------------------------------------------------
# Construction & validation
# ---------------------------------------------------------------------------


class TestConstructValidation:
    def test_rejects_non_mtdimer(self, variant):
        with pytest.raises(TypeError):
            variant.make(4, dimer="not a dimer")

    def test_rejects_non_lattice_params(self, variant):
        with pytest.raises(TypeError):
            variant.make(4, lattice=variant.bad_lattice)

    def test_rejects_zero_n_dimers(self, variant):
        with pytest.raises(ValueError):
            variant.make(0)

    def test_rejects_negative_n_dimers(self, variant):
        with pytest.raises(ValueError):
            variant.make(-1)

    def test_rejects_bad_p0_shape(self, variant):
        with pytest.raises(ValueError):
            variant.make(4, p0=(0.0, 0.0))

    def test_rejects_bad_base_q_shape(self, variant):
        with pytest.raises(ValueError):
            variant.make(4, base_q=np.asarray((1.0, 0.0, 0.0)))

    def test_rejects_zero_base_q(self, variant):
        with pytest.raises(ValueError):
            variant.make(4, base_q=np.zeros(4))


# ---------------------------------------------------------------------------
# Monomer count and index arrays
# ---------------------------------------------------------------------------


class TestCounts:
    def test_mmer_ids_all_match_id0(self, variant):
        poly = variant.make(3, id0=7, code0="DIM")
        assert poly.mmer_ids == [7] * (variant.units_per_dimer * 3)


# ---------------------------------------------------------------------------
# Pose consistency per dimer
# ---------------------------------------------------------------------------


class TestPoseConsistency:
    def test_quat_is_unit_norm(self, variant):
        poly = variant.make(3)
        for k in range(poly.num_mmers):
            q = poly.get_mmer_rotation(k)
            assert abs(np.linalg.norm(q) - 1.0) < 1e-6

    def test_tangent_equals_q_zcolumn(self, variant):
        poly = variant.make(3)
        for k in range(poly.num_mmers):
            q = poly.get_mmer_rotation(k)
            R = np.asarray(quat_to_mat(q))
            t = poly._t[k]
            np.testing.assert_allclose(t, R[:, 2], atol=1e-6)

    def test_trans_list_is_rotation_then_translation(self, variant):
        poly = variant.make(2)
        for k in range(poly.num_mmers):
            tl = poly.get_monomer(k).trans_list
            kinds = [op[0] for op in tl]
            assert kinds == ["r", "t"]

    def test_trans_list_values_match_recorded_pose(self, variant):
        poly = variant.make(2)
        for k in range(poly.num_mmers):
            tl = poly.get_monomer(k).trans_list
            q_op, t_op = tl[0], tl[1]
            np.testing.assert_allclose(
                q_op[1], poly.get_mmer_rotation(k), atol=1e-10
            )
            np.testing.assert_allclose(
                t_op[1], poly.get_mmer_center(k), atol=1e-10
            )


# ---------------------------------------------------------------------------
# Translation and rotation of the whole lattice
# ---------------------------------------------------------------------------


class TestBaseTransform:
    def test_p0_shifts_every_anchor_uniformly(self, variant):
        shift = np.asarray((13.0, -7.0, 4.0))
        a = variant.make(3)
        b = variant.make(3, p0=tuple(shift))
        anchors_a = np.stack(
            [a.get_mmer_center(k) for k in range(a.num_mmers)]
        )
        anchors_b = np.stack(
            [b.get_mmer_center(k) for k in range(b.num_mmers)]
        )
        np.testing.assert_allclose(
            anchors_b - anchors_a,
            np.broadcast_to(shift, anchors_a.shape),
            atol=1e-9,
        )

    def test_base_q_rotates_tangents(self, variant):
        c, s = np.cos(np.pi / 4), np.sin(np.pi / 4)
        q_z90 = np.asarray((c, 0.0, 0.0, s))
        R = np.asarray(quat_to_mat(q_z90))

        a = variant.make(3)
        b = variant.make(3, base_q=q_z90)
        for k in range(a.num_mmers):
            np.testing.assert_allclose(b._t[k], R @ a._t[k], atol=1e-6)

    def test_base_q_rotates_anchors(self, variant):
        # 90 deg about z: (cos(pi/4), 0, 0, sin(pi/4))
        c, s = np.cos(np.pi / 4), np.sin(np.pi / 4)
        q_z90 = np.asarray((c, 0.0, 0.0, s))
        R = np.asarray(quat_to_mat(q_z90))

        a = variant.make(3)
        b = variant.make(3, base_q=q_z90)
        for k in range(a.num_mmers):
            expected = R @ a.get_mmer_center(k)
            np.testing.assert_allclose(
                b.get_mmer_center(k), expected, atol=1e-6
            )


# ---------------------------------------------------------------------------
# Cached vol
# ---------------------------------------------------------------------------


class TestCachedVolume:
    def test_vol_matches_dimer_volume_times_count(self, dimer, variant):
        poly = variant.make(4)
        expected = poly_recorded_volume(dimer.vtp) * poly.num_mmers
        assert poly.vol == pytest.approx(expected, rel=1e-12)

    def test_vol_is_positive(self, variant):
        poly = variant.make(4)
        assert poly.vol > 0.0


# ---------------------------------------------------------------------------
# Per-PF skeleton
# ---------------------------------------------------------------------------


class TestSkeleton:
    def test_total_skeleton_points_equal_dimers(self, variant):
        poly = variant.make(5)
        skel = poly.get_skel(add_verts=True, add_lines=True)
        assert skel.GetNumberOfPoints() == poly.num_mmers

    def test_no_lines_when_single_dimer_per_pf(self, variant):
        poly = variant.make(1)
        skel = poly.get_skel()
        assert skel.GetLines().GetNumberOfCells() == 0


# ---------------------------------------------------------------------------
# Density stamping smoke test
# ---------------------------------------------------------------------------


class TestDensityStamp:
    def test_insert_writes_nonzero_density(self, dimer, variant):
        poly = variant.make(3, p0=(500.0, 500.0, 500.0))
        tomo = np.zeros((200, 200, 200), dtype=np.float32)
        poly.insert_density_svol(
            dimer.tomo.astype(np.float32), tomo, v_size=dimer.v_size
        )
        assert tomo.max() > 0.0


# ---------------------------------------------------------------------------
# Abstract hooks: MT is built whole
# ---------------------------------------------------------------------------


class TestAbstractHooks:
    def test_set_reference_raises(self, variant):
        poly = variant.make(2)
        with pytest.raises(NotImplementedError):
            poly.set_reference()

    def test_gen_new_monomer_raises(self, variant):
        poly = variant.make(2)
        with pytest.raises(NotImplementedError):
            poly.gen_new_monomer()


# ---------------------------------------------------------------------------
# VTK integration: merged polymer surface
# ---------------------------------------------------------------------------


class TestPolymerVtp:
    def test_vtp_nonempty(self, variant):
        poly = variant.make(3)
        vtp = poly.vtp
        assert isinstance(vtp, vtk.vtkPolyData)
        assert vtp.GetNumberOfPoints() > 0
        assert vtp.GetNumberOfCells() > 0
