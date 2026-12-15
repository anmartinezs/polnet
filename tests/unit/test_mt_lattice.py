"""Unit tests for the microtubule surface-lattice geometry module."""

import numpy as np
import pytest

from polnet.sample.filaments.mt import (
    MTBend,
    MTLatticeParams,
    PFCurl,
    PFPath,
    apply_mt_bend,
    mt_transforms,
)


def _closed_params(n_pf=14, mon_len=40.0, mon_width=50.0):
    """Lattice params with supertwist disabled (pure closed lattice)."""
    return MTLatticeParams(
        n_pf=n_pf,
        start=3,
        mon_len=mon_len,
        mon_width=mon_width,
        st_pitch=np.inf,
        st_hand=0,
    )


class TestDerivedQuantities:
    def test_emergent_radius(self):
        p = _closed_params(n_pf=13, mon_width=50.0)
        assert np.isclose(p.radius, 50.0 / (2.0 * np.sin(np.pi / 13)))

    def test_dimer_step_is_two_monomers(self):
        p = _closed_params(mon_len=40.0)
        assert p.dimer_step == 80.0

    def test_lat_rise_three_start(self):
        p = _closed_params(n_pf=14, mon_len=40.0)
        assert np.isclose(p.lat_rise, 3.0 * 40.0 / 14.0)

    def test_supertwist_disabled_when_hand_zero(self):
        p = MTLatticeParams(st_hand=0, st_pitch=58000.0)
        assert p.kappa_super == 0.0

    def test_supertwist_sign_left_handed(self):
        p = MTLatticeParams(st_hand=-1, st_pitch=58000.0)
        assert p.kappa_super < 0.0


class TestFrameInvariants:
    def _fetch(self, **overrides):
        base = dict(
            n_pf=14,
            start=3,
            mon_len=40.0,
            mon_width=50.0,
            st_pitch=58000.0,
            st_hand=-1,
        )
        base.update(overrides)
        params = MTLatticeParams(**base)
        return mt_transforms(params, n_dimers=50)

    def test_shapes(self):
        pos, rot, pf, dim = self._fetch()
        assert pos.shape == (14 * 50, 3)
        assert rot.shape == (14 * 50, 3, 3)
        assert pf.shape == (14 * 50,)
        assert dim.shape == (14 * 50,)

    def test_orthonormal_rotations(self):
        _, rot, _, _ = self._fetch()
        gram = np.einsum("mij,mik->mjk", rot, rot)
        eye = np.broadcast_to(np.eye(3), gram.shape)
        assert np.allclose(gram, eye, atol=1e-10)

    def test_right_handed_rotations(self):
        _, rot, _, _ = self._fetch()
        dets = np.linalg.det(rot)
        assert np.allclose(dets, 1.0, atol=1e-10)

    def test_finite_everywhere(self):
        pos, rot, _, _ = self._fetch()
        assert np.all(np.isfinite(pos))
        assert np.all(np.isfinite(rot))

    def test_deterministic(self):
        a = self._fetch()
        b = self._fetch()
        for x, y in zip(a, b):
            assert np.array_equal(x, y)


class TestClosedLattice:
    """Geometry checks with supertwist disabled."""

    def test_radius_constant_for_closed_pf(self):
        p = _closed_params(n_pf=13)
        pos, _, _, _ = mt_transforms(p, n_dimers=30)
        rho = np.hypot(pos[:, 0], pos[:, 1])
        assert np.allclose(rho, p.radius, atol=1e-8)

    def test_azimuthal_spacing_13pf(self):
        p = _closed_params(n_pf=13)
        pos, _, pf_idx, dim_idx = mt_transforms(p, n_dimers=1)
        phi = np.arctan2(pos[:, 1], pos[:, 0])
        phi_unwrapped = np.unwrap(phi[np.argsort(pf_idx)])
        dphi = np.diff(phi_unwrapped)
        assert np.allclose(dphi, 2.0 * np.pi / 13.0, atol=1e-10)

    def test_three_start_stagger(self):
        p = _closed_params(n_pf=14)
        pos, _, pf_idx, dim_idx = mt_transforms(p, n_dimers=1)
        order = np.argsort(pf_idx)
        z_sorted = pos[order, 2]
        dz = np.diff(z_sorted)
        # PF i+1 sits lat_rise LOWER than PF i (left-handed S-start
        # helix, MTLatticeParams.lat_rise).
        assert np.allclose(dz, -p.lat_rise, atol=1e-8)

    def test_lateral_helix_is_left_handed(self):
        """Azimuth increases while z decreases across adjacent PFs.

        Dimer 0 of PFs 0..3 at N=14: the sign of
        (theta[i+1] - theta[i]) * (z[i+1] - z[i]) is negative, the
        left-handed chirality of the real 3-start lattice (6DPV).
        """
        p = _closed_params(n_pf=14)
        pos, _, pf_idx, dim_idx = mt_transforms(p, n_dimers=1)
        mask = pf_idx < 4
        order = np.argsort(pf_idx[mask])
        pos = pos[mask][order]
        theta = np.unwrap(np.arctan2(pos[:, 1], pos[:, 0]))
        z = pos[:, 2]
        cross = np.diff(theta) * np.diff(z)
        assert np.all(cross < 0.0)

    def test_longitudinal_step_along_pf(self):
        p = _closed_params(n_pf=14)
        _, _, _, _ = mt_transforms(p, n_dimers=10)
        # Re-sample a single PF directly to avoid ordering assumptions.
        pf = PFPath(pf_index=0, params=p, arc_extent=1000.0)
        s_q = np.arange(10) * p.dimer_step
        pos, _ = pf.sample(s_q)
        dz = np.diff(pos[:, 2])
        assert np.allclose(dz, p.dimer_step, atol=1e-8)

    def test_long_axis_is_vertical_without_supertwist(self):
        p = _closed_params(n_pf=14)
        _, rot, _, _ = mt_transforms(p, n_dimers=5)
        z_axes = rot[:, :, 2]
        assert np.allclose(z_axes, np.array([0.0, 0.0, 1.0]), atol=1e-10)

    def test_radial_axis_points_outward(self):
        p = _closed_params(n_pf=14)
        pos, rot, _, _ = mt_transforms(p, n_dimers=5)
        radial = pos.copy()
        radial[:, 2] = 0.0
        radial /= np.linalg.norm(radial, axis=1, keepdims=True)
        x_axes = rot[:, :, 0]
        assert np.allclose(x_axes, radial, atol=1e-10)


class TestSupertwist:
    def test_left_handed_supertwist_rotates_phi_negatively_with_z(self):
        p = MTLatticeParams(
            n_pf=14,
            start=3,
            mon_len=40.0,
            mon_width=50.0,
            st_pitch=58000.0,
            st_hand=-1,
        )
        pf = PFPath(pf_index=0, params=p, arc_extent=5000.0)
        pos, _ = pf.sample(np.array([0.0, 4000.0]))
        phi0 = np.arctan2(pos[0, 1], pos[0, 0])
        phi1 = np.arctan2(pos[1, 1], pos[1, 0])
        # Left-handed: phi decreases with z.
        assert phi1 < phi0

    def test_right_handed_supertwist_rotates_phi_positively_with_z(self):
        p = MTLatticeParams(
            n_pf=14,
            start=3,
            mon_len=40.0,
            mon_width=50.0,
            st_pitch=58000.0,
            st_hand=+1,
        )
        pf = PFPath(pf_index=0, params=p, arc_extent=5000.0)
        pos, _ = pf.sample(np.array([0.0, 4000.0]))
        phi0 = np.arctan2(pos[0, 1], pos[0, 0])
        phi1 = np.arctan2(pos[1, 1], pos[1, 0])
        assert phi1 > phi0

    def test_supertwist_rate_matches_pitch(self):
        P = 58000.0
        p = MTLatticeParams(
            n_pf=14,
            start=3,
            mon_len=40.0,
            mon_width=50.0,
            st_pitch=P,
            st_hand=-1,
        )
        pf = PFPath(pf_index=0, params=p, arc_extent=P * 1.1)
        # After one full pitch P of z, phi should shift by -2*pi.
        pos0, _ = pf.sample(np.array([0.0]))
        pos1, _ = pf.sample(np.array([P]))
        phi0 = np.arctan2(pos0[0, 1], pos0[0, 0])
        phi1 = np.arctan2(pos1[0, 1], pos1[0, 0])
        # Unwrap difference onto (-2pi, 0]
        diff = np.mod(phi1 - phi0 + np.pi, 2 * np.pi) - np.pi
        assert np.isclose(diff, 0.0, atol=1e-6) or np.isclose(
            diff, -2 * np.pi, atol=1e-6
        )


class TestCurl:
    def test_curl_bends_pf_outward(self):
        """A PF with a curl should have rho > baseline past the onset."""
        p = _closed_params(n_pf=14)
        onset = 200.0
        curl = PFCurl(onset_arc=onset, kappa_max=1.0 / 220.0, ramp_length=80.0)
        pf = PFPath(pf_index=0, params=p, arc_extent=1000.0, curl=curl)
        s_before = np.array([onset * 0.5])
        s_after = np.array([onset + 600.0])
        pos_before, _ = pf.sample(s_before)
        pos_after, _ = pf.sample(s_after)
        rho_before = np.hypot(pos_before[0, 0], pos_before[0, 1])
        rho_after = np.hypot(pos_after[0, 0], pos_after[0, 1])
        assert np.isclose(rho_before, p.radius, atol=1e-6)
        assert rho_after > p.radius + 10.0

    def test_curl_affects_only_target_pf(self):
        """Per-PF curl: uncurled PFs must remain on the cylinder."""
        p = _closed_params(n_pf=14)
        curls = [PFCurl()] * p.n_pf
        curls[0] = PFCurl(
            onset_arc=200.0, kappa_max=1.0 / 200.0, ramp_length=80.0
        )
        pos, _, pf_idx, _ = mt_transforms(p, n_dimers=60, curl_per_pf=curls)
        rho = np.hypot(pos[:, 0], pos[:, 1])
        other = rho[pf_idx != 0]
        assert np.allclose(other, p.radius, atol=1e-6)
        curled_tail = rho[(pf_idx == 0) & (np.arange(len(pf_idx)) % 60 > 40)]
        assert curled_tail.max() > p.radius + 10.0

    def test_curl_preserves_frame_invariants(self):
        p = _closed_params(n_pf=14)
        curls = [
            PFCurl(onset_arc=200.0, kappa_max=1.0 / 220.0, ramp_length=80.0)
            for _ in range(p.n_pf)
        ]
        _, rot, _, _ = mt_transforms(p, n_dimers=60, curl_per_pf=curls)
        gram = np.einsum("mij,mik->mjk", rot, rot)
        eye = np.broadcast_to(np.eye(3), gram.shape)
        assert np.allclose(gram, eye, atol=1e-8)
        assert np.allclose(np.linalg.det(rot), 1.0, atol=1e-8)

    def test_curl_tangent_tilts_outward(self):
        """Past the curl, the long axis must tilt away from +z."""
        p = _closed_params(n_pf=14)
        curl = PFCurl(onset_arc=200.0, kappa_max=1.0 / 200.0, ramp_length=80.0)
        pf = PFPath(pf_index=0, params=p, arc_extent=1500.0, curl=curl)
        _, rot = pf.sample(np.array([50.0, 1000.0]))
        z_before = rot[0, :, 2]
        z_after = rot[1, :, 2]
        assert np.isclose(z_before[2], 1.0, atol=1e-6)
        assert z_after[2] < 0.9


class TestValidation:
    def test_mismatched_curl_list_raises(self):
        p = _closed_params(n_pf=14)
        with pytest.raises(ValueError):
            mt_transforms(p, n_dimers=5, curl_per_pf=[PFCurl()] * 10)

    def test_nonpositive_n_dimers_raises(self):
        p = _closed_params()
        with pytest.raises(ValueError):
            mt_transforms(p, n_dimers=0)

    def test_nonpositive_arc_extent_raises(self):
        p = _closed_params()
        with pytest.raises(ValueError):
            PFPath(pf_index=0, params=p, arc_extent=0.0)


class TestPerPFLengths:
    """Sequence ``n_dimers``: a ragged plus end, per protofilament."""

    def test_sequence_gives_per_pf_counts(self):
        p = _closed_params(n_pf=6)
        n_seq = [5, 3, 4, 5, 2, 6]
        _, _, pf_idx, dim_idx = mt_transforms(p, n_seq)
        for i, n_i in enumerate(n_seq):
            mask = pf_idx == i
            assert mask.sum() == n_i
            assert np.array_equal(np.sort(dim_idx[mask]), np.arange(n_i))

    def test_int_and_uniform_sequence_are_identical(self):
        p = _closed_params(n_pf=6)
        a = mt_transforms(p, n_dimers=5)
        b = mt_transforms(p, n_dimers=[5] * 6)
        for x, y in zip(a, b):
            assert np.array_equal(x, y)

    def test_all_true_mask_is_identity(self):
        p = _closed_params(n_pf=6)
        a = mt_transforms(p, n_dimers=5)
        mask = np.ones((6, 5), dtype=bool)
        b = mt_transforms(p, n_dimers=5, site_mask=mask)
        for x, y in zip(a, b):
            assert np.array_equal(x, y)


class TestSiteMask:
    """Boolean ``site_mask``: interior holes and ragged-end clipping."""

    def test_mask_drops_exact_sites(self):
        p = _closed_params(n_pf=6)
        n = 8
        pos0, _, pf0, dim0 = mt_transforms(p, n_dimers=n)
        mask = np.ones((6, n), dtype=bool)
        removed = {(2, 3), (2, 5), (4, 0)}
        for i, j in removed:
            mask[i, j] = False
        pos1, _, pf1, dim1 = mt_transforms(p, n_dimers=n, site_mask=mask)
        assert pos1.shape[0] == pos0.shape[0] - len(removed)
        all_pairs = set(zip(pf0.tolist(), dim0.tolist()))
        kept_pairs = set(zip(pf1.tolist(), dim1.tolist()))
        assert kept_pairs == all_pairs - removed

    def test_survivors_keep_lattice_indices_and_positions(self):
        p = _closed_params(n_pf=6)
        n = 8
        pos0, _, pf0, dim0 = mt_transforms(p, n_dimers=n)
        mask = np.ones((6, n), dtype=bool)
        mask[2, 3] = False
        mask[4, 0] = False
        pos1, _, pf1, dim1 = mt_transforms(p, n_dimers=n, site_mask=mask)
        for k1, (i, j) in enumerate(zip(pf1.tolist(), dim1.tolist())):
            k0 = int(np.flatnonzero((pf0 == i) & (dim0 == j))[0])
            assert np.allclose(pos0[k0], pos1[k1], atol=1e-10)

    def test_true_entry_past_pf_length_not_emitted(self):
        p = _closed_params(n_pf=4)
        n_seq = [3, 5, 5, 5]
        mask = np.ones((4, 5), dtype=bool)  # max_n == 5
        _, _, pf_idx, dim_idx = mt_transforms(p, n_seq, site_mask=mask)
        pf0_dims = dim_idx[pf_idx == 0]
        assert pf0_dims.size == 3
        assert np.array_equal(np.sort(pf0_dims), np.arange(3))

    def test_bent_masked_equals_bent_unmasked_at_surviving_indices(self):
        p = _closed_params(n_pf=14)
        n = 30
        bend = MTBend(
            kappa_max=1.0 / 3000.0, phi=0.4, onset_arc=0.0, ramp_length=500.0
        )
        pos_full, rot_full, pf_full, dim_full = mt_transforms(
            p, n_dimers=n, bend=bend
        )
        mask = np.ones((14, n), dtype=bool)
        mask[3, 10] = False
        mask[7, 20] = False
        pos_m, rot_m, pf_m, dim_m = mt_transforms(
            p, n_dimers=n, bend=bend, site_mask=mask
        )
        for km, (i, j) in enumerate(zip(pf_m.tolist(), dim_m.tolist())):
            kf = int(np.flatnonzero((pf_full == i) & (dim_full == j))[0])
            assert np.allclose(pos_full[kf], pos_m[km], atol=1e-10)
            assert np.allclose(rot_full[kf], rot_m[km], atol=1e-10)


class TestPerPFValidation:
    def test_wrong_sequence_length_raises(self):
        p = _closed_params(n_pf=6)
        with pytest.raises(ValueError):
            mt_transforms(p, n_dimers=[5] * 5)

    def test_zero_entry_in_sequence_raises(self):
        p = _closed_params(n_pf=6)
        with pytest.raises(ValueError):
            mt_transforms(p, n_dimers=[5, 5, 0, 5, 5, 5])

    def test_wrong_mask_shape_raises(self):
        p = _closed_params(n_pf=6)
        with pytest.raises(ValueError):
            mt_transforms(p, n_dimers=5, site_mask=np.ones((6, 4), dtype=bool))

    def test_numeric_mask_raises(self):
        p = _closed_params(n_pf=6)
        mask = np.ones((6, 5), dtype=int)
        with pytest.raises(ValueError):
            mt_transforms(p, n_dimers=5, site_mask=mask)

    def test_all_false_mask_raises(self):
        p = _closed_params(n_pf=6)
        mask = np.zeros((6, 5), dtype=bool)
        with pytest.raises(ValueError):
            mt_transforms(p, n_dimers=5, site_mask=mask)


class TestBend:
    """Whole-MT planar centerline bend."""

    def test_zero_kappa_is_identity(self):
        p = _closed_params()
        pos_s, rot_s, _, _ = mt_transforms(p, n_dimers=40)
        bend = MTBend(kappa_max=0.0, phi=1.2, onset_arc=0.0, ramp_length=500.0)
        pos_b, rot_b, _, _ = mt_transforms(p, n_dimers=40, bend=bend)
        assert np.array_equal(pos_s, pos_b)
        assert np.array_equal(rot_s, rot_b)

    def test_base_pivot_unchanged(self):
        """Dimers at p_z == 0 must not move under any bend."""
        p = _closed_params(n_pf=14)
        pos_s, rot_s, pf_idx, dim_idx = mt_transforms(p, n_dimers=40)
        # PF 0 dim 0 has p_z = 0 exactly; PF i>0 dim 0 has p_z = -i*lat_rise.
        base_mask = (pf_idx == 0) & (dim_idx == 0)
        bend = MTBend(
            kappa_max=1e-4, phi=0.7, onset_arc=0.0, ramp_length=200.0
        )
        pos_b, rot_b, _, _ = mt_transforms(p, n_dimers=40, bend=bend)
        assert np.allclose(pos_b[base_mask], pos_s[base_mask], atol=1e-8)
        assert np.allclose(rot_b[base_mask], rot_s[base_mask], atol=1e-8)

    def test_constant_kappa_traces_circle(self):
        """Constant kappa: centerline is an arc of radius 1/kappa.

        A single axial ray (x=y=0) at heights z in [0, L] should land
        on a circle of radius R = 1/kappa centred at R*n_hat in the
        (z, n_hat)-plane.
        """
        kappa = 1.0 / 5000.0  # R = 5000 A
        phi = 0.0  # n_hat = +x, bend plane = (z, x)
        # Step-profile: ramp_length=0 with onset_arc=0 gives constant
        # kappa from the base (see apply_mt_bend).
        bend = MTBend(kappa_max=kappa, phi=phi, onset_arc=0.0, ramp_length=0.0)
        # Synthetic: purely axial points, identity rotations.
        z = np.linspace(0.0, 3000.0, 200)
        positions = np.stack([np.zeros_like(z), np.zeros_like(z), z], axis=1)
        rotations = np.broadcast_to(np.eye(3), (z.size, 3, 3)).copy()
        pos_b, _ = apply_mt_bend(positions, rotations, bend, n_grid=8192)
        R = 1.0 / kappa
        # Circle centred at (R, 0, 0), lies in (x, z)-plane, y == 0.
        dx = pos_b[:, 0] - R
        dy = pos_b[:, 1]
        dz = pos_b[:, 2]
        radius = np.sqrt(dx * dx + dz * dz)
        assert np.allclose(radius, R, atol=0.5)  # ~0.01% of R
        assert np.allclose(dy, 0.0, atol=1e-8)

    def test_transverse_distance_preserved(self):
        """||p_bent - C(s)|| equals the transverse offset norm."""
        p = _closed_params(n_pf=14)
        bend = MTBend(
            kappa_max=1.0 / 3000.0, phi=1.3, onset_arc=0.0, ramp_length=0.0
        )
        pos_s, _, _, _ = mt_transforms(p, n_dimers=30)
        pos_b, _, _, _ = mt_transforms(p, n_dimers=30, bend=bend)
        offset_norms = np.hypot(pos_s[:, 0], pos_s[:, 1])
        # Compute centerline positions explicitly and measure distance.
        # The centerline passes through the per-dimer p_z heights under
        # constant kappa: use the same formula as apply_mt_bend. The
        # lateral-helix stagger (MTLatticeParams.lat_rise) can put a
        # few base dimers at s < 0 = onset_arc, which stay straight
        # (cz = s, cn = 0) rather than following the constant-kappa
        # closed form, which only holds past the onset.
        kappa = bend.kappa_max
        phi = bend.phi
        n_hat = np.array([np.cos(phi), np.sin(phi), 0.0])
        s = pos_s[:, 2]
        alpha = np.where(s >= 0.0, kappa * s, 0.0)
        cz = np.where(s >= 0.0, np.sin(alpha) / kappa, s)
        cn = np.where(s >= 0.0, (1.0 - np.cos(alpha)) / kappa, 0.0)
        C = cn[:, None] * n_hat[None, :] + np.stack(
            [np.zeros_like(cz), np.zeros_like(cz), cz], axis=1
        )
        bent_minus_c = pos_b - C
        distances = np.linalg.norm(bent_minus_c, axis=1)
        assert np.allclose(distances, offset_norms, atol=1e-6)

    def test_out_of_plane_component_preserved(self):
        """Component of offset along b_hat must equal component of
        (p_bent - C) along b_hat — the bend is a rigid rotation
        around b_hat."""
        p = _closed_params(n_pf=14)
        phi = 0.9
        bend = MTBend(
            kappa_max=1.0 / 4000.0, phi=phi, onset_arc=0.0, ramp_length=0.0
        )
        b_hat = np.array([-np.sin(phi), np.cos(phi), 0.0])
        n_hat = np.array([np.cos(phi), np.sin(phi), 0.0])
        pos_s, _, _, _ = mt_transforms(p, n_dimers=30)
        pos_b, _, _, _ = mt_transforms(p, n_dimers=30, bend=bend)
        # Transverse offsets (xy only) before bending.
        offset = pos_s.copy()
        offset[:, 2] = 0.0
        # Bent displacement from centerline (computed analytically).
        kappa = bend.kappa_max
        s = pos_s[:, 2]
        alpha = kappa * s
        cz = np.sin(alpha) / kappa
        cn = (1.0 - np.cos(alpha)) / kappa
        C = cn[:, None] * n_hat[None, :] + np.stack(
            [np.zeros_like(cz), np.zeros_like(cz), cz], axis=1
        )
        disp = pos_b - C
        # b_hat components must match.
        b_before = offset @ b_hat
        b_after = disp @ b_hat
        assert np.allclose(b_before, b_after, atol=1e-6)

    def test_frame_orthonormality_under_bend(self):
        p = _closed_params(n_pf=14)
        bend = MTBend(
            kappa_max=1.0 / 2000.0, phi=0.4, onset_arc=0.0, ramp_length=500.0
        )
        _, rot, _, _ = mt_transforms(p, n_dimers=40, bend=bend)
        gram = np.einsum("mij,mik->mjk", rot, rot)
        eye = np.broadcast_to(np.eye(3), gram.shape)
        assert np.allclose(gram, eye, atol=1e-8)
        assert np.allclose(np.linalg.det(rot), 1.0, atol=1e-8)

    def test_dimer_z_axis_tangent_to_centerline(self):
        """For a straight (no-curl) lattice, each dimer's local +z
        axis in world coords must equal the centerline tangent
        T(s) = cos a * z_hat + sin a * n_hat at its height."""
        p = _closed_params(n_pf=14)
        phi = 0.6
        kappa = 1.0 / 3500.0
        bend = MTBend(kappa_max=kappa, phi=phi, onset_arc=0.0, ramp_length=0.0)
        n_hat = np.array([np.cos(phi), np.sin(phi), 0.0])
        pos_s, _, _, _ = mt_transforms(p, n_dimers=30)
        _, rot_b, _, _ = mt_transforms(p, n_dimers=30, bend=bend)
        s = pos_s[:, 2]
        # A few base dimers sit at s < 0 = onset_arc (lateral-helix
        # stagger, MTLatticeParams.lat_rise): they stay straight
        # (alpha = 0) rather than following the constant-kappa curve.
        alpha = np.where(s >= 0.0, kappa * s, 0.0)
        tangent = (
            np.cos(alpha)[:, None] * np.array([0.0, 0.0, 1.0])[None, :]
            + np.sin(alpha)[:, None] * n_hat[None, :]
        )
        z_axes = rot_b[:, :, 2]
        assert np.allclose(z_axes, tangent, atol=1e-6)

    def test_ramp_profile_keeps_base_straight(self):
        """With a half-cosine ramp starting at s=0, dimers very close
        to the base must be essentially straight (alpha << 1)."""
        p = _closed_params(n_pf=14)
        bend = MTBend(
            kappa_max=1.0 / 1000.0,
            phi=0.0,
            onset_arc=0.0,
            ramp_length=3200.0,  # full-length ramp
        )
        pos_s, _, _, _ = mt_transforms(p, n_dimers=40)
        pos_b, _, _, _ = mt_transforms(p, n_dimers=40, bend=bend)
        # Dimers at small p_z should move very little; tip dimers
        # should move a lot.
        disp = np.linalg.norm(pos_b - pos_s, axis=1)
        pz = pos_s[:, 2]
        base_disp = disp[pz < 100.0]
        tip_disp = disp[pz > pz.max() - 100.0]
        assert base_disp.max() < 1.0
        assert tip_disp.min() > 10.0 * base_disp.max()

    def test_bend_composes_with_pf_curl(self):
        """Bend and curl are orthogonal: uncurled PFs should still sit
        on the (rotated) cylinder after bending, and a curled PF tip
        should still poke outward relative to that cylinder."""
        p = _closed_params(n_pf=14)
        curls = [PFCurl()] * p.n_pf
        curls[0] = PFCurl(
            onset_arc=1200.0, kappa_max=1.0 / 200.0, ramp_length=80.0
        )
        bend = MTBend(
            kappa_max=1.0 / 3000.0, phi=0.5, onset_arc=0.0, ramp_length=1500.0
        )
        # Sanity: the transform runs to completion and preserves
        # shape + orthonormal rotations under combined curl+bend.
        pos, rot, pf_idx, _ = mt_transforms(
            p, n_dimers=30, curl_per_pf=curls, bend=bend
        )
        assert pos.shape == (14 * 30, 3)
        gram = np.einsum("mij,mik->mjk", rot, rot)
        eye = np.broadcast_to(np.eye(3), gram.shape)
        assert np.allclose(gram, eye, atol=1e-8)
        # Distance from centerline to any uncurled-PF dimer should
        # equal the cylinder radius (bend preserves transverse
        # distances). Distance from centerline to the curled-PF tip
        # should exceed that.
        phi = bend.phi
        n_hat = np.array([np.cos(phi), np.sin(phi), 0.0])
        # Reproduce centerline via the no-bend straight p_z heights.
        pos_s, _, _, _ = mt_transforms(p, n_dimers=30, curl_per_pf=curls)
        # apply_mt_bend uses numerical integration for a ramped
        # profile; reproduce that here for the centerline.
        s_q = pos_s[:, 2]
        s_max = float(s_q.max()) + 1.0
        n_grid = 4096
        s_grid = np.linspace(0.0, s_max, n_grid)
        u = np.clip((s_grid - bend.onset_arc) / bend.ramp_length, 0.0, 1.0)
        kappa_grid = bend.kappa_max * 0.5 * (1.0 - np.cos(np.pi * u))
        from scipy.integrate import cumulative_trapezoid

        alpha_grid = np.concatenate(
            [[0.0], cumulative_trapezoid(kappa_grid, s_grid)]
        )
        cz = np.concatenate(
            [[0.0], cumulative_trapezoid(np.cos(alpha_grid), s_grid)]
        )
        cn = np.concatenate(
            [[0.0], cumulative_trapezoid(np.sin(alpha_grid), s_grid)]
        )
        # The lateral-helix stagger (MTLatticeParams.lat_rise) can put
        # a few base dimers at s < 0, outside the grid above (which
        # starts at the pivot); kappa is 0 there for any onset_arc >=
        # 0, so the closed form is exact: cz = s, cn = 0.
        s_q_grid = np.clip(s_q, 0.0, None)
        is_pre = s_q < 0.0
        cz_q = np.where(is_pre, s_q, np.interp(s_q_grid, s_grid, cz))
        cn_q = np.where(is_pre, 0.0, np.interp(s_q_grid, s_grid, cn))
        C = cn_q[:, None] * n_hat[None, :] + np.stack(
            [np.zeros_like(cz_q), np.zeros_like(cz_q), cz_q], axis=1
        )
        dist = np.linalg.norm(pos - C, axis=1)
        uncurled = dist[pf_idx != 0]
        assert np.allclose(uncurled, p.radius, atol=1e-5)
        curled_tip = dist[pf_idx == 0][-5:]
        assert curled_tip.max() > p.radius + 10.0
