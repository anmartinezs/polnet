"""Unit tests for MTDimer: density array loading, density and surface
properties."""

import numpy as np
import pytest

from polnet.sample.filaments.mt import MTDimer
from tests.conftest import mt_dimer_blob

# ---------------------------------------------------------------------------
# Fixtures
# ---------------------------------------------------------------------------


@pytest.fixture
def dimer_array():
    # Shape defaults to an anisotropic box (32, 32, 64) so tests also
    # exercise the ``vol_cube`` padding step.
    return mt_dimer_blob(shape=(32, 32, 64))


def _symmetric_blob(shape=(33, 33, 33), sigma=(4.0, 4.0, 4.0)):
    """Isotropic Gaussian blob centred at the array's true geometric
    centre, ``0.5 * (shape - 1)`` -- ``FootprintUnit``'s own
    centring convention, unlike ``mt_dimer_blob``'s ``shape / 2``
    (off by half a voxel). Exactly symmetric in every axis, including
    local ``+x``, so the inward extent and the average of
    both extents agree.

    Args:
        shape: Array shape (cubic and odd-sided, so ``vol_cube`` is
            a no-op).
        sigma: Gaussian width in voxels, isotropic.
    """
    center = 0.5 * (np.asarray(shape, dtype=float) - 1)
    sx, sy, sz = sigma
    xs, ys, zs = np.indices(shape).astype(np.float32)
    r2 = (
        ((xs - center[0]) / sx) ** 2
        + ((ys - center[1]) / sy) ** 2
        + ((zs - center[2]) / sz) ** 2
    )
    return np.exp(-0.5 * r2).astype(np.float32)


def _asymmetric_x_blob(shape=(32, 32, 64), sigma=(3.0, 3.0, 6.0), shift_x=6.0):
    """Gaussian blob shifted along array axis 0 (local ``+x``).

    Stands in for the tails grown on the ``+x`` side only: the
    surface's ``+x`` extent grows relative to its ``-x`` extent, so
    the two no longer share the same distance to the origin (the
    array's geometric centre, per ``FootprintUnit``'s centring), and
    half the full extent would over-count the inward extent.

    Args:
        shape: Array shape.
        sigma: Gaussian widths ``(sx, sy, sz)`` along each axis.
        shift_x: Offset of the blob centre from the array's
            geometric centre, along axis 0, in voxels.
    """
    cx, cy, cz = shape[0] / 2, shape[1] / 2, shape[2] / 2
    sx, sy, sz = sigma
    xs, ys, zs = np.indices(shape).astype(np.float32)
    r2 = (
        ((xs - (cx + shift_x)) / sx) ** 2
        + ((ys - cy) / sy) ** 2
        + ((zs - cz) / sz) ** 2
    )
    return np.exp(-0.5 * r2).astype(np.float32)


# ---------------------------------------------------------------------------
# Init / shape / type
# ---------------------------------------------------------------------------


class TestMTDimerInit:
    def test_tomo_is_3d_ndarray(self, dimer_array):
        dimer = MTDimer(tomo=dimer_array, v_size=5.0, mmer_iso=0.3)
        assert isinstance(dimer.tomo, np.ndarray)
        assert dimer.tomo.ndim == 3

    def test_tomo_finite(self, dimer_array):
        dimer = MTDimer(tomo=dimer_array, v_size=5.0, mmer_iso=0.3)
        assert np.isfinite(dimer.tomo).all()

    def test_tomo_in_unit_range(self, dimer_array):
        dimer = MTDimer(tomo=dimer_array, v_size=5.0, mmer_iso=0.3)
        assert dimer.tomo.min() >= 0.0
        assert dimer.tomo.max() <= 1.0 + 1e-6

    def test_tomo_cube_shape(self, dimer_array):
        dimer = MTDimer(tomo=dimer_array, v_size=5.0, mmer_iso=0.3)
        s = dimer.tomo.shape
        assert s[0] == s[1] == s[2]

    def test_tomo_below_iso_is_zero(self, dimer_array):
        dimer = MTDimer(tomo=dimer_array, v_size=5.0, mmer_iso=0.3)
        below = (dimer.tomo > 0) & (dimer.tomo < 0.3)
        assert not below.any()


class TestMTDimerSurface:
    def test_vtp_has_points(self, dimer_array):
        dimer = MTDimer(tomo=dimer_array, v_size=5.0, mmer_iso=0.3)
        assert dimer.vtp.GetNumberOfPoints() > 0

    def test_vtp_bbox_centered_at_origin(self, dimer_array):
        dimer = MTDimer(tomo=dimer_array, v_size=5.0, mmer_iso=0.3)
        bounds = dimer.vtp.GetBounds()
        cx = 0.5 * (bounds[0] + bounds[1])
        cy = 0.5 * (bounds[2] + bounds[3])
        cz = 0.5 * (bounds[4] + bounds[5])
        # After centering to array midpoint and scaling by v_size,
        # a symmetric Gaussian blob should be within one voxel of origin.
        assert abs(cx) < dimer.v_size
        assert abs(cy) < dimer.v_size
        assert abs(cz) < dimer.v_size

    def test_vtp_scales_linearly_with_v_size(self, dimer_array):
        d1 = MTDimer(tomo=dimer_array, v_size=5.0, mmer_iso=0.3)
        d2 = MTDimer(tomo=dimer_array, v_size=10.0, mmer_iso=0.3)
        b1 = d1.vtp.GetBounds()
        b2 = d2.vtp.GetBounds()
        extent1 = b1[1] - b1[0]
        extent2 = b2[1] - b2[0]
        assert extent2 == pytest.approx(2.0 * extent1, rel=0.05)

    def test_vtp_z_longer_than_x(self, dimer_array):
        # Fixture is z-elongated (sigma_z=6 vs sigma_x=sigma_y=3).
        dimer = MTDimer(tomo=dimer_array, v_size=5.0, mmer_iso=0.3)
        bounds = dimer.vtp.GetBounds()
        extent_x = bounds[1] - bounds[0]
        extent_z = bounds[5] - bounds[4]
        assert extent_z > extent_x


# ---------------------------------------------------------------------------
# Validation
# ---------------------------------------------------------------------------


class TestMTDimerValidation:
    def test_nonpositive_v_size_raises(self, dimer_array):
        with pytest.raises(ValueError):
            MTDimer(tomo=dimer_array, v_size=0.0, mmer_iso=0.3)

    def test_iso_at_one_raises(self, dimer_array):
        with pytest.raises(ValueError):
            MTDimer(tomo=dimer_array, v_size=5.0, mmer_iso=1.0)

    def test_iso_at_zero_raises(self, dimer_array):
        with pytest.raises(ValueError):
            MTDimer(tomo=dimer_array, v_size=5.0, mmer_iso=0.0)


# ---------------------------------------------------------------------------
# radial_half_extent_A (inward extent, not the average of both)
# ---------------------------------------------------------------------------


class TestMTDimerRadialHalfExtent:
    def test_symmetric_blob_matches_average_formula(self):
        # _symmetric_blob is exactly symmetric along local +x:
        # the inward extent and the average of both
        # extents agree.
        array = _symmetric_blob()
        dimer = MTDimer(tomo=array, v_size=5.0, mmer_iso=0.3)
        b = dimer.vtp.GetBounds()
        inward = -b[0]
        full_half = 0.5 * (b[1] - b[0])
        assert dimer.radial_half_extent_A == pytest.approx(inward, abs=1e-6)
        assert dimer.radial_half_extent_A == pytest.approx(full_half, abs=1e-3)

    def test_asymmetric_blob_uses_the_inward_extent(self):
        # Blob centre shifted along local +x: the surface grows on
        # the +x side only, so the inward extent (-xmin) is smaller
        # than half the full x extent.
        array = _asymmetric_x_blob()
        dimer = MTDimer(tomo=array, v_size=5.0, mmer_iso=0.3)
        b = dimer.vtp.GetBounds()
        inward = -b[0]
        full_half = 0.5 * (b[1] - b[0])
        assert dimer.radial_half_extent_A == pytest.approx(inward, abs=1e-6)
        assert dimer.radial_half_extent_A < full_half
