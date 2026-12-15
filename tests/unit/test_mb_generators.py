"""Unit tests for SphGen, EllipGen, TorGen, MbGen, and Mb."""

import numpy as np
import pytest
import vtk

from polnet.sample.membranes.mb import Mb, MbError
from polnet.sample.membranes.mb_sphere import SphGen
from polnet.sample.membranes.mb_ellipsoid import EllipGen
from polnet.sample.membranes.mb_toroid import TorGen
from tests.conftest import TINY_SHAPE, V_SIZE

# ---------------------------------------------------------------------------
# Helper: build a generator with sane defaults for the tiny VOI
# ---------------------------------------------------------------------------


def _sph_gen(**overrides):
    defaults = dict(
        thick_rg=(25.0, 35.0),
        occ_rg=(0.001, 0.002),
        over_tol=0.0,
        min_rad=75.0,
        max_rad=200.0,
    )
    defaults.update(overrides)
    return SphGen(**defaults)


def _ellip_gen(**overrides):
    defaults = dict(
        thick_rg=(25.0, 35.0),
        occ_rg=(0.001, 0.002),
        over_tol=0.0,
        max_ecc=0.75,
        min_axis=75.0,
    )
    defaults.update(overrides)
    return EllipGen(**defaults)


def _tor_gen(**overrides):
    defaults = dict(
        thick_rg=(25.0, 35.0),
        occ_rg=(0.001, 0.002),
        over_tol=0.0,
        min_rad=75.0,
        max_rad=200.0,
    )
    defaults.update(overrides)
    return TorGen(**defaults)


# ---------------------------------------------------------------------------
# MbGen base-class validation
# ---------------------------------------------------------------------------


class TestMbGenValidation:
    def test_negative_thick_raises(self):
        with pytest.raises(ValueError, match="thick_rg"):
            _sph_gen(thick_rg=(-1.0, 10.0))

    def test_inverted_thick_range_raises(self):
        with pytest.raises(ValueError, match="thick_rg"):
            _sph_gen(thick_rg=(50.0, 10.0))

    def test_negative_occ_raises(self):
        with pytest.raises(ValueError, match="occ_rg"):
            _sph_gen(occ_rg=(-0.1, 0.5))

    def test_inverted_occ_range_raises(self):
        with pytest.raises(ValueError, match="occ_rg"):
            _sph_gen(occ_rg=(0.9, 0.1))


# ---------------------------------------------------------------------------
# SphGen._build
# ---------------------------------------------------------------------------


class TestSphGenBuild:
    def test_mask_shape(self, fixed_seed):
        gen = _sph_gen()
        mb = gen._build(TINY_SHAPE, V_SIZE)
        assert mb.mask.shape == TINY_SHAPE

    def test_mask_dtype_bool(self, fixed_seed):
        gen = _sph_gen()
        mb = gen._build(TINY_SHAPE, V_SIZE)
        assert mb.mask.dtype == bool

    def test_mask_has_nonzero_entries(self, fixed_seed):
        gen = _sph_gen()
        mb = gen._build(TINY_SHAPE, V_SIZE)
        assert mb.mask.sum() > 0

    def test_vtp_not_none(self, fixed_seed):
        gen = _sph_gen()
        mb = gen._build(TINY_SHAPE, V_SIZE)
        assert mb.vtp is not None
        assert isinstance(mb.vtp, vtk.vtkPolyData)

    def test_thick_in_range(self, fixed_seed):
        gen = _sph_gen(thick_rg=(25.0, 35.0))
        mb = gen._build(TINY_SHAPE, V_SIZE)
        assert 25.0 <= mb.thick <= 35.0


# ---------------------------------------------------------------------------
# MbGen stochastic methods
# ---------------------------------------------------------------------------


class TestMbGenStochastic:
    def test_rnd_occ_in_range(self):
        gen = _sph_gen(occ_rg=(0.001, 0.003))
        values = [gen.rnd_occ() for _ in range(200)]
        assert all(0.001 <= v <= 0.003 for v in values)


# ---------------------------------------------------------------------------
# EllipGen._build
# ---------------------------------------------------------------------------


class TestEllipGenBuild:
    def test_mask_has_nonzero_entries(self, fixed_seed):
        gen = _ellip_gen()
        mb = gen._build(TINY_SHAPE, V_SIZE)
        assert mb.mask.sum() > 0

    @pytest.mark.parametrize(
        "axes",
        [(15.0, 100.0, 100.0), (100.0, 10.0, 100.0), (100.0, 100.0, 0.0)],
        ids=["equal to half", "below half", "zero"],
    )
    def test_rejects_a_semi_axis_within_half_the_thickness(self, axes):
        """The inner semi-axis ``axis - thick / 2`` must be positive."""
        gen = _ellip_gen()
        with pytest.raises(MbError, match="half the bilayer thickness"):
            gen.build_from_params(
                TINY_SHAPE,
                V_SIZE,
                center=(160.0, 160.0, 160.0),
                axes=axes,
                rot_q=(1.0, 0.0, 0.0, 0.0),
                thick=30.0,
            )


# ---------------------------------------------------------------------------
# TorGen._build
# ---------------------------------------------------------------------------


class TestTorGenBuild:
    def test_mask_has_nonzero_entries(self, fixed_seed):
        gen = _tor_gen()
        mb = gen._build(TINY_SHAPE, V_SIZE)
        assert isinstance(mb, Mb)
        assert mb.mask.sum() > 0


# ---------------------------------------------------------------------------
# Mb.masking
# ---------------------------------------------------------------------------


class TestMbMasking:
    def _make_mb(self):
        """Build one sphere membrane for masking tests."""
        import random as _random

        _random.seed(0)
        np.random.seed(0)
        gen = _sph_gen()
        return gen._build(TINY_SHAPE, V_SIZE)

    def test_masking_zeros_mask_where_false(self):
        mb = self._make_mb()
        ext_mask = np.ones(TINY_SHAPE, dtype=bool)
        # Carve out a corner
        ext_mask[:10, :10, :10] = False
        mb.masking(ext_mask)
        assert not np.any(mb.mask[:10, :10, :10])

    def test_masking_wrong_dtype_raises(self):
        mb = self._make_mb()
        bad_mask = np.ones(TINY_SHAPE, dtype=np.uint8)
        with pytest.raises(TypeError):
            mb.masking(bad_mask)

    def test_masking_wrong_shape_raises(self):
        mb = self._make_mb()
        bad_mask = np.ones((10, 10, 10), dtype=bool)
        with pytest.raises(ValueError):
            mb.masking(bad_mask)

    def test_masking_with_full_true_mask_is_noop(self):
        mb = self._make_mb()
        mask_before = mb.mask
        mb.masking(np.ones(TINY_SHAPE, dtype=bool))
        np.testing.assert_array_equal(mb.mask, mask_before)


# ---------------------------------------------------------------------------
# Mb constructor validation
# ---------------------------------------------------------------------------


class TestMbValidation:
    def test_invalid_voi_shape_raises(self):
        with pytest.raises(TypeError):
            Mb(
                (60, 60),
                10.0,
                30.0,
                np.zeros((60, 60), dtype=bool),
                vtk.vtkPolyData(),
            )

    def test_nonpositive_v_size_raises(self):
        shape = (10, 10, 10)
        with pytest.raises(ValueError):
            Mb(
                shape,
                0.0,
                30.0,
                np.zeros(shape, dtype=bool),
                vtk.vtkPolyData(),
            )

    def test_mismatched_mask_shape_raises(self):
        shape = (10, 10, 10)
        with pytest.raises(ValueError):
            Mb(
                shape,
                10.0,
                30.0,
                np.zeros((5, 5, 5), dtype=bool),
                vtk.vtkPolyData(),
            )
