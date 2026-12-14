"""Tests of :class:`~polnet.sample.polymers.tolerance.OverlapTolerance`."""

import dataclasses

import pytest

from polnet.sample.polymers import OverlapTolerance

# ---------------------------------------------------------------------------
# Field validation
# ---------------------------------------------------------------------------


class TestOverlapToleranceValidation:
    @pytest.mark.parametrize("field", ["intra", "inter", "boundary"])
    def test_accepts_lower_bound(self, field):
        kwargs = dict(intra=0.5, inter=0.5, boundary=0.5)
        kwargs[field] = 0.0
        tol = OverlapTolerance(**kwargs)
        assert getattr(tol, field) == 0.0

    @pytest.mark.parametrize("field", ["intra", "inter", "boundary"])
    def test_accepts_upper_bound(self, field):
        """1.0 is allowed: it disables the corresponding check."""
        kwargs = dict(intra=0.5, inter=0.5, boundary=0.5)
        kwargs[field] = 1.0
        tol = OverlapTolerance(**kwargs)
        assert getattr(tol, field) == 1.0

    @pytest.mark.parametrize("field", ["intra", "inter", "boundary"])
    def test_rejects_below_lower_bound(self, field):
        kwargs = dict(intra=0.5, inter=0.5, boundary=0.5)
        kwargs[field] = -0.01
        with pytest.raises(ValueError):
            OverlapTolerance(**kwargs)

    @pytest.mark.parametrize("field", ["intra", "inter", "boundary"])
    def test_rejects_above_upper_bound(self, field):
        kwargs = dict(intra=0.5, inter=0.5, boundary=0.5)
        kwargs[field] = 1.01
        with pytest.raises(ValueError):
            OverlapTolerance(**kwargs)


# ---------------------------------------------------------------------------
# uniform
# ---------------------------------------------------------------------------


class TestOverlapToleranceUniform:
    def test_uniform_sets_all_three_fields(self):
        tol = OverlapTolerance.uniform(0.3)
        assert tol.intra == pytest.approx(0.3)
        assert tol.inter == pytest.approx(0.3)
        assert tol.boundary == pytest.approx(0.3)

    def test_uniform_validates_range(self):
        with pytest.raises(ValueError):
            OverlapTolerance.uniform(1.5)

    def test_uniform_accepts_int(self):
        tol = OverlapTolerance.uniform(0)
        assert tol == OverlapTolerance(intra=0.0, inter=0.0, boundary=0.0)


# ---------------------------------------------------------------------------
# coerce
# ---------------------------------------------------------------------------


class TestOverlapToleranceCoerce:
    def test_coerce_passes_through_overlap_tolerance(self):
        tol = OverlapTolerance(intra=0.1, inter=0.2, boundary=0.3)
        assert OverlapTolerance.coerce(tol) is tol

    def test_coerce_wraps_float(self):
        tol = OverlapTolerance.coerce(0.4)
        assert tol == OverlapTolerance.uniform(0.4)

    def test_coerce_wraps_int(self):
        tol = OverlapTolerance.coerce(0)
        assert tol == OverlapTolerance.uniform(0.0)

    def test_coerce_rejects_other_types(self):
        with pytest.raises(TypeError):
            OverlapTolerance.coerce("0.5")

    def test_coerce_rejects_none(self):
        with pytest.raises(TypeError):
            OverlapTolerance.coerce(None)


# ---------------------------------------------------------------------------
# Frozenness
# ---------------------------------------------------------------------------


class TestOverlapToleranceFrozen:
    def test_fields_cannot_be_reassigned(self):
        tol = OverlapTolerance.uniform(0.1)
        with pytest.raises(dataclasses.FrozenInstanceError):
            tol.intra = 0.9
