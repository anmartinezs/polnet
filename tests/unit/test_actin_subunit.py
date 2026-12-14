"""Unit tests for ActinSubunit.

ActinSubunit inherits the density-array normalise/isosurface pipeline
from FootprintUnit unchanged; these tests cover the actin-specific
seam (the class identity and that the inherited loader/validation
behave as contracted through the ActinSubunit entry point). The
exhaustive loader behaviour is covered by tests/unit/test_mt_dimer.py.
"""

import numpy as np
import pytest

from polnet.sample.filaments.actin import ActinSubunit
from polnet.sample.filaments.footprint_unit import FootprintUnit

# ---------------------------------------------------------------------------
# Fixtures
# ---------------------------------------------------------------------------


def _subunit_array(shape=(24, 24, 48)):
    """Return a centred, z-elongated Gaussian blob density array."""
    cx, cy, cz = shape[0] / 2, shape[1] / 2, shape[2] / 2
    xs, ys, zs = np.indices(shape).astype(np.float32)
    r2 = (
        ((xs - cx) / 4.0) ** 2
        + ((ys - cy) / 4.0) ** 2
        + ((zs - cz) / 9.0) ** 2
    )
    return np.exp(-0.5 * r2).astype(np.float32)


@pytest.fixture
def subunit_array():
    return _subunit_array()


# ---------------------------------------------------------------------------
# Identity / contract
# ---------------------------------------------------------------------------


class TestActinSubunitIdentity:
    def test_is_footprint_unit(self, subunit_array):
        subunit = ActinSubunit(tomo=subunit_array, v_size=5.0, mmer_iso=0.3)
        assert isinstance(subunit, FootprintUnit)


# ---------------------------------------------------------------------------
# Density / surface (inherited pipeline, exercised via ActinSubunit)
# ---------------------------------------------------------------------------


class TestActinSubunitDensity:
    def test_tomo_is_3d_unit_range_cube(self, subunit_array):
        subunit = ActinSubunit(tomo=subunit_array, v_size=5.0, mmer_iso=0.3)
        tomo = subunit.tomo
        assert isinstance(tomo, np.ndarray) and tomo.ndim == 3
        assert tomo.shape[0] == tomo.shape[1] == tomo.shape[2]
        assert tomo.min() >= 0.0 and tomo.max() <= 1.0 + 1e-6

    def test_below_iso_is_zero(self, subunit_array):
        iso = 0.3
        subunit = ActinSubunit(tomo=subunit_array, v_size=5.0, mmer_iso=iso)
        nz = subunit.tomo[subunit.tomo > 0.0]
        assert nz.min() >= iso - 1e-6


# ---------------------------------------------------------------------------
# Validation (inherited from FootprintUnit)
# ---------------------------------------------------------------------------


class TestActinSubunitValidation:
    def test_bad_v_size_raises(self, subunit_array):
        with pytest.raises(ValueError):
            ActinSubunit(tomo=subunit_array, v_size=0.0, mmer_iso=0.3)

    def test_iso_out_of_range_raises(self, subunit_array):
        with pytest.raises(ValueError):
            ActinSubunit(tomo=subunit_array, v_size=5.0, mmer_iso=1.5)
