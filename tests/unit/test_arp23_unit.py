"""Unit tests for Arp23Unit.

Arp23Unit inherits the density-array normalise/isosurface pipeline
from FootprintUnit unchanged (the same seam ActinSubunit and MTDimer
share); the exhaustive loader behaviour is covered by
tests/unit/test_mt_dimer.py. These tests cover the Arp2/3-specific
seam: class identity, and the frame-T contract (the real
``7tpt_arp23`` registry footprint must load to a non-empty,
box-centred density), a contract that fails silently if broken,
like the one of the actin subunit template.
"""

import numpy as np
import pytest
import vtk

from polnet.sample.filaments.actin import Arp23Unit
from polnet.sample.filaments.footprint_unit import FootprintUnit
from polnet.templates import cache as template_cache

# ---------------------------------------------------------------------------
# Fixtures
# ---------------------------------------------------------------------------


def _arp_array(shape=(20, 20, 20)):
    """Return a centred, roughly isotropic Gaussian blob density array."""
    cx, cy, cz = shape[0] / 2, shape[1] / 2, shape[2] / 2
    xs, ys, zs = np.indices(shape).astype(np.float32)
    r2 = (
        ((xs - cx) / 4.0) ** 2
        + ((ys - cy) / 4.0) ** 2
        + ((zs - cz) / 5.0) ** 2
    )
    return np.exp(-0.5 * r2).astype(np.float32)


@pytest.fixture
def arp_array():
    return _arp_array()


# ---------------------------------------------------------------------------
# Identity / contract
# ---------------------------------------------------------------------------


class TestArp23UnitIdentity:
    def test_is_footprint_unit(self, arp_array):
        arp = Arp23Unit(tomo=arp_array, v_size=5.0, mmer_iso=0.3)
        assert isinstance(arp, FootprintUnit)


# ---------------------------------------------------------------------------
# Density / surface (inherited pipeline, exercised via Arp23Unit)
# ---------------------------------------------------------------------------


class TestArp23UnitDensity:
    def test_tomo_is_3d_unit_range_cube(self, arp_array):
        arp = Arp23Unit(tomo=arp_array, v_size=5.0, mmer_iso=0.3)
        tomo = arp.tomo
        assert isinstance(tomo, np.ndarray) and tomo.ndim == 3
        assert tomo.shape[0] == tomo.shape[1] == tomo.shape[2]
        assert tomo.min() >= 0.0 and tomo.max() <= 1.0 + 1e-6

    def test_below_iso_is_zero(self, arp_array):
        iso = 0.3
        arp = Arp23Unit(tomo=arp_array, v_size=5.0, mmer_iso=iso)
        nz = arp.tomo[arp.tomo > 0.0]
        assert nz.min() >= iso - 1e-6


# ---------------------------------------------------------------------------
# Validation (inherited from FootprintUnit)
# ---------------------------------------------------------------------------


class TestArp23UnitValidation:
    def test_bad_v_size_raises(self, arp_array):
        with pytest.raises(ValueError):
            Arp23Unit(tomo=arp_array, v_size=0.0, mmer_iso=0.3)

    def test_iso_out_of_range_raises(self, arp_array):
        with pytest.raises(ValueError):
            Arp23Unit(tomo=arp_array, v_size=5.0, mmer_iso=1.5)


# ---------------------------------------------------------------------------
# Real 7tpt_arp23 registry entry: the frame-T contract (arp23/unit.py)
# ---------------------------------------------------------------------------


@pytest.fixture(scope="class")
def arp23_unit(registry):
    footprint = template_cache.footprint(registry, "7tpt_arp23", 10.0)
    return Arp23Unit(tomo=footprint, v_size=10.0, mmer_iso=0.1)


class TestRealArp23Template:
    """Loads the production template registry footprint for 7tpt_arp23.

    Frame T (``arp23/unit.py``): 7TPT's deposited orientation, centroid at
    the local origin, no extra rotation applied. Unlike the actin
    subunit template (which is deliberately off-axis by
    ``ACT_LOCAL_AZIMUTH``), a mis-centred Arp2/3 entry fails exactly
    as silently -- wrong geometry, no exception -- so this is
    asserted directly against the loaded density rather than taken
    on trust.
    """

    def test_isosurface_nonempty(self, arp23_unit):
        assert isinstance(arp23_unit.vtp, vtk.vtkPolyData)
        assert arp23_unit.vtp.GetNumberOfPoints() > 0
        assert arp23_unit.vtp.GetNumberOfCells() > 0

    def test_density_centroid_within_5A_of_box_centre(self, arp23_unit):
        tomo = arp23_unit.tomo
        mass = tomo.sum()
        assert mass > 0.0
        idx = np.indices(tomo.shape, dtype=np.float64)
        centroid_vox = np.array(
            [(idx[i] * tomo).sum() / mass for i in range(3)]
        )
        box_centre_vox = 0.5 * (np.asarray(tomo.shape, dtype=np.float64) - 1)
        offset_A = (centroid_vox - box_centre_vox) * arp23_unit.v_size
        assert np.all(np.abs(offset_A) < 5.0), offset_A
