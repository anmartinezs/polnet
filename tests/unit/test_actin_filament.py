"""Rise, off-axis radius and twist measured off a grown ``HelixFiber``.

Also checks the transported twist invariant under both a near-straight and a
strongly bent worm-like-chain build.

Builds filaments with the real, PDB-derived subunit template and the
derived ``hp_len``, grows them, and measures rise, twist and
off-axis radius directly off the placed monomers -- not off any
intermediate synthetic quaternion.
"""

import math
import random

import numpy as np
import pytest

from polnet.sample.filaments.actin.factory import load_actin_subunit
from polnet.sample.filaments.actin.filament import HelixFiber
from polnet.sample.filaments.actin.frames import transport_quat
from polnet.sample.filaments.actin.rules import period_from_twist
from polnet.utils.affine import rot_vect_quat, vector_module

V_SIZE = 10.0
N_GROWTH_STEPS = 8

Z = np.asarray((0.0, 0.0, 1.0))
TWIST_DEG = -166.62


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
    for _ in range(N_GROWTH_STEPS):
        data = fiber.gen_new_monomer(over_tolerance=1.0)
        assert data is not None
        fiber.add_monomer(*data)
    return fiber, mz_len


class TestFilamentVerificationTable:
    """Axial rise and off-axis radius measured off one build."""

    def test_axial_rise_per_unit(self, grown_fiber):
        fiber, mz_len = grown_fiber
        for i in range(fiber.num_mmers - 1):
            c0 = np.asarray(fiber.get_mmer_center(i))
            c1 = np.asarray(fiber.get_mmer_center(i + 1))
            rise = vector_module(c1 - c0)
            assert rise == pytest.approx(mz_len, abs=1e-6)

    def test_off_axis_radius(self, grown_fiber):
        """Distance from each unit's own centre of mass to the
        centreline, along its own growth step's tangent.

        Target 15.78 A, tolerance 3.0 A. Reported, not
        widened, if it falls outside: the growth direction, the
        candidate/earlier convention and the tangent sign are all
        already pinned by the rise assertion above, so a failure
        here would be a real geometry regression.
        """
        fiber, _ = grown_fiber
        radii = []
        for i in range(fiber.num_mmers - 1):
            c0 = np.asarray(fiber.get_mmer_center(i))
            c1 = np.asarray(fiber.get_mmer_center(i + 1))
            tangent = (c1 - c0) / vector_module(c1 - c0)
            cm = np.asarray(fiber.get_monomer(i).center_mass)
            offset = cm - c0
            offset = offset - np.dot(offset, tangent) * tangent
            radii.append(vector_module(offset))
        radii = np.asarray(radii)
        print(f"off-axis radius per unit: {radii}")
        assert np.all(np.abs(radii - 15.78) < 3.0)


# ---------------------------------------------------------------------------
# Transported twist: the relative twist between
# consecutive units, measured after parallel-transporting the earlier
# unit's radial onto the later tangent, is exactly the derived azimuth
# step -166.62 deg, on any path -- straight or strongly bent.
# ---------------------------------------------------------------------------


def _grow_fiber(actin_params, registry, p_length, n_units, seed):
    """Grow a real-template fiber of exactly n_units monomers."""
    random.seed(seed)
    np.random.seed(seed)
    subunit = load_actin_subunit(actin_params, V_SIZE, registry)
    mz_len = actin_params["HX_MZ_LEN"]
    hp_len = period_from_twist(mz_len, actin_params["ACT_TWIST_DEG"])
    fiber = HelixFiber(
        subunit.vtp,
        p_length,
        hp_len,
        mz_len,
        (0, 0, 0),
        vz=(0, 0, 1),
        rot_rand=False,
    )
    for _ in range(n_units - 1):
        data = fiber.gen_new_monomer(over_tolerance=1.0)
        assert data is not None, "over_tolerance=1.0, no VOI: must not reject"
        fiber.add_monomer(*data)
    assert fiber.num_mmers == n_units
    return fiber


def _transported_twist_angles(fiber):
    """Signed twist (deg) between every consecutive unit pair.

    For units i, i+1: the radial r_i (the unit's own centroid minus
    its centreline point, projected perpendicular to its own
    tangent t_i) is parallel-transported onto t_{i+1}, and the
    signed angle from the transported r_i to r_{i+1}, measured about
    t_{i+1}, is returned for every pair -- including the seed pair.
    """
    radials, tangents = [], []
    for i in range(fiber.num_mmers):
        q_i = np.asarray(fiber.get_mmer_rotation(i))
        t_i = rot_vect_quat(Z, q_i)
        t_i = t_i / vector_module(t_i)
        cm = np.asarray(fiber.get_monomer(i).center_mass)
        center = np.asarray(fiber.get_mmer_center(i))
        r_i = cm - center
        r_i = r_i - np.dot(r_i, t_i) * t_i
        radials.append(r_i)
        tangents.append(t_i)

    angles = []
    for i in range(fiber.num_mmers - 1):
        r_i, t_i = radials[i], tangents[i]
        r_i1, t_i1 = radials[i + 1], tangents[i + 1]
        r_transported = rot_vect_quat(r_i, transport_quat(t_i, t_i1))
        u = r_transported / vector_module(r_transported)
        v = r_i1 / vector_module(r_i1)
        angle = math.degrees(
            math.atan2(
                float(np.dot(np.cross(u, v), t_i1)), float(np.dot(u, v))
            )
        )
        angles.append(angle)
    return np.asarray(angles)


class TestTransportedTwistInvariant:
    N_UNITS = 25

    def test_straight_build(self, actin_params, registry):
        fiber = _grow_fiber(
            actin_params,
            registry,
            p_length=1.77e5,
            n_units=self.N_UNITS,
            seed=1,
        )
        angles = _transported_twist_angles(fiber)
        max_dev = float(np.max(np.abs(angles - TWIST_DEG)))
        print(f"straight build max twist deviation: {max_dev} deg")
        assert max_dev < 0.01

    def test_strongly_bent_build(self, actin_params, registry):
        fiber = _grow_fiber(
            actin_params,
            registry,
            p_length=1500.0,
            n_units=self.N_UNITS,
            seed=1,
        )
        angles = _transported_twist_angles(fiber)
        max_dev = float(np.max(np.abs(angles - TWIST_DEG)))
        print(f"strongly bent build max twist deviation: {max_dev} deg")
        assert max_dev < 0.01
