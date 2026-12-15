"""Sanity checks for lipid orientation.

:func:`orient_lipid` puts one lipid on a target direction and anchor point.

The directions below are **built by hand**: the ``+z`` axis and one oblique
unit vector, so every expected coordinate is an exact number that can be read
off the synthetic lipid and :data:`ATOL` below is floating-point headroom,
not measurement slack.

**Why the rotation is compared per index.** The synthetic fork's two tails are
mirror images about its axis, so the atom *set* is invariant under a 180
degree spin: it merely swaps the two tails. A test comparing the two clouds as
sets is therefore blind at exactly that angle, and would pass on a rotation
that did nothing at all. Comparing positions index by index is not blind, and
that is the form used here.
"""

import numpy as np
import pytest

from polnet.sample.membranes.lipid import Lipid, head_tail_axis
from tests.unit.synthetic_lipid import make_synthetic_lipid
from polnet.sample.membranes.placement import orient_lipid

# Every expected value here is exact by construction (see the module
# docstring); this is noise headroom, not measurement slack.
ATOL = 1e-9

Z_HAT = np.array([0.0, 0.0, 1.0])
OBLIQUE = np.array([1.0, 1.0, 1.0]) / np.sqrt(3.0)


@pytest.fixture(scope="module")
def lipid() -> Lipid:
    """Make the synthetic lipid at its default geometry: 9 atoms, 19 A body."""
    return make_synthetic_lipid()


def _distance_matrix(positions: np.ndarray) -> np.ndarray:
    """All pairwise atom-atom distances: the invariants of a rigid motion."""
    return np.linalg.norm(
        positions[:, None, :] - positions[None, :, :], axis=-1
    )


def _sorted_rows(positions: np.ndarray) -> np.ndarray:
    """Return the atom cloud as a canonically ordered point set.

    Sorted on coordinates rounded to 9 decimals, so that two clouds which
    agree to float noise cannot be ordered differently by that noise.
    """
    return positions[np.lexsort(np.round(positions, 9).T)]


# --- one lipid: orient_lipid ----------------------------------------------


def test_phosphorus_lands_exactly_on_the_anchor_point(lipid: Lipid) -> None:
    """The P is the centre of the rotation, so it maps exactly, not nearly."""
    anchor_point = np.array([13.0, -4.0, 250.0])

    placed = orient_lipid(lipid, OBLIQUE, anchor_point, azimuth=0.7)

    assert np.array_equal(placed.positions[placed.head_index], anchor_point)


@pytest.mark.parametrize(
    "target", [Z_HAT, -Z_HAT, OBLIQUE], ids=["+z", "-z", "oblique"]
)
def test_the_head_tail_axis_follows_the_target(
    lipid: Lipid, target: np.ndarray
) -> None:
    """The placed lipid points where it was asked to point.

    ``-z`` is not a bonus case: it is exactly what the outer monolayer asks
    for, and it is the one that goes through the antiparallel branch of the
    alignment.
    """
    placed = orient_lipid(lipid, target, np.array([1.0, 2.0, 3.0]), 0.4)

    assert np.allclose(head_tail_axis(placed), target, atol=ATOL)


def test_orientation_is_a_rigid_motion(lipid: Lipid) -> None:
    """Internal distances are preserved: a rotation, no scaling or shear.

    The elements ride along unchanged too, in the same order -- the render
    weights each atom by its element, so a permuted molecule would be a
    silent density bug rather than a visible geometric one.
    """
    placed = orient_lipid(lipid, OBLIQUE, np.array([-30.0, 12.0, 7.0]), 1.3)

    assert np.allclose(
        _distance_matrix(placed.positions), _distance_matrix(lipid.positions)
    )
    assert placed.elements == lipid.elements


def test_degenerate_alignments_stay_finite(lipid: Lipid) -> None:
    """``d = +e`` and ``d = -e`` have no rotation axis; both must still work.

    The cross product vanishes in each, so a formula that normalised it blind
    would hand back NaN for every atom. These are the two cases the alignment
    branches on.
    """
    axis = head_tail_axis(lipid)
    origin = np.zeros(3)

    same = orient_lipid(lipid, axis, origin, 0.0)
    opposite = orient_lipid(lipid, -axis, origin, 0.0)

    assert np.isfinite(same.positions).all()
    assert np.isfinite(opposite.positions).all()
    assert np.allclose(head_tail_axis(same), axis, atol=ATOL)
    assert np.allclose(head_tail_axis(opposite), -axis, atol=ATOL)


# --- the azimuth, compared per index (see the module docstring) -----------


def test_a_half_turn_azimuth_moves_the_atoms_per_index(lipid: Lipid) -> None:
    """Index by index, a 180 degree spin is not the identity."""
    at_zero = orient_lipid(lipid, Z_HAT, np.zeros(3), azimuth=0.0)
    at_pi = orient_lipid(lipid, Z_HAT, np.zeros(3), azimuth=np.pi)

    assert not np.allclose(at_zero.positions, at_pi.positions)


def test_the_half_turn_maps_the_atom_set_onto_itself(lipid: Lipid) -> None:
    """Document why the check above has to compare per index.

    The fork's two tails are mirror images, so the half turn permutes them:
    as *sorted point sets* the two clouds are identical. A set comparison
    would therefore pass on a spin that did nothing -- this is that blindness,
    made visible rather than left implicit.
    """
    at_zero = orient_lipid(lipid, Z_HAT, np.zeros(3), azimuth=0.0)
    at_pi = orient_lipid(lipid, Z_HAT, np.zeros(3), azimuth=np.pi)

    assert np.allclose(
        _sorted_rows(at_zero.positions),
        _sorted_rows(at_pi.positions),
        atol=ATOL,
    )


def test_a_generic_azimuth_moves_every_tail_atom(lipid: Lipid) -> None:
    """0.7 rad is no symmetry of the fork: only the P may stay put."""
    at_zero = orient_lipid(lipid, Z_HAT, np.zeros(3), azimuth=0.0)
    spun = orient_lipid(lipid, Z_HAT, np.zeros(3), azimuth=0.7)

    tails = [i for i in range(len(lipid.elements)) if i != lipid.head_index]
    displacement = np.linalg.norm(
        spun.positions[tails] - at_zero.positions[tails], axis=1
    )

    assert (displacement > 1e-3).all()
