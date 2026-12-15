"""Sanity checks for pivotal-plane leaflet sampling.

Sampling each leaflet on its own ``d = +/-offset`` surface makes the
*phosphorus* areal density curvature-invariant, but leaves the all-atom
head-peak asymmetry **outer-brighter** (1.13 at r = 200 A rising to 1.39 at
r = 75 A), while real curved bilayers are mildly *inner*-brighter: a
monolayer's area per lipid is invariant under bending at its **pivotal
(neutral) plane**, a few A inward of the phosphate, not at the
phosphate plane.

This module pins the option that samples at the pivotal plane. Three
things have to hold at once and each has its own test:

* the **phosphate-plane placement is a special case** --
  ``sampling_depth_a=offset`` is the ``sampling_depth_a=None`` placement
  again, so the pivotal path degenerates onto it rather than approximating
  it;
* the **phosphorus still lands on the phosphate plane**. Only the count and the
  lateral arrangement move to the pivotal surface; the molecule does not. This
  is the one claim that would be silently violated by a plausible
  implementation, and it is checked against the *analytic* distance to the
  surface rather than the field the placement itself used;
* the **area per lipid is uniform between leaflets at the pivotal plane** --
  the uniformity criterion, asked at the surface that governs it.
  The same measurement at the phosphate plane is deliberately *not* uniform
  under pivotal sampling, and that contrast is asserted too, so the test fails
  if the option quietly does nothing.

The area reference is a **closed form**, not a quadrature: every areal test
here runs on a sphere, whose parallel surface at signed distance ``t`` has area
exactly ``4 pi (r + t)^2``. The ellipsoid appears only in a count-ratio test,
where no area is needed. Surfaces are centred **off the origin**, following
``test_engine_place_leaflet.py``: a surface on the origin would hide a dropped
centre.

Every field is built with the **analytic** generator
(``tests/unit/analytic_fields.py``), so a failure here is a failure of
placement and not of a field approximation.

Lengths are in A.
"""

import numpy as np
import pytest

from polnet.sample.membranes.field import (
    analytic_signed_distance,
    marching_cubes,
)
from tests.unit.analytic_fields import analytic_signed_distance_field
from polnet.sample.membranes.lipid import (
    DEFAULT_OFFSET_A,
    PIVOTAL_DEPTH_A,
    Lipid,
)
from tests.unit.synthetic_lipid import make_synthetic_lipid
from polnet.sample.membranes.placement import place_bilayer_on_field
from polnet.sample.membranes.sampling import mesh_area
from polnet.sample.membranes.surfaces import Ellipsoid, Sphere

# The analytic generator's grid voxel
# (``analytic_fields.DEFAULT_DISTANCE_VOXEL_A``).
VOXEL_A = 5.0

SEED = 0

OFFSET_A = DEFAULT_OFFSET_A
Z0_A = PIVOTAL_DEPTH_A

SPHERE_RADIUS_A = 200.0

# How far a placed phosphorus may sit from the exact ``|d| = offset`` surface.
# The anchors inherit the marching-cubes tolerance of the iso-surface they were
# sampled on: measured, both paths land inside 0.051 A on the sphere below --
# 0.050 A on the phosphate plane, 0.049 A on the pivotal one. The bound is set
# just above the *default* path's own error on purpose, so pivotal sampling is
# held to the standard the phosphate-plane placement meets and not to a
# looser one invented for it.
ANCHOR_TOLERANCE_A = 0.1

# Poisson-disk sampling of two independently meshed surfaces does not hit an
# area ratio exactly; 1 % covers the realised spread (measured: 3e-5 on the
# sphere's count ratio, 0.002 % on the area per lipid).
RATIO_TOLERANCE = 0.01

# How far from 1 the area-per-lipid ratio must sit on the surface that was
# *not* sampled, for the trade between the two reference surfaces to count as
# demonstrated. On this sphere the two skews are 5.2 % (phosphate sampling read
# at the pivotal plane) and 5.4 % (pivotal sampling read at the phosphate
# plane), against under 0.01 % on the sampled surface -- a factor of ~500. The
# bound is set at 4 %, four times ``RATIO_TOLERANCE`` and comfortably under the
# measured value, so the test asks for a separation rather than for the
# measurement itself.
MIN_SKEW = 0.04


def parallel_sphere_area(radius: float, offset: float) -> float:
    """Area of a sphere's parallel surface at signed distance ``offset``.

    The exact reference the areal tests divide by, and it shares no code with
    anything under test: a sphere pushed ``t`` along its own outward normal is
    a sphere of radius ``r + t``.
    """
    return 4.0 * np.pi * (radius + offset) ** 2


def area_per_lipid(count: int, radius: float, depth: float) -> float:
    """Area per lipid in A^2 of one leaflet, measured at depth ``|d|``.

    ``depth`` is signed by the caller: ``+`` for the outer leaflet's surface,
    ``-`` for the inner one's.
    """
    return parallel_sphere_area(radius, depth) / count


def tail_termini(leaflet) -> np.ndarray:
    """``(N, 3)`` position of each placed lipid's outermost tail atom.

    The atom furthest from the phosphorus, exactly as
    ``test_engine_place_leaflet.py`` defines it: a bare ``Lipid`` carries no
    bond topology, so "the tail end" is geometric.
    """
    out = np.empty((len(leaflet.placed), 3), dtype=np.float64)
    for index, record in enumerate(leaflet.placed):
        positions = record.lipid.positions
        head = positions[record.lipid.head_index]
        out[index] = positions[
            int(np.argmax(np.linalg.norm(positions - head, axis=1)))
        ]
    return out


# --- fixtures -------------------------------------------------------------


@pytest.fixture(scope="module")
def lipid() -> Lipid:
    """Make the synthetic lipid at its default geometry: 9 atoms, 19 A body."""
    return make_synthetic_lipid()


@pytest.fixture(scope="module")
def sphere() -> Sphere:
    """Return a sphere of r = 200 A, off the origin."""
    return Sphere([7.0, -11.0, 13.0], SPHERE_RADIUS_A)


@pytest.fixture(scope="module")
def sphere_field(sphere):
    """Return the sphere's true signed distance field at the 5 A voxel."""
    return analytic_signed_distance_field(sphere, VOXEL_A)


@pytest.fixture(scope="module")
def phosphate(sphere_field, lipid):
    """Sample both leaflets at ``d = +/-offset``: the default placement."""
    return place_bilayer_on_field(
        sphere_field, lipid, rng=np.random.default_rng(SEED)
    )


@pytest.fixture(scope="module")
def pivotal(sphere_field, lipid):
    """Sample the same bilayer at the measured pivotal plane instead."""
    return place_bilayer_on_field(
        sphere_field,
        lipid,
        sampling_depth_a=Z0_A,
        rng=np.random.default_rng(SEED),
    )


@pytest.fixture(scope="module")
def ellipsoid_field():
    """Distance field of an ellipsoid 220 x 150 x 100 A, off the origin.

    Its a-tip carries the smallest principal radius of curvature in the
    repertoire (~45 A), so it is where the choice of sampling surface bites
    hardest.
    """
    return analytic_signed_distance_field(
        Ellipsoid([5.0, -7.0, 11.0], [220.0, 150.0, 100.0]), VOXEL_A
    )


# --- the default is untouched ---------------------------------------------


def test_the_default_still_samples_the_phosphate_plane(
    sphere_field, lipid, phosphate
) -> None:
    """``sampling_depth_a=offset`` is the default placement, atom for atom.

    The strongest available statement that the option is additive: the two
    runs share a seed, so every draw must line up -- same counts, same anchors
    to the bit, same azimuths, same conformer indices. If the parameter
    perturbed the RNG or the sampler, or rebuilt an array the default path
    passes through untouched, one of these would move.
    """
    same = place_bilayer_on_field(
        sphere_field,
        lipid,
        sampling_depth_a=OFFSET_A,
        rng=np.random.default_rng(SEED),
    )

    assert len(same.outer) == len(phosphate.outer)
    assert len(same.inner) == len(phosphate.inner)
    for leaflet, reference in (
        (same.outer, phosphate.outer),
        (same.inner, phosphate.inner),
    ):
        assert np.array_equal(leaflet.anchors, reference.anchors)
        assert [record.azimuth for record in leaflet] == [
            record.azimuth for record in reference
        ]
        assert [record.conformer_index for record in leaflet] == [
            record.conformer_index for record in reference
        ]
        for record, expected in zip(leaflet, reference):
            assert np.array_equal(
                record.lipid.positions, expected.lipid.positions
            )

    assert same.outer_mesh_area_a2 == phosphate.outer_mesh_area_a2
    assert same.inner_mesh_area_a2 == phosphate.inner_mesh_area_a2


def test_the_record_distinguishes_asked_for_from_coincident(
    phosphate, pivotal
) -> None:
    """``None`` and ``offset`` place the same bilayer but are recorded apart.

    A scene has to be able to say *why* it looks the way it does, and "the
    caller asked for the phosphate plane" is a different fact from "the caller
    asked for nothing".
    """
    assert phosphate.sampling_depth_a is None
    assert pivotal.sampling_depth_a == pytest.approx(Z0_A)


# --- the phosphorus does not move -----------------------------------------


@pytest.mark.parametrize(
    "leaflet_name, sign", [("outer", +1.0), ("inner", -1.0)]
)
def test_the_phosphorus_still_lands_on_the_phosphate_plane(
    sphere, pivotal, leaflet_name, sign
) -> None:
    """Pivotal sampling moves the *count*, never the molecule.

    Checked against ``analytic_signed_distance`` -- the exact distance to the
    surface -- and not against the gridded field the placement itself read, so
    a shift that merely agreed with its own interpolation would still fail.
    """
    anchors = getattr(pivotal, leaflet_name).anchors
    distance = analytic_signed_distance(sphere, anchors)

    assert np.all(np.sign(distance) == sign)
    assert np.abs(np.abs(distance) - OFFSET_A).max() < ANCHOR_TOLERANCE_A


def test_the_pivotal_anchors_are_no_worse_placed_than_the_default_ones(
    sphere, phosphate, pivotal
) -> None:
    """The extra shift costs nothing in accuracy.

    ``d`` is a distance, so ``|grad d| = 1`` and pushing a point along its own
    normal is a translation down a straight ray, not an integration: the shift
    is exact and the anchors inherit only the marching-cubes error of the
    surface they were sampled on. If the shift were being integrated, or taken
    along a normal evaluated somewhere else, this margin would widen.
    """

    def worst(placement) -> float:
        return max(
            float(
                np.abs(
                    np.abs(analytic_signed_distance(sphere, leaflet.anchors))
                    - OFFSET_A
                ).max()
            )
            for leaflet in (placement.outer, placement.inner)
        )

    assert worst(pivotal) <= worst(phosphate) + 0.01


def test_the_tails_still_point_toward_the_membrane_skeleton(
    sphere, pivotal
) -> None:
    """Every tail terminus sits nearer ``d = 0`` than its own phosphorus.

    The one sign error in this module that would still look plausible in a
    render (``placement.py``, module docstring). Re-pinned here
    because pivotal sampling touches the code path that carries the sign.
    """
    for leaflet in (pivotal.outer, pivotal.inner):
        head = np.abs(analytic_signed_distance(sphere, leaflet.anchors))
        tail = np.abs(analytic_signed_distance(sphere, tail_termini(leaflet)))
        assert np.all(tail < head)


# --- the count follows the pivotal plane ----------------------------------


def test_the_sampled_surface_is_the_pivotal_one(pivotal) -> None:
    """The meshed areas the counts came from are the ``d = +/-z0`` areas.

    Against the closed form ``4 pi (r +/- z0)^2``. This is what makes the next
    test's prediction more than a curve fit: the count ratio follows the
    pivotal areas *because those are the surfaces that were meshed*.
    """
    assert pivotal.outer_mesh_area_a2 == pytest.approx(
        parallel_sphere_area(SPHERE_RADIUS_A, +Z0_A), rel=1e-3
    )
    assert pivotal.inner_mesh_area_a2 == pytest.approx(
        parallel_sphere_area(SPHERE_RADIUS_A, -Z0_A), rel=1e-3
    )


def test_the_leaflet_ratio_moves_toward_one_and_lands_where_predicted(
    phosphate, pivotal
) -> None:
    """Outer/inner follows ``((r + z0) / (r - z0))^2``.

    That is below the ratio of the phosphate-plane sampling.

    Both halves matter. That the ratio *falls* is the correction; that it
    lands on the pivotal-area prediction rather than somewhere between is what
    says the correction is the intended geometric one and not a sampling
    accident.
    """
    predicted = ((SPHERE_RADIUS_A + Z0_A) / (SPHERE_RADIUS_A - Z0_A)) ** 2
    realised = len(pivotal.outer) / len(pivotal.inner)
    before = len(phosphate.outer) / len(phosphate.inner)

    assert realised == pytest.approx(predicted, rel=RATIO_TOLERANCE)
    assert 1.0 < realised < before


def test_the_ellipsoid_leaflet_ratio_moves_toward_one_too(
    ellipsoid_field, lipid
) -> None:
    """The same on a surface with no closed form and a much sharper tip."""
    before = place_bilayer_on_field(
        ellipsoid_field, lipid, rng=np.random.default_rng(SEED)
    )
    after = place_bilayer_on_field(
        ellipsoid_field,
        lipid,
        sampling_depth_a=Z0_A,
        rng=np.random.default_rng(SEED),
    )

    assert (
        1.0
        < len(after.outer) / len(after.inner)
        < len(before.outer) / len(before.inner)
    )


# --- the uniformity criterion, at the surface that governs it -------------


def test_the_area_per_lipid_is_uniform_between_leaflets_at_the_pivotal_plane(
    pivotal,
) -> None:
    """64 A^2 per lipid on both leaflets, measured at ``d = +/-z0``.

    The uniformity criterion, asked at the physically correct surface. The
    areas are the closed form, not the meshed ones: dividing the count by
    the very area the sampler derived it from would return 1/64 by
    construction and test nothing.
    """
    outer = area_per_lipid(len(pivotal.outer), SPHERE_RADIUS_A, +Z0_A)
    inner = area_per_lipid(len(pivotal.inner), SPHERE_RADIUS_A, -Z0_A)

    assert outer == pytest.approx(inner, rel=RATIO_TOLERANCE)
    assert outer == pytest.approx(64.0, rel=RATIO_TOLERANCE)
    assert inner == pytest.approx(64.0, rel=RATIO_TOLERANCE)


def test_the_two_sampling_planes_trade_which_surface_is_uniform(
    phosphate, pivotal
) -> None:
    """Uniformity moves from the phosphate plane to the pivotal one.

    The trade is the whole content of the option, so it is asserted in both
    directions: whichever surface was sampled is the uniform one, and the
    other is not. A no-op implementation -- one that accepted the parameter
    and ignored it -- passes every other test in this file about the pivotal
    placement and fails this one.
    """
    for placement, uniform_at, non_uniform_at in (
        (phosphate, OFFSET_A, Z0_A),
        (pivotal, Z0_A, OFFSET_A),
    ):
        outer = len(placement.outer)
        inner = len(placement.inner)
        uniform = area_per_lipid(
            outer, SPHERE_RADIUS_A, +uniform_at
        ) / area_per_lipid(inner, SPHERE_RADIUS_A, -uniform_at)
        skewed = area_per_lipid(
            outer, SPHERE_RADIUS_A, +non_uniform_at
        ) / area_per_lipid(inner, SPHERE_RADIUS_A, -non_uniform_at)

        assert uniform == pytest.approx(1.0, rel=RATIO_TOLERANCE)
        assert abs(skewed - 1.0) > MIN_SKEW


# --- refusals and the degenerate leaflet ----------------------------------


@pytest.mark.parametrize("depth", [0.0, -1.0, OFFSET_A + 0.1, 1e4])
def test_a_sampling_depth_outside_the_head_is_refused(
    sphere_field, lipid, depth
) -> None:
    """The pivotal plane of a phospholipid lies at or inside its phosphate.

    A depth above the offset would sample outside the head group and then pull
    every phosphorus *inward* to reach ``|d| = offset``, which is not pivotal
    sampling under another name -- it is a different model. Refused rather
    than allowed to produce a plausible-looking render.
    """
    with pytest.raises(ValueError, match="sampling_depth_a"):
        place_bilayer_on_field(
            sphere_field,
            lipid,
            sampling_depth_a=depth,
            rng=np.random.default_rng(SEED),
        )


def test_a_leaflet_with_no_phosphate_plane_is_left_empty(lipid) -> None:
    """A pivotal surface without a phosphate surface places nothing.

    The ``d = +/-depth`` surfaces outlive the ``d = +/-offset`` ones, so a
    component can be thick enough to carry a pivotal plane and too thin to
    carry the phosphate plane its lipids' heads have to reach. Populating it
    would push every head past the medial axis and out the far side. The
    phosphate-plane placement answers a leaflet with no surface of its own
    with an empty leaflet rather than an exception; so does this.

    The geometry is deliberately unphysical -- offset 110 A on a sphere of
    r = 100 A -- because with POPC's real 19.55 / 15.13 A the window between
    the two surfaces is under 4.5 A and a 5 A grid cannot resolve it. What is
    under test is the guard, not the lipid.
    """
    surface = Sphere([3.0, 5.0, -2.0], 100.0)
    field = analytic_signed_distance_field(surface, VOXEL_A, offset=110.0)

    # The premise: the pivotal surface exists and the phosphate one does not.
    assert mesh_area(marching_cubes(field, -60.0)) > 0.0
    assert mesh_area(marching_cubes(field, -110.0)) == 0.0

    placement = place_bilayer_on_field(
        field,
        lipid,
        offset=110.0,
        sampling_depth_a=60.0,
        rng=np.random.default_rng(SEED),
    )

    assert len(placement.inner) == 0
    assert placement.inner_mesh_area_a2 == 0.0
    assert len(placement.outer) > 0


def test_the_same_seed_reproduces_the_whole_pivotal_bilayer(
    sphere_field, lipid, pivotal
) -> None:
    """One seed reproduces the pivotal placement, anchors and azimuths."""
    again = place_bilayer_on_field(
        sphere_field,
        lipid,
        sampling_depth_a=Z0_A,
        rng=np.random.default_rng(SEED),
    )

    for leaflet, reference in (
        (again.outer, pivotal.outer),
        (again.inner, pivotal.inner),
    ):
        assert np.array_equal(leaflet.anchors, reference.anchors)
        assert [record.azimuth for record in leaflet] == [
            record.azimuth for record in reference
        ]
        assert [record.conformer_index for record in leaflet] == [
            record.conformer_index for record in reference
        ]


# --- the measured species constant ----------------------------------------


def test_the_pivotal_depth_is_inside_the_head_and_derives_from_offset() -> (
    None
):
    """``PIVOTAL_DEPTH_A`` is the offset less the measured P -> carbonyl depth.

    The pipeline uses the *carbonyl* end of the glycerol-carbonyl bracket, on a
    structural argument and not on the density: the pivotal plane is an
    *elastic* surface, fixed experimentally by bending-modulus and
    area-compressibility fits that place it close to the glycerol backbone but
    slightly **within the hydrocarbon region** -- the ester/carbonyl zone, a
    touch deeper than the glycerol carbons. Both depths stay named in
    :mod:`polnet.sample.membranes.lipid`; what this pins is which of them the
    pipeline uses.

    Pins the arithmetic and the sign, not the measurement: the constant must
    stay strictly between the mid-surface and the phosphate plane, so a future
    re-measurement that inverted the subtraction would fail here rather than
    silently sample outside the head.
    """
    from polnet.sample.membranes.lipid import (
        PIVOTAL_DEPTH_CARBONYL_A,
        PIVOTAL_DEPTH_GLYCEROL_A,
        P_TO_CARBONYL_A,
        P_TO_GLYCEROL_A,
    )

    assert PIVOTAL_DEPTH_A == pytest.approx(OFFSET_A - P_TO_CARBONYL_A)
    assert PIVOTAL_DEPTH_A == PIVOTAL_DEPTH_CARBONYL_A
    assert 0.0 < PIVOTAL_DEPTH_A < OFFSET_A
    # The carbonyl carbons sit deeper than the glycerol backbone, which is what
    # makes the two a bracket on the pivotal plane rather than two guesses --
    # and the adopted depth is therefore the shallower end of that bracket.
    assert P_TO_GLYCEROL_A < P_TO_CARBONYL_A
    assert PIVOTAL_DEPTH_A < PIVOTAL_DEPTH_GLYCEROL_A < OFFSET_A
