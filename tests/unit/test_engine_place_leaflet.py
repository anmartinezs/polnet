"""Sanity checks for the independent per-leaflet placement.

The placement's whole claim is one number: **the phosphorus areal density
must be the same on both leaflets at any curvature**. A symmetric pair about
the mid-surface cannot deliver it, because it gives the two monolayers the
same lipid count over two surfaces of different area -- 52 against 77 A^2 per
lipid on a sphere of r = 200 A, 40 against 98 locally at an ellipsoid tip.
Placing each
leaflet as its own fluid on its own iso-surface of a signed distance field
removes that by construction. The central test here measures both schemes on
the same geometry so the contrast is *demonstrated*, not quoted.

**Areal density is `points / true parallel-surface area`, never `points / mesh
area`.** The sampler derives its count from the mesh area, so dividing by that
same area would return the target density (one lipid per 64 A^2) by
construction and test nothing. The true areas come from an independent
quadrature over the *exact* parallel surface -- the base surface pushed along
its own analytic normal by ``+/-offset`` -- written out here and validated
against the sphere's closed form ``4 pi (r +/- t)^2`` before it is used on the
ellipsoid, where no closed form exists
(:func:`test_the_parallel_area_quadrature_matches_the_closed_form`).

Two further measurements avoid areas altogether and are exact:

* **local** uniformity at the ellipsoid's sharpest tip, through the mean
  nearest-neighbour spacing of the anchors. Spacing scales as
  ``1 / sqrt(areal density)``, so the *ratio* of the two leaflets' spacings is
  the square root of the inverse density ratio with no area in it. A global
  mean can hide a locally over-packed tip; this cannot;
* the **tail sign**, as ``|d(tail terminus)| < |d(phosphorus)|`` -- the tail
  ends nearer the membrane's skeleton than the head does. The rule is
  ``-sign(d) * grad d``, i.e. ``-grad d`` on the outer leaflet and ``+grad d``
  on the inner one, and the inverted sign is pinned as a
  failure so that applying the outer leaflet's half to both would break a
  test rather than a render.

Every field is built with the **analytic** generators
(``tests/unit/analytic_fields.py``), so the tests inherit no field
approximation error and a failure here is a failure of placement. Every
surface is centred **off the origin**, following
``tests/unit/test_engine_distance_field.py``: a surface on the origin would
hide a dropped centre.

Lengths are in A.
"""

import numpy as np
import pytest
from scipy.spatial import cKDTree

from polnet.sample.membranes.field import (
    analytic_signed_distance,
    marching_cubes,
    gradient_normals_at,
)
from tests.unit.analytic_fields import analytic_signed_distance_field
from polnet.sample.membranes.lipid import Lipid, anchor, head_tail_axis
from tests.unit.synthetic_lipid import make_synthetic_lipid
from polnet.sample.membranes.placement import (
    DEFAULT_OFFSET_A,
    finite_normal_mask,
    place_bilayer_on_field,
    place_leaflet,
    orient_lipid,
)
from polnet.sample.membranes.sampling import (
    DEFAULT_AREA_PER_LIPID_A2,
    spacing_from_area_per_lipid,
    PoissonDiskSampler,
)

# The POPC monolayer offset, spelled out rather than imported for the same
# reason ``test_engine_placement.py`` spells out its own: these tests pin
# numbers, and a number that follows a constant pins nothing.
OFFSET_A = 19.55

SEED = 0

# Grid voxel for every distance field here. A measured requirement, not a
# preference (``analytic_fields.DEFAULT_DISTANCE_VOXEL_A``).
VOXEL_A = 5.0

# Floating-point headroom on quantities that are exact by construction.
ATOL = 1e-9

# How far a placed phosphorus may sit from its leaflet's iso-surface, in A.
# The anchor is a marching-cubes vertex, so it carries that filter's linear
# interpolation error on a curved level set; measured worst cases are 0.05 A
# on the sphere and 0.15 A on the ellipsoid, both far inside this bar and far
# below the 10 A operative voxel.
ANCHOR_TOL_A = 0.5

# Relative bar on the inner:outer areal-density ratio (the uniformity
# criterion): 3 %; the analytic field comes in at 0.02 %.
RATIO_TOL = 0.03

# Relative bar on each leaflet's own area per lipid against the 64 A^2 target.
# Wide enough for the marching-cubes area bias the sampler's count inherits
# (~4 % on a binarised field, ~0.03 % on these analytic ones).
TARGET_TOL = 0.04


# --- the independent area reference ---------------------------------------


def parallel_surface_area(
    semi_axes: tuple[float, float, float],
    offset: float,
    n_theta: int = 600,
    n_phi: int = 1200,
) -> float:
    """Area of an ellipsoid's parallel surface at signed distance ``offset``.

    The reference the leaflet densities are divided by, and it shares no code
    with anything under test. The parallel surface is the exact image of the
    base ellipsoid under ``p -> p + t * n(p)`` with ``n`` the analytic outward
    unit normal ``(x/a^2, y/b^2, z/c^2)`` normalised, so it is built by
    mapping a latitude-longitude grid of base points through that formula and
    summing the triangle areas of the result. No curvature tensor and no
    Steiner formula: the two sign conventions those need are exactly what a
    test should not be quietly assuming.

    The quadrature drops two polar caps of half-angle ``pi / (2 n_theta)`` and
    under-states each quad by its chordal defect, both of which bias the
    result **low** by ~9e-6 in relative terms at the default resolution --
    identically on every surface, so the leaflet *ratios* it feeds are
    unaffected to that order.
    Validated against ``4 pi (r + t)^2`` in
    :func:`test_the_parallel_area_quadrature_matches_the_closed_form`.

    Args:
        semi_axes: ``(a, b, c)`` semi-axes of the base ellipsoid in A. Equal
            values give a sphere.
        offset: Signed distance to push along the normal in A; positive
            outward, negative inward. Must be smaller than the smallest
            principal radius of curvature or the parallel surface
            self-intersects and the area stops meaning anything.
        n_theta: Polar samples.
        n_phi: Azimuthal samples.

    Returns:
        The area in A^2.
    """
    a, b, c = (float(value) for value in semi_axes)
    # Midpoints in theta, so the degenerate poles are never evaluated.
    theta = (np.arange(n_theta) + 0.5) * np.pi / n_theta
    phi = np.arange(n_phi) * 2.0 * np.pi / n_phi
    polar, azimuth = np.meshgrid(theta, phi, indexing="ij")

    x = a * np.sin(polar) * np.cos(azimuth)
    y = b * np.sin(polar) * np.sin(azimuth)
    z = c * np.cos(polar)
    normal = np.stack((x / a**2, y / b**2, z / c**2), axis=-1)
    normal = normal / np.linalg.norm(normal, axis=-1, keepdims=True)

    vertices = np.stack((x, y, z), axis=-1) + float(offset) * normal

    # Each grid quad as two triangles; phi wraps, theta does not.
    lower_left = vertices[:-1, :]
    lower_right = np.roll(vertices, -1, axis=1)[:-1, :]
    upper_left = vertices[1:, :]
    upper_right = np.roll(vertices, -1, axis=1)[1:, :]
    area = (
        0.5
        * np.linalg.norm(
            np.cross(lower_right - lower_left, upper_left - lower_left),
            axis=-1,
        ).sum()
    )
    area += (
        0.5
        * np.linalg.norm(
            np.cross(lower_right - upper_right, upper_left - upper_right),
            axis=-1,
        ).sum()
    )
    return float(area)


def areal_density(n_points: int, area: float) -> float:
    """Phosphorus per A^2: the quantity the two leaflets must agree on."""
    return n_points / area


def tail_termini(records) -> np.ndarray:
    """``(N, 3)`` position of each placed lipid's outermost tail atom.

    The atom furthest from the phosphorus. A bare :class:`Lipid` carries no
    bond topology, so "the tail end" is geometric here exactly as it is in
    :func:`~polnet.sample.membranes.lipid.head_tail_axis`; on the synthetic
    lipid it is the last bead of one of the two tails.
    """
    out = np.empty((len(records.placed), 3), dtype=np.float64)
    for index, record in enumerate(records.placed):
        positions = record.lipid.positions
        head = positions[record.lipid.head_index]
        out[index] = positions[
            int(np.argmax(np.linalg.norm(positions - head, axis=1)))
        ]
    return out


def mean_nn_spacing(points: np.ndarray, patch: np.ndarray) -> float:
    """Mean nearest-neighbour distance over ``patch``, in A.

    Neighbours are looked up in the **whole** cloud and only the average is
    restricted to the patch, so points near the patch boundary are not made
    to look isolated by the windowing.
    """
    distances, _ = cKDTree(points).query(points[patch], k=2)
    return float(distances[:, 1].mean())


# --- fixtures -------------------------------------------------------------


@pytest.fixture(scope="module")
def lipid() -> Lipid:
    """Make the synthetic lipid at its default geometry: 9 atoms, 19 A body."""
    return make_synthetic_lipid()


@pytest.fixture(scope="module")
def ensemble() -> tuple[Lipid, ...]:
    """Three visibly different conformers, standing in for a real ensemble.

    Different body lengths *and* different fork offsets, so a conformer is
    identifiable from the placed atom cloud alone and two of them can never
    be confused.
    """
    return tuple(
        make_synthetic_lipid(body_length=length, fork_offset=fork)
        for length, fork in ((19.0, 2.0), (15.0, 3.0), (22.0, 1.5))
    )


@pytest.fixture(scope="module")
def sphere():
    """Return a sphere of r = 200 A, off the origin."""
    from polnet.sample.membranes.surfaces import Sphere

    return Sphere([7.0, -11.0, 13.0], 200.0)


@pytest.fixture(scope="module")
def ellipsoid():
    """Make an ellipsoid 220 x 150 x 100 A, off the origin, unequal semi-axes.

    Its a-tip has the smallest principal radius of curvature in the
    repertoire (~45 A), which is where the symmetric pair is at its worst.
    """
    from polnet.sample.membranes.surfaces import Ellipsoid

    return Ellipsoid([5.0, -7.0, 11.0], [220.0, 150.0, 100.0])


@pytest.fixture(scope="module")
def sphere_field(sphere):
    """Return the sphere's true signed distance field at the 5 A voxel."""
    return analytic_signed_distance_field(sphere, VOXEL_A)


@pytest.fixture(scope="module")
def ellipsoid_field(ellipsoid):
    """Return the ellipsoid's true signed distance field at the 5 A voxel."""
    return analytic_signed_distance_field(ellipsoid, VOXEL_A)


@pytest.fixture(scope="module")
def sphere_placement(sphere_field, lipid):
    """Both leaflets placed independently on the sphere, seeded."""
    return place_bilayer_on_field(
        sphere_field, lipid, rng=np.random.default_rng(SEED)
    )


@pytest.fixture(scope="module")
def ellipsoid_placement(ellipsoid_field, lipid):
    """Both leaflets placed independently on the ellipsoid, seeded."""
    return place_bilayer_on_field(
        ellipsoid_field, lipid, rng=np.random.default_rng(SEED)
    )


def symmetric_pair_anchors(field) -> tuple[np.ndarray, np.ndarray]:
    """Return the symmetric pair on the same geometry, written out by hand.

    The contrast the central test needs, measured rather than quoted: mesh the
    mid-surface ``d = 0``, sample it once, and step one phosphorus off each
    usable sample to either side, ``p +/- offset * n``. Both monolayers
    necessarily come out with the same count.

    Returns:
        ``(outer_anchors, inner_anchors)``, each ``(N, 3)`` in A.
    """
    mesh = marching_cubes(field, 0.0)
    points = PoissonDiskSampler().sample(
        mesh, spacing_from_area_per_lipid(DEFAULT_AREA_PER_LIPID_A2), seed=SEED
    )
    normals = gradient_normals_at(field, points)
    usable = finite_normal_mask(normals)
    points, normals = points[usable], normals[usable]
    return points + OFFSET_A * normals, points - OFFSET_A * normals


@pytest.fixture(scope="module")
def sphere_pair(sphere_field):
    """Return the symmetric pair's anchors on the sphere, for the contrast."""
    return symmetric_pair_anchors(sphere_field)


@pytest.fixture(scope="module")
def ellipsoid_pair(ellipsoid_field):
    """Return the symmetric pair's anchors on the ellipsoid.

    The anchors are for the contrast.
    """
    return symmetric_pair_anchors(ellipsoid_field)


# --- place_leaflet: the low level, on arrays built by hand ----------------


@pytest.fixture
def hand_built() -> tuple[np.ndarray, np.ndarray]:
    """Six insertion points on a line with six distinct tail axes."""
    points = np.array(
        [[float(k) * 10.0, 3.0, -4.0] for k in range(6)], dtype=np.float64
    )
    axes = np.array(
        [
            [0.0, 0.0, 1.0],
            [0.0, 0.0, -1.0],
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [1.0, 1.0, 1.0],
            [-1.0, 2.0, -2.0],
        ],
        dtype=np.float64,
    )
    return points, axes / np.linalg.norm(axes, axis=1, keepdims=True)


def test_place_leaflet_places_exactly_one_lipid_per_point(
    lipid: Lipid, hand_built
) -> None:
    """One lipid per point, in point order, none skipped on clean input."""
    points, axes = hand_built

    leaflet = place_leaflet(lipid, points, axes, np.random.default_rng(SEED))

    assert len(leaflet) == len(points)
    assert leaflet.n_skipped == 0
    assert [record.point_index for record in leaflet] == list(
        range(len(points))
    )


def test_the_phosphorus_lands_exactly_on_its_insertion_point(
    lipid: Lipid, hand_built
) -> None:
    """The anchor is pinned exactly, not to a tolerance.

    ``orient_lipid`` rotates in the frame centred on the P, so the P is the
    one atom no rotation can move; ``place_leaflet`` hands it the point
    untouched, with no ``+/-offset * n`` step of its own -- the offset is
    already in the iso-surface the point came from.
    """
    points, axes = hand_built
    leaflet = place_leaflet(lipid, points, axes, np.random.default_rng(SEED))

    for record, point in zip(leaflet, points):
        placed = record.lipid
        assert np.allclose(
            placed.positions[placed.head_index], point, atol=ATOL
        )
        assert np.allclose(record.anchor, point, atol=ATOL)


def test_each_lipid_ends_up_along_the_tail_axis_it_was_given(
    lipid: Lipid, hand_built
) -> None:
    """The head-tail axis of the placed lipid *is* the requested axis.

    ``place_leaflet`` promises nothing about where the tail points except
    what the caller asked for: this level is pure geometry.
    """
    points, axes = hand_built
    leaflet = place_leaflet(lipid, points, axes, np.random.default_rng(SEED))

    for record, axis in zip(leaflet, axes):
        assert np.allclose(head_tail_axis(record.lipid), axis, atol=1e-12)


def test_a_degenerate_axis_costs_one_site_and_is_counted(
    lipid: Lipid, hand_built
) -> None:
    """A NaN axis and a non-unit axis are skipped, counted, and traceable.

    The rule of :func:`~polnet.sample.membranes.placement.finite_normal_mask`:
    one degenerate query point out of a hundred thousand should cost one
    insertion site, not the whole leaflet. ``point_index`` is what lets the
    caller see *which* sites were lost, since skipping shifts everything after
    it down the list.
    """
    points, axes = hand_built
    spoiled = axes.copy()
    spoiled[1] = np.nan
    spoiled[3] = 2.0 * spoiled[3]  # finite, but not a direction

    leaflet = place_leaflet(
        lipid, points, spoiled, np.random.default_rng(SEED)
    )

    assert len(leaflet) == 4
    assert leaflet.n_skipped == 2
    assert [record.point_index for record in leaflet] == [0, 2, 4, 5]


def test_the_record_rebuilds_the_placement_from_rotation_and_anchor(
    ensemble: tuple[Lipid, ...], hand_built
) -> None:
    """``anchor`` and ``rotation`` reproduce the placed coordinates exactly.

    This is what makes the record usable as a *scene* description: an
    export can emit ``(conformer, translation, rotation)`` and have it mean
    the same atoms ``orient_lipid`` produced. It also pins
    ``placement._placement_rotation`` against ``orient_lipid`` itself, so the
    one duplicated line of matrix composition cannot drift unnoticed.
    """
    points, axes = hand_built
    leaflet = place_leaflet(
        ensemble, points, axes, np.random.default_rng(SEED)
    )

    for record in leaflet:
        template = ensemble[record.conformer_index]
        rebuilt = (
            record.anchor
            + (template.positions - anchor(template)) @ record.rotation.T
        )
        assert np.allclose(rebuilt, record.lipid.positions, atol=ATOL)


def test_the_azimuths_are_the_callers_own_draws(
    lipid: Lipid, hand_built
) -> None:
    """The caller's generator emits the azimuths and nothing else.

    Rebuilt by hand from a generator seeded the same way: one uniform per
    placed lipid, in placement order, fed straight to ``orient_lipid``.
    Bit-for-bit agreement pins the whole emission contract -- and in
    particular that the conformer stream, spawned rather than drawn, has not
    displaced a single azimuth.
    """
    points, axes = hand_built

    draws = np.random.default_rng(SEED)
    expected = [
        orient_lipid(lipid, axis, point, draws.uniform(0.0, 2.0 * np.pi))
        for point, axis in zip(points, axes)
    ]

    leaflet = place_leaflet(lipid, points, axes, np.random.default_rng(SEED))

    for want, record in zip(expected, leaflet):
        assert np.array_equal(want.positions, record.lipid.positions)


def test_a_lone_lipid_is_the_one_conformer_ensemble(
    lipid: Lipid, hand_built
) -> None:
    """A lone lipid and a sequence of copies of it place identically."""
    points, axes = hand_built

    lone = place_leaflet(lipid, points, axes, np.random.default_rng(SEED))
    packed = place_leaflet(
        [lipid] * 4, points, axes, np.random.default_rng(SEED)
    )

    assert {record.conformer_index for record in lone} == {0}
    for one, other in zip(lone, packed):
        assert np.array_equal(one.lipid.positions, other.lipid.positions)


class _UnspawnableGenerator:
    """A generator whose bit generator refuses to spawn.

    ``np.random.default_rng`` never builds one, but a hand-assembled or
    unpickled generator can be, and such a caller must keep working -- this
    stands in for it, drawing its azimuths from a real generator so the
    placement it produces is comparable with an ordinary one's.
    """

    def __init__(self, seed: int) -> None:
        """Wrap a real ``default_rng(seed)`` behind a spawn that raises."""
        self._stream = np.random.default_rng(seed)
        self.bit_generator = self._stream.bit_generator

    def spawn(self, n_children: int) -> list["np.random.Generator"]:
        """Raise, as numpy does for a bit generator with no seed sequence."""
        raise TypeError(
            "The underlying SeedSequence does not implement spawning"
        )

    def uniform(self, low: float, high: float) -> float:
        """Draw one azimuth from the wrapped generator."""
        return self._stream.uniform(low, high)


def test_a_generator_that_cannot_spawn_still_places(
    lipid: Lipid, ensemble: tuple[Lipid, ...], hand_built
) -> None:
    """The fallback conformer stream is deterministic and non-consuming too.

    Two runs on the same state agree, record for record; and with a lone
    lipid the placement is bit-for-bit the one an ordinary generator gives,
    which says the fallback read the generator's state without advancing it
    past the azimuths.
    """
    points, axes = hand_built

    first = place_leaflet(ensemble, points, axes, _UnspawnableGenerator(SEED))
    second = place_leaflet(ensemble, points, axes, _UnspawnableGenerator(SEED))
    assert len(first) == len(second) == len(points)
    for one, other in zip(first, second):
        assert one.conformer_index == other.conformer_index
        assert np.array_equal(one.lipid.positions, other.lipid.positions)

    lone = place_leaflet(lipid, points, axes, _UnspawnableGenerator(SEED))
    ordinary = place_leaflet(lipid, points, axes, np.random.default_rng(SEED))
    for one, other in zip(lone, ordinary):
        assert np.array_equal(one.lipid.positions, other.lipid.positions)


def test_place_leaflet_refuses_input_it_cannot_read(
    lipid: Lipid, hand_built
) -> None:
    """Shape mismatches and an empty ensemble raise rather than truncate."""
    points, axes = hand_built

    with pytest.raises(ValueError, match=r"points must be \(N, 3\)"):
        place_leaflet(lipid, points[:, :2], axes)
    with pytest.raises(ValueError, match="same shape"):
        place_leaflet(lipid, points, axes[:3])
    with pytest.raises(ValueError, match="empty sequence"):
        place_leaflet([], points, axes)


# --- the area reference, validated before it is used ----------------------


def test_the_parallel_area_quadrature_matches_the_closed_form() -> None:
    """The test's own reference is checked against ``4 pi (r + t)^2``.

    Run at all three levels the leaflet measurements use. The quadrature
    under-states by ~1e-5 relative -- the polar caps it drops and the chordal
    defect of its quads -- identically at every ``t``, which is why it can
    carry a *ratio* to far better than it carries an absolute area.
    """
    radius = 200.0
    for offset in (0.0, OFFSET_A, -OFFSET_A):
        got = parallel_surface_area((radius, radius, radius), offset)
        want = 4.0 * np.pi * (radius + offset) ** 2
        assert got == pytest.approx(want, rel=1e-4)


# --- the uniformity criterion: uniform P between leaflets -----------------


def test_uniform_phosphorus_density_between_leaflets_on_a_sphere(
    sphere, sphere_placement, sphere_pair
) -> None:
    """**The central test.** Independent sampling equalises the leaflets.

    Areal density is ``points / true parallel-surface area``, the exact
    ``4 pi (r -/+ offset)^2``, so the marching-cubes area bias stays *inside*
    the reported number instead of being divided out.

    The symmetric pair is run on the same field, the same offset and the same
    seed, and its ratio is asserted too. That number is not a quotation: it is
    the ratio of the two parallel-surface areas, which is what the pair's
    equal counts must produce, and on this sphere it is ~1.48.
    """
    radius = sphere.radius
    outer_area = 4.0 * np.pi * (radius + OFFSET_A) ** 2
    inner_area = 4.0 * np.pi * (radius - OFFSET_A) ** 2

    outer = areal_density(len(sphere_placement.outer), outer_area)
    inner = areal_density(len(sphere_placement.inner), inner_area)
    assert inner / outer == pytest.approx(1.0, rel=RATIO_TOL)

    pair_outer_anchors, pair_inner_anchors = sphere_pair
    assert len(pair_outer_anchors) == len(pair_inner_anchors)
    pair_ratio = areal_density(
        len(pair_inner_anchors), inner_area
    ) / areal_density(len(pair_outer_anchors), outer_area)
    # The contrast independent sampling removes: the pair over-packs the
    # concave leaflet by half again as much.
    assert pair_ratio == pytest.approx(outer_area / inner_area, rel=1e-9)
    assert pair_ratio > 1.4


def test_both_leaflets_land_near_the_target_area_per_lipid_on_a_sphere(
    sphere, sphere_placement
) -> None:
    """Each leaflet separately sits at 64 A^2 per lipid, not just equal.

    Equal densities alone would also be satisfied by both leaflets being
    equally *wrong*, so the absolute target is asserted as well.
    """
    radius = sphere.radius
    for count, area in (
        (len(sphere_placement.outer), 4.0 * np.pi * (radius + OFFSET_A) ** 2),
        (len(sphere_placement.inner), 4.0 * np.pi * (radius - OFFSET_A) ** 2),
    ):
        assert area / count == pytest.approx(
            DEFAULT_AREA_PER_LIPID_A2, rel=TARGET_TOL
        )


def test_uniform_phosphorus_density_between_leaflets_on_an_ellipsoid(
    ellipsoid, ellipsoid_placement, ellipsoid_pair
) -> None:
    """The same claim on a surface with no closed-form parallel area.

    The ellipsoid is the harder case and the one the pair fails worst on: its
    parallel-surface areas differ by a factor of ~1.70, against 1.48 on the
    sphere, so the pair's imbalance is larger while the independent scheme's
    is not.
    """
    semi_axes = tuple(ellipsoid.semi_axes)
    outer_area = parallel_surface_area(semi_axes, +OFFSET_A)
    inner_area = parallel_surface_area(semi_axes, -OFFSET_A)

    outer = areal_density(len(ellipsoid_placement.outer), outer_area)
    inner = areal_density(len(ellipsoid_placement.inner), inner_area)
    assert inner / outer == pytest.approx(1.0, rel=RATIO_TOL)

    assert outer_area / inner_area == pytest.approx(1.70, rel=0.02)

    pair_outer_anchors, pair_inner_anchors = ellipsoid_pair
    pair_ratio = areal_density(
        len(pair_inner_anchors), inner_area
    ) / areal_density(len(pair_outer_anchors), outer_area)
    assert pair_ratio > 1.6


def test_both_leaflets_land_near_the_target_on_an_ellipsoid(
    ellipsoid, ellipsoid_placement
) -> None:
    """Each ellipsoid leaflet sits at 64 A^2 per lipid in its own right."""
    semi_axes = tuple(ellipsoid.semi_axes)
    for count, area in (
        (
            len(ellipsoid_placement.outer),
            parallel_surface_area(semi_axes, +OFFSET_A),
        ),
        (
            len(ellipsoid_placement.inner),
            parallel_surface_area(semi_axes, -OFFSET_A),
        ),
    ):
        assert area / count == pytest.approx(
            DEFAULT_AREA_PER_LIPID_A2, rel=TARGET_TOL
        )


def test_the_density_is_uniform_locally_at_the_ellipsoid_tip(
    ellipsoid, ellipsoid_placement, ellipsoid_pair
) -> None:
    """A global mean can hide an over-packed tip; this measures the tip.

    Inside a 70 A ball at the a-tip -- the sharpest region of the repertoire,
    principal radius ~45 A -- the two leaflets' mean nearest-neighbour
    spacings are compared. Spacing goes as ``1 / sqrt(density)``, so their
    ratio is an areal-density ratio with no area in it and no reference to
    validate.

    The pair's own tip ratio is asserted in the same breath: at 0.62 it is
    packing the inner leaflet ``1 / 0.62^2 ~ 2.6`` times denser than the
    outer, the local failure of 40 against 98 A^2 per lipid.
    """
    tip = ellipsoid.center + np.array([ellipsoid.semi_axes[0], 0.0, 0.0])

    def in_patch(points: np.ndarray) -> np.ndarray:
        return np.linalg.norm(points - tip, axis=1) < 70.0

    outer_anchors = ellipsoid_placement.outer.anchors
    inner_anchors = ellipsoid_placement.inner.anchors
    outer_patch, inner_patch = in_patch(outer_anchors), in_patch(inner_anchors)
    assert outer_patch.sum() > 100 and inner_patch.sum() > 100

    spacing_ratio = mean_nn_spacing(
        inner_anchors, inner_patch
    ) / mean_nn_spacing(outer_anchors, outer_patch)
    assert spacing_ratio == pytest.approx(1.0, rel=0.05)

    pair_outer_anchors, pair_inner_anchors = ellipsoid_pair
    pair_ratio = mean_nn_spacing(
        pair_inner_anchors, in_patch(pair_inner_anchors)
    ) / mean_nn_spacing(pair_outer_anchors, in_patch(pair_outer_anchors))
    assert pair_ratio < 0.7


# --- anchors and the tail sign --------------------------------------------


@pytest.mark.parametrize("surface_name", ["sphere", "ellipsoid"])
def test_every_anchor_sits_on_its_own_leaflet_iso_surface(
    surface_name, request
) -> None:
    """``|d| = offset`` at every phosphorus, inner inside and outer outside.

    Measured against the **true** distance, not against the gridded field the
    anchors came from, so the marching-cubes interpolation error is inside
    the number rather than cancelling out of it.
    """
    surface = request.getfixturevalue(surface_name)
    placement = request.getfixturevalue(f"{surface_name}_placement")

    outer = analytic_signed_distance(surface, placement.outer.anchors)
    inner = analytic_signed_distance(surface, placement.inner.anchors)

    assert np.all(outer > 0.0)
    assert np.all(inner < 0.0)
    assert np.abs(outer - OFFSET_A).max() < ANCHOR_TOL_A
    assert np.abs(inner + OFFSET_A).max() < ANCHOR_TOL_A


@pytest.mark.parametrize("surface_name", ["sphere", "ellipsoid"])
def test_the_tails_point_toward_the_membrane_skeleton(
    surface_name, request
) -> None:
    """Every tail terminus is nearer ``d = 0`` than its own phosphorus.

    On **both** leaflets, which is the whole content of the
    ``-sign(d) * grad d`` rule: the outer leaflet's tails run inward along
    ``-grad d`` and the inner leaflet's run outward along ``+grad d``, and
    both end up closer to the mid-surface where the two sets of tails meet.
    """
    surface = request.getfixturevalue(surface_name)
    placement = request.getfixturevalue(f"{surface_name}_placement")

    for leaflet in (placement.outer, placement.inner):
        head = np.abs(analytic_signed_distance(surface, leaflet.anchors))
        tail = np.abs(analytic_signed_distance(surface, tail_termini(leaflet)))
        assert np.all(tail < head)


def test_inverting_the_tail_sign_points_every_tail_outward(
    sphere, sphere_field, lipid
) -> None:
    """The pin on the tail sign, which differs between the leaflets.

    ``-grad d`` is right for the outer leaflet and wrong for the inner one.
    Here the *outer* leaflet is deliberately placed with
    ``+grad d`` -- the inner leaflet's rule applied to the wrong side -- and
    every tail terminus then ends up **further** from the skeleton than its
    head. Without this test that inversion produces a membrane that still
    looks like a membrane from outside.
    """
    mesh = marching_cubes(sphere_field, OFFSET_A)
    points = PoissonDiskSampler().sample(
        mesh, spacing_from_area_per_lipid(DEFAULT_AREA_PER_LIPID_A2), seed=SEED
    )
    normals = gradient_normals_at(sphere_field, points)

    right = place_leaflet(lipid, points, -normals, np.random.default_rng(SEED))
    wrong = place_leaflet(lipid, points, +normals, np.random.default_rng(SEED))

    head = np.abs(analytic_signed_distance(sphere, right.anchors))
    assert np.all(
        np.abs(analytic_signed_distance(sphere, tail_termini(right))) < head
    )
    assert np.all(
        np.abs(analytic_signed_distance(sphere, tail_termini(wrong))) > head
    )


# --- ensemble, reproducibility, and the empty leaflet ---------------------


@pytest.fixture(scope="module")
def small_field():
    """Return a sphere of r = 60 A.

    Enough points for statistics, cheap to place.
    """
    from polnet.sample.membranes.surfaces import Sphere

    return analytic_signed_distance_field(
        Sphere([2.0, -3.0, 4.0], 60.0), VOXEL_A
    )


def test_the_ensemble_spreads_over_both_leaflets(
    small_field, ensemble: tuple[Lipid, ...]
) -> None:
    """More than one conformer is used, on each leaflet separately."""
    placement = place_bilayer_on_field(
        small_field, ensemble, rng=np.random.default_rng(SEED)
    )

    for leaflet in (placement.outer, placement.inner):
        assert len(leaflet) > 0
        assert len({record.conformer_index for record in leaflet}) == len(
            ensemble
        )


def test_the_two_leaflets_draw_their_conformers_independently(
    small_field, ensemble: tuple[Lipid, ...]
) -> None:
    """The inner leaflet is not conformer-locked to the outer one.

    Each :func:`place_leaflet` call spawns its own stream off the caller's
    generator, and successive spawns differ, so the two leaflets get
    genuinely independent draws rather than the same sequence twice.
    """
    placement = place_bilayer_on_field(
        small_field, ensemble, rng=np.random.default_rng(SEED)
    )

    outer = [record.conformer_index for record in placement.outer]
    inner = [record.conformer_index for record in placement.inner]
    overlap = min(len(outer), len(inner))
    assert overlap > 100
    assert outer[:overlap] != inner[:overlap]


def test_the_same_seed_reproduces_the_whole_bilayer(
    small_field, ensemble: tuple[Lipid, ...]
) -> None:
    """Points, conformers, azimuths and atoms, all from the seed alone.

    The sampler seeds are drawn from a spawned stream too, so "the same seed"
    covers *where* the lipids went as well as how they were turned.
    """
    first = place_bilayer_on_field(
        small_field, ensemble, rng=np.random.default_rng(SEED)
    )
    second = place_bilayer_on_field(
        small_field, ensemble, rng=np.random.default_rng(SEED)
    )
    other = place_bilayer_on_field(
        small_field, ensemble, rng=np.random.default_rng(SEED + 1)
    )

    for leaflet_a, leaflet_b in (
        (first.outer, second.outer),
        (first.inner, second.inner),
    ):
        assert np.array_equal(leaflet_a.anchors, leaflet_b.anchors)
        assert [r.conformer_index for r in leaflet_a] == [
            r.conformer_index for r in leaflet_b
        ]
        for one, two in zip(leaflet_a, leaflet_b):
            assert one.azimuth == two.azimuth
            assert np.array_equal(one.lipid.positions, two.lipid.positions)

    assert not np.array_equal(first.outer.anchors, other.outer.anchors)
    assert [r.azimuth for r in first.outer] != [r.azimuth for r in other.outer]


def test_a_component_thinner_than_the_bilayer_places_no_inner_leaflet(
    lipid: Lipid,
) -> None:
    """A sphere of r = 15 A has no ``d = -19.55`` level set, and says so.

    The right answer is an empty inner leaflet, not an exception: a polnet
    volume can carry a component thinner than the bilayer it is asked to
    dress, and one such component should not take the whole membrane down
    The outer leaflet is placed normally.
    """
    from polnet.sample.membranes.surfaces import Sphere

    thin = analytic_signed_distance_field(
        Sphere([3.0, -5.0, 7.0], 15.0), VOXEL_A
    )
    placement = place_bilayer_on_field(
        thin, lipid, rng=np.random.default_rng(SEED)
    )

    assert len(placement.inner) == 0
    assert placement.inner.n_skipped == 0
    assert placement.inner_mesh_area_a2 == 0.0
    assert len(placement.outer) > 0
    assert placement.outer_mesh_area_a2 > 0.0
    assert len(placement) == len(placement.outer)


def test_place_bilayer_on_field_refuses_a_non_positive_offset(
    small_field, lipid: Lipid
) -> None:
    """A zero or negative offset would contour the two leaflets backwards."""
    with pytest.raises(ValueError, match="offset must be > 0"):
        place_bilayer_on_field(small_field, lipid, offset=0.0)
    with pytest.raises(ValueError, match="area per lipid must be > 0"):
        place_bilayer_on_field(small_field, lipid, area_per_lipid_a2=-1.0)
