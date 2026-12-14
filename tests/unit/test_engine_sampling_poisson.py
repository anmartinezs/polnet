"""Sanity checks for area-weighted face sampling and the Poisson-disk sampler.

Both are in ``sampling.py``: the uniform sampling over the mesh faces and the
Poisson-disk sampler (blue noise by weighted sample elimination).

The fixture surface is a radius-1000 A sphere meshed at the 10 A voxel,
on the tightest enclosing grid box, purely to keep the suite quick.

The clouds are built at a **30 A target spacing**, not the ~8.60 A implied by
64 A^2 per lipid. The properties checked here are scale-invariant (the minimum
separation is asserted relative to ``r_2d``, which scales with the target),
while the nominal target costs ~16 s of elimination for 196k points against
~0.8 s here, and the suite is meant to stay light.
"""

import numpy as np
import pytest
from scipy.spatial import cKDTree

from polnet.sample.membranes.field import marching_cubes
from tests.unit.analytic_fields import build_scalar_field
from polnet.sample.membranes.sampling import (
    PoissonDiskSampler,
    mesh_area,
    target_count_for_spacing,
    sample_faces,
)
from polnet.sample.membranes.surfaces import Sphere

SPACING_A = 10.0
RADIUS_A = 1000.0
HALF_EXTENT_A = 1100.0
TARGET_SPACING_A = 30.0

# Both on-surface tests. Points sampled on the mesh sit on the marching-cubes
# surface, which trails the true sphere by the contour's linear-interpolation
# error; that error scales with the *grid* spacing, so 1.5 grid voxels is the
# bound. A ceiling, not a target: the observed deviation is ~0.04 A.
ON_SURFACE_TOL_A = 1.5 * SPACING_A

# How many face samples the uniformity checks use. Large enough that the
# +/-10% octant band is ~5 standard errors wide, so the check fails on a
# biased sampler rather than on sampling noise.
N_FACE_SAMPLES = 20_000


@pytest.fixture(scope="module")
def sphere() -> Sphere:
    """Return the fixture sphere, centred at the origin."""
    return Sphere(center=(0.0, 0.0, 0.0), radius=RADIUS_A)


@pytest.fixture(scope="module")
def mesh(sphere: Sphere) -> tuple[np.ndarray, np.ndarray]:
    """Mesh the fixture sphere by marching cubes at the 10 A voxel."""
    field = build_scalar_field(
        sphere,
        spacing=SPACING_A,
        domain=((-HALF_EXTENT_A,) * 3, (HALF_EXTENT_A,) * 3),
    )
    return marching_cubes(field)


@pytest.fixture(scope="module")
def poisson_cloud(mesh: tuple[np.ndarray, np.ndarray]) -> np.ndarray:
    """Build the blue-noise cloud once, shared by the Poisson-disk tests."""
    return PoissonDiskSampler().sample(mesh, TARGET_SPACING_A, seed=0)


def nearest_neighbour_distances(points: np.ndarray) -> np.ndarray:
    """Return each point's distance to its nearest other point, in A.

    A local test helper, exact (a KD-tree query, not an estimate).

    Args:
        points: ``(N, 3)`` point coordinates in A.

    Returns:
        An ``(N,)`` array of nearest-neighbour distances in A.
    """
    # k=2 because the first neighbour a point finds is always itself.
    return cKDTree(points).query(points, k=2, workers=-1)[0][:, 1]


def radial_deviation(points: np.ndarray) -> np.ndarray:
    """Return ``| ||p|| - RADIUS_A |`` for every point, in A."""
    return np.abs(np.linalg.norm(points, axis=1) - RADIUS_A)


# --- face sampling: the samples lie on the surface ---------------------


def test_face_samples_lie_on_the_surface(
    mesh: tuple[np.ndarray, np.ndarray],
) -> None:
    """Every barycentric point sits on the sphere to within 1.5 grid voxels."""
    points = sample_faces(mesh, N_FACE_SAMPLES, seed=0)

    assert points.shape == (N_FACE_SAMPLES, 3)
    assert radial_deviation(points).max() < ON_SURFACE_TOL_A, radial_deviation(
        points
    ).max()


# --- face sampling: uniform per unit area, not per vertex --------------


def test_face_samples_are_uniform_over_the_area(
    mesh: tuple[np.ndarray, np.ndarray],
) -> None:
    """Each octant of the sphere gets its 1/8 share of the points, +/-10%.

    The octants of a centred sphere carry exactly equal area, so a sampler
    that is uniform per unit area splits the points evenly between them. A
    sampler biased towards where vertices happen to sit would not.
    """
    points = sample_faces(mesh, N_FACE_SAMPLES, seed=0)

    octant = (
        (points[:, 0] > 0.0).astype(np.int64) * 4
        + (points[:, 1] > 0.0).astype(np.int64) * 2
        + (points[:, 2] > 0.0).astype(np.int64)
    )
    shares = np.bincount(octant, minlength=8) / len(points)

    assert len(shares) == 8
    assert np.all(np.abs(shares - 0.125) <= 0.1 * 0.125), shares


# --- face sampling: determinism ----------------------------------------


def test_face_sampling_is_deterministic(
    mesh: tuple[np.ndarray, np.ndarray],
) -> None:
    """The same seed returns the same points; a different seed does not."""
    first = sample_faces(mesh, 1000, seed=42)
    again = sample_faces(mesh, 1000, seed=42)
    other = sample_faces(mesh, 1000, seed=43)

    assert np.array_equal(first, again)
    # Guards the seed being wired at all: a sampler ignoring it would pass
    # the equality above by being constant.
    assert not np.array_equal(first, other)


# --- Poisson disk: a minimum separation (blue noise) -------------------


def test_poisson_cloud_has_a_minimum_separation(
    mesh: tuple[np.ndarray, np.ndarray], poisson_cloud: np.ndarray
) -> None:
    """No two points fall closer than 0.8 * r_2d.

    This is the blue-noise property.
    """
    area = mesh_area(mesh)
    n_target = round(target_count_for_spacing(area, TARGET_SPACING_A))
    radius_2d = np.sqrt(area / (np.pi * n_target))

    minimum = nearest_neighbour_distances(poisson_cloud).min()

    assert minimum >= 0.8 * radius_2d, (
        f"min NN {minimum:.3f} A < {0.8 * radius_2d:.3f} A "
        f"(r_2d = {radius_2d:.3f} A)"
    )


# --- Poisson disk: the count is exact ----------------------------------


def test_poisson_cloud_hits_the_target_count_exactly(
    mesh: tuple[np.ndarray, np.ndarray], poisson_cloud: np.ndarray
) -> None:
    """Elimination stops at N, so the cloud holds exactly N points.

    Unlike vertex decimation, which can only remove points and undershoots
    at a target finer than the mesh, this sampler draws its own candidates
    and is not capped by the mesh resolution.
    """
    n_target = round(
        target_count_for_spacing(mesh_area(mesh), TARGET_SPACING_A)
    )

    assert len(poisson_cloud) == n_target


# --- Poisson disk: the cloud lies on the surface -----------------------


def test_poisson_points_lie_on_the_surface(poisson_cloud: np.ndarray) -> None:
    """Elimination only discards candidates, so the survivors stay on it."""
    assert len(poisson_cloud) > 0
    assert (
        radial_deviation(poisson_cloud).max() < ON_SURFACE_TOL_A
    ), radial_deviation(poisson_cloud).max()


# --- Poisson disk: determinism -----------------------------------------


def test_poisson_sampling_is_deterministic(
    mesh: tuple[np.ndarray, np.ndarray], poisson_cloud: np.ndarray
) -> None:
    """The same seed returns the same cloud; a different seed does not.

    Only the candidate draw is random; the elimination that follows makes no
    random choices, so seeding the draw fixes the whole result.
    """
    sampler = PoissonDiskSampler()

    assert np.array_equal(
        poisson_cloud, sampler.sample(mesh, TARGET_SPACING_A, seed=0)
    )
    assert not np.array_equal(
        poisson_cloud, sampler.sample(mesh, TARGET_SPACING_A, seed=1)
    )
