"""Unit tests for ``polnet.tem.detector``."""

import numpy as np
import pytest
from scipy.ndimage import center_of_mass

from polnet.tem import detector


def test_dose_symmetric_scheme_order_and_count():
    angles, order = detector.build_tilt_scheme(-60, 60, 3)

    assert len(angles) == 41
    np.testing.assert_allclose(angles[order[:5]], [0, 3, -3, 6, -6])


def test_unidirectional_scheme_is_identity_order():
    angles, order = detector.build_tilt_scheme(-60, 60, 3, "unidirectional")

    np.testing.assert_array_equal(order, np.arange(len(angles)))


@pytest.mark.parametrize(
    "scheme", ["dose_symmetric", "unidirectional", "bidirectional"]
)
def test_single_view_zero_tilt(scheme):
    angles, order = detector.build_tilt_scheme(0, 0, 3, scheme)
    np.testing.assert_array_equal(angles, [0.0])
    assert angles.dtype == np.float64
    assert order.tolist() == [0]


@pytest.mark.parametrize(
    "scheme", ["dose_symmetric", "unidirectional", "bidirectional"]
)
def test_single_view_nonzero_tilt(scheme):
    angles, order = detector.build_tilt_scheme(-6, -6, 3, scheme)
    np.testing.assert_array_equal(angles, [-6.0])
    assert order.tolist() == [0]


def test_reversed_range_raises():
    with pytest.raises(ValueError):
        detector.build_tilt_scheme(3, 0, 3)


def test_unknown_scheme_raises_for_a_single_view():
    with pytest.raises(ValueError, match="spiral"):
        detector.build_tilt_scheme(0, 0, 3, "spiral")


def test_zero_step_raises():
    with pytest.raises(ValueError):
        detector.build_tilt_scheme(-60, 60, 0)


def test_gaussian_noise_variance_ratio_and_zero_mean():
    rng = np.random.default_rng(0)
    image = rng.normal(size=(256, 256)).astype(np.float32)
    image -= image.mean()
    snr = 2.0

    noisy = detector.gaussian_noise(image, snr, rng)
    diff = noisy - image

    ratio = np.var(diff) / np.var(image)
    assert ratio == pytest.approx(1.0 / snr, rel=0.1)
    assert abs(diff.mean()) < 0.01 * diff.std()


def test_misalign_mx_zero_is_identity():
    rng = np.random.default_rng(1)
    stack = rng.normal(size=(3, 20, 24)).astype(np.float32)
    angles = np.array([5.0, 10.0, -10.0])

    out = detector.misalign(
        stack, angles, mn=1.0, mx=0.0, n_sigma_divider=6.4, rng=rng
    )

    np.testing.assert_array_equal(out, stack)


def test_misalign_shift_magnitude():
    # A single, well-isolated Gaussian bump away from the edges lets
    # the applied shift be recovered by a sub-pixel centre-of-mass,
    # which is far more precise than a cross-correlation of a smooth
    # stochastic field (whose broad autocorrelation and the
    # replicated ("nearest") border both bias a correlation peak).
    ny, nx = 64, 64
    center = (20.0, 24.0)
    sigma = 3.0
    yg, xg = np.meshgrid(np.arange(ny), np.arange(nx), indexing="ij")
    r2 = (yg - center[0]) ** 2 + (xg - center[1]) ** 2
    bump = np.exp(-r2 / (2 * sigma**2)).astype(np.float32)
    stack = np.stack([bump, bump, bump])
    angles = np.array([10.0, 10.0, 10.0])

    rng = np.random.default_rng(2)
    out = detector.misalign(
        stack, angles, mn=2.0, mx=2.0, n_sigma_divider=6.4, rng=rng
    )

    for i in range(stack.shape[0]):
        com = np.array(center_of_mass(out[i]))
        magnitude = np.linalg.norm(com - np.array(center))
        assert magnitude == pytest.approx(2.0, abs=0.5)


def test_misalign_single_zero_tilt_view_is_finite():
    stack = np.ones((1, 16, 16))
    out = detector.misalign(
        stack, [0.0], 1.0, 1.5, 6.4, np.random.default_rng(0)
    )
    assert np.all(np.isfinite(out))


def test_misalign_reproducible():
    stack = (
        np.random.default_rng(3).normal(size=(4, 16, 18)).astype(np.float32)
    )
    angles = np.array([5.0, 10.0, -5.0, -10.0])

    out1 = detector.misalign(
        stack,
        angles,
        mn=1.0,
        mx=1.5,
        n_sigma_divider=6.4,
        rng=np.random.default_rng(7),
    )
    out2 = detector.misalign(
        stack,
        angles,
        mn=1.0,
        mx=1.5,
        n_sigma_divider=6.4,
        rng=np.random.default_rng(7),
    )

    np.testing.assert_array_equal(out1, out2)


def _bidirectional_angles(tilt_min, tilt_max, step):
    angles, order = detector.build_tilt_scheme(
        tilt_min, tilt_max, step, "bidirectional"
    )
    assert sorted(order.tolist()) == list(range(len(angles)))
    return angles[order]


def test_bidirectional_symmetric_range():
    acquired = _bidirectional_angles(-60, 60, 3)

    assert len(acquired) == 41
    np.testing.assert_allclose(acquired[:21], np.arange(0, -61, -3))
    np.testing.assert_allclose(acquired[21:], np.arange(3, 61, 3))


def test_bidirectional_asymmetric_range():
    acquired = _bidirectional_angles(-51, 57, 3)

    np.testing.assert_allclose(acquired[:18], np.arange(0, -52, -3))
    np.testing.assert_allclose(acquired[18:], np.arange(3, 58, 3))
    assert len(acquired) == 37


def test_bidirectional_grid_without_zero_starts_at_nearest_positive():
    acquired = _bidirectional_angles(-58.5, 58.5, 3)

    assert acquired[0] == pytest.approx(1.5)
    np.testing.assert_allclose(acquired[1:21], np.arange(-1.5, -59, -3))
    np.testing.assert_allclose(acquired[21:], np.arange(4.5, 59, 3))


def test_bidirectional_name_is_normalised():
    _, order = detector.build_tilt_scheme(-60, 60, 3, "BiDirectional")

    assert len(order) == 41
