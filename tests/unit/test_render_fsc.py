"""Unit tests for ``polnet.render.fsc`` on synthetic fields."""

import math

import numpy as np
import pytest
import torch

from polnet.render import fsc as rfsc

DEVICES = ["cpu"] + (["cuda"] if torch.cuda.is_available() else [])


@pytest.fixture(params=DEVICES)
def device(request):
    return request.param


def test_identical_fields_give_one(device):
    rng = np.random.default_rng(0)
    a = torch.as_tensor(
        rng.normal(size=(32, 32, 32)).astype(np.float32), device=device
    )
    _, curve = rfsc.fsc(a, a, v_size=2.0)
    assert torch.allclose(
        curve, torch.ones_like(curve), atol=1e-4
    ), f"identical fields: expected FSC == 1 in every shell, got {curve}"


def test_negated_field_gives_minus_one(device):
    rng = np.random.default_rng(1)
    a = torch.as_tensor(
        rng.normal(size=(32, 32, 32)).astype(np.float32), device=device
    )
    _, curve = rfsc.fsc(a, -a, v_size=2.0)
    assert torch.allclose(
        curve, -torch.ones_like(curve), atol=1e-4
    ), f"negated field: expected FSC == -1 in every shell, got {curve}"


def test_independent_noise_low_correlation(device):
    rng = np.random.default_rng(2)
    shape = (48, 48, 48)
    a = torch.as_tensor(
        rng.normal(size=shape).astype(np.float32), device=device
    )
    b = torch.as_tensor(
        rng.normal(size=shape).astype(np.float32), device=device
    )
    _, curve = rfsc.fsc(a, b, v_size=2.0)
    tail = curve[2:]
    assert torch.all(tail.abs() < 0.1), (
        "independent noise fields: expected |FSC| < 0.1 beyond the "
        f"first two shells, got max {tail.abs().max().item()}"
    )


def test_equal_power_independent_noise_halves_give_about_half(device):
    # Two independent noisy copies of the same signal, each with
    # noise power equal to the signal power, is the classic
    # half-map setup: FSC ~= SNR / (1 + SNR) = 0.5 at SNR = 1.
    rng = np.random.default_rng(3)
    shape = (48, 48, 48)
    signal = rng.normal(size=shape).astype(np.float32)
    noise_a = rng.normal(size=shape).astype(np.float32)
    noise_b = rng.normal(size=shape).astype(np.float32)
    a = torch.as_tensor(signal + noise_a, device=device)
    b = torch.as_tensor(signal + noise_b, device=device)

    _, curve = rfsc.fsc(a, b, v_size=2.0)
    n = curve.shape[0]
    mid = curve[n // 4 : 3 * n // 4]
    assert torch.all((mid - 0.5).abs() < 0.1), (
        "equal-power independent-noise halves: expected FSC ~ 0.5 in "
        f"the mid shells, got {mid}"
    )


def test_resolution_at_step_curve():
    freq = torch.tensor([0.02, 0.04, 0.06, 0.08, 0.10])
    curve = torch.tensor([0.9, 0.8, 0.6, 0.3, 0.1])
    resolution = rfsc.resolution_at(freq, curve, threshold=0.5)
    assert resolution == pytest.approx(
        15.0, rel=1e-6
    ), f"resolution_at: expected 15.0 A, got {resolution}"


def test_resolution_at_never_crosses_is_inf():
    freq = torch.tensor([0.02, 0.04, 0.06, 0.08, 0.10])
    curve = torch.tensor([0.9, 0.8, 0.7, 0.6, 0.55])
    resolution = rfsc.resolution_at(freq, curve, threshold=0.5)
    assert resolution == float("inf"), (
        f"resolution_at: expected inf when the curve never crosses, "
        f"got {resolution}"
    )


def test_cpu_cuda_agree():
    if not torch.cuda.is_available():
        pytest.skip("no CUDA device visible")
    rng = np.random.default_rng(4)
    shape = (40, 40, 40)
    a = rng.normal(size=shape).astype(np.float32)
    b = rng.normal(size=shape).astype(np.float32)
    a_cpu = torch.as_tensor(a)
    b_cpu = torch.as_tensor(b)

    freq_cpu, curve_cpu = rfsc.fsc(a_cpu, b_cpu, v_size=2.0)
    freq_cuda, curve_cuda = rfsc.fsc(
        a_cpu.to("cuda"), b_cpu.to("cuda"), v_size=2.0
    )

    assert torch.allclose(
        freq_cpu, freq_cuda.cpu(), atol=1e-6
    ), "cpu/cuda disagree on shell centre frequencies"
    assert torch.allclose(
        curve_cpu, curve_cuda.cpu(), atol=1e-4
    ), "cpu/cuda disagree on the FSC curve"


# ---------------------------------------------------------------------------
# fourier_crop / jitter_bound (render self-consistency helpers)
# ---------------------------------------------------------------------------


def _coarse_cosine(shape, periods, v_size):
    """Return a band-limited field: one cosine per axis, ``periods`` cycles
    across the box, sampled on a grid of ``shape`` at ``v_size``."""
    axes = [
        torch.arange(n, dtype=torch.float64) * v_size * (n0 / n)
        for n, n0 in zip(shape, shape)
    ]
    extent = [n * v_size for n in shape]
    x, y, z = torch.meshgrid(*axes, indexing="ij")
    field = (
        torch.cos(2 * math.pi * periods[0] * x / extent[0])
        + torch.cos(2 * math.pi * periods[1] * y / extent[1])
        + torch.cos(2 * math.pi * periods[2] * z / extent[2])
    )
    return field.to(torch.float32)


def test_fourier_crop_preserves_mean_and_shape(device):
    rng = np.random.default_rng(3)
    fine = torch.as_tensor(
        rng.normal(size=(40, 32, 24)).astype(np.float32), device=device
    )
    out = rfsc.fourier_crop(fine, (20, 16, 12))
    assert out.shape == (20, 16, 12)
    assert out.dtype == torch.float32
    assert float(out.mean()) == pytest.approx(float(fine.mean()), abs=1e-5)


def test_fourier_crop_is_identity_at_equal_shape(device):
    rng = np.random.default_rng(4)
    fine = torch.as_tensor(
        rng.normal(size=(16, 16, 16)).astype(np.float32), device=device
    )
    out = rfsc.fourier_crop(fine, tuple(fine.shape))
    assert torch.allclose(out, fine, atol=1e-5)


def test_fourier_crop_of_band_limited_field_is_the_coarse_sampling(device):
    """A field with no power above the coarse Nyquist crops to its own
    coarse-grid samples: the operation is resampling, not blurring."""
    v_fine, v_coarse = 2.0, 4.0
    fine_shape, coarse_shape = (64, 48, 32), (32, 24, 16)
    periods = (3, 2, 1)
    fine = _coarse_cosine(fine_shape, periods, v_fine).to(device)
    coarse = _coarse_cosine(coarse_shape, periods, v_coarse).to(device)
    out = rfsc.fourier_crop(fine, coarse_shape)
    assert torch.allclose(out, coarse, atol=1e-4)


def test_fourier_crop_rejects_an_upsample():
    fine = torch.zeros((8, 8, 8))
    with pytest.raises(ValueError):
        rfsc.fourier_crop(fine, (16, 8, 8))


def test_jitter_bound_is_one_at_dc_and_decays():
    assert rfsc.jitter_bound(0.0, 10.0, 5.0) == 1.0
    nyquist = 1.0 / (2.0 * 10.0)
    values = [
        rfsc.jitter_bound(f * nyquist, 10.0, 4.0)
        for f in (0.25, 0.5, 0.75, 1.0)
    ]
    assert all(b > a for a, b in zip(values[1:], values[:-1]))
    # Reference values of the bound for the 10 A / 4 A pair.
    assert values[1] == pytest.approx(0.8856, abs=2e-3)
    assert values[2] == pytest.approx(0.7555, abs=2e-3)
