"""Unit tests for ``polnet.render.kernels`` on synthetic inputs."""

import math

import pytest
import torch

from polnet.render import kernels

F_E_ZERO = {
    "H": 0.5288,
    "C": 2.5088,
    "N": 2.2135,
    "O": 1.9834,
    "P": 5.4876,
    "S": 5.1604,
}


@pytest.mark.parametrize("element,expected", F_E_ZERO.items())
def test_f_e_zero_sanity(element, expected):
    value = kernels.f_e(element, torch.zeros(()))
    assert value.item() == pytest.approx(expected, rel=1e-3)


def test_f_e_monotonic_in_s_for_carbon():
    s = torch.linspace(0.0, 2.0, steps=50)
    values = kernels.f_e("C", s)
    assert torch.all(values[1:] < values[:-1])


def test_gaussian_at_k_zero_is_one():
    k2 = torch.zeros((3, 3, 2))
    assert torch.allclose(kernels.gaussian(k2, 4.5), torch.ones_like(k2))


def test_gaussian_value():
    sigma_A = 4.5
    k2 = torch.tensor([0.02])
    expected = math.exp(-2.0 * math.pi**2 * sigma_A**2 * 0.02)
    assert kernels.gaussian(k2, sigma_A).item() == pytest.approx(
        expected, rel=1e-6
    )


def test_scattering_kernel_at_k_zero():
    k2 = torch.zeros((2, 2, 2))
    value = kernels.kernel("scattering", "C", k2, sigma_A=3.0)
    expected = kernels.C_SCATTERING_V_A2 * kernels.f_e("C", torch.zeros(()))
    assert torch.allclose(value, torch.full_like(value, expected.item()))


def test_scattering_kernel_is_the_product():
    sigma_A, b_factor = 2.5, 40.0
    k2 = torch.tensor([0.09])
    s = torch.sqrt(k2) / 2.0
    expected = (
        kernels.C_SCATTERING_V_A2
        * kernels.f_e("C", s)
        * math.exp(-2.0 * math.pi**2 * sigma_A**2 * 0.09)
        * math.exp(-b_factor * float(s) ** 2)
    )
    value = kernels.kernel(
        "scattering", "C", k2, sigma_A=sigma_A, b_factor_A2=b_factor
    )
    assert value.item() == pytest.approx(expected.item(), rel=1e-5)


def test_kernel_unknown_model_raises():
    k2 = torch.zeros((2, 2, 2))
    with pytest.raises(ValueError, match="unknown density model"):
        kernels.kernel("not_a_model", "C", k2, sigma_A=1.0)


def test_kernel_requires_sigma():
    k2 = torch.zeros((2, 2, 2))
    with pytest.raises(TypeError):
        kernels.kernel("scattering", "C", k2)


def test_f_e_unknown_element_raises():
    with pytest.raises(KeyError):
        kernels.f_e("Xx", torch.zeros(()))


def test_k2_grid_shape_and_value():
    nx, ny, nz = 8, 8, 8
    v_size = 2.0
    k2 = kernels.k2_grid((nx, ny, nz), v_size, "cpu")
    assert k2.shape == (nx, ny, nz // 2 + 1)
    assert k2.dtype == torch.float32
    expected = (1.0 / (nx * v_size)) ** 2
    assert k2[1, 0, 0].item() == pytest.approx(expected, rel=1e-6)


DEVICES = ["cpu"] + (["cuda"] if torch.cuda.is_available() else [])


@pytest.fixture(params=DEVICES)
def device(request):
    return request.param


def _crop_real(x, coarse):
    spec = torch.fft.rfftn(x)
    out = kernels.fourier_crop(spec, tuple(x.shape), coarse)
    return torch.fft.irfftn(out, s=coarse)


def _random(shape, device, seed=0):
    g = torch.Generator().manual_seed(seed)
    return torch.randn(shape, generator=g, dtype=torch.float64).to(device)


def test_fourier_crop_identity_same_object(device):
    x = _random((4, 6, 8), device)
    spec = torch.fft.rfftn(x)
    assert kernels.fourier_crop(spec, (4, 6, 8), (4, 6, 8)) is spec


@pytest.mark.parametrize("s", [2, 3])
@pytest.mark.parametrize("coarse", [(8, 6, 10), (7, 9, 5), (6, 7, 8)])
def test_fourier_crop_matches_fsc(device, s, coarse):
    from polnet.render import fsc as rfsc

    fine = tuple(s * m for m in coarse)
    x = _random(fine, device).to(torch.float32)
    got = _crop_real(x, coarse)
    ref = rfsc.fourier_crop(x, coarse)
    assert (got - ref).abs().max().item() < 1e-5 * x.std().item()


@pytest.mark.parametrize("s", [2, 3])
def test_fourier_crop_conserves_mean(device, s):
    coarse = (6, 5, 8)
    fine = tuple(s * m for m in coarse)
    x = _random(fine, device) + 1.7
    got = _crop_real(x, coarse)
    assert got.mean().item() == pytest.approx(x.mean().item(), rel=1e-6)


def _cosine(shape, axis, freq, device, phase=0.3):
    idx = torch.arange(shape[axis], dtype=torch.float64, device=device)
    wave = torch.cos(2.0 * math.pi * freq * idx / shape[axis] + phase)
    view = [1, 1, 1]
    view[axis] = -1
    return wave.view(view).expand(shape).contiguous()


@pytest.mark.parametrize("axis", [0, 1, 2])
def test_fourier_crop_keeps_cosine_below_nyquist(device, axis):
    coarse = (8, 10, 12)
    fine = (16, 20, 24)
    x = _cosine(fine, axis, 2, device)
    got = _crop_real(x, coarse)
    ref = _cosine(coarse, axis, 2, device)
    assert (got - ref).abs().max().item() < 1e-5


@pytest.mark.parametrize("axis", [0, 1, 2])
def test_fourier_crop_removes_cosine_above_nyquist(device, axis):
    coarse = (8, 10, 12)
    fine = (16, 20, 24)
    x = _cosine(fine, axis, fine[axis] // 2 - 1, device)
    got = _crop_real(x, coarse)
    assert got.pow(2).sum().item() < 1e-6 * x.pow(2).sum().item()


@pytest.mark.parametrize("axis", [0, 1, 2])
def test_fourier_crop_keeps_nyquist_amplitude(device, axis):
    coarse = (8, 10, 12)
    fine = (16, 20, 24)
    x = _cosine(fine, axis, coarse[axis] // 2, device, phase=0.0)
    got = _crop_real(x, coarse)
    ref = _cosine(coarse, axis, coarse[axis] // 2, device, phase=0.0)
    assert got.abs().max().item() == pytest.approx(1.0, abs=1e-5)
    assert (got - ref).abs().max().item() < 1e-5


def test_fourier_crop_rejects_bad_shapes():
    x = torch.zeros((12, 12, 12))
    spec = torch.fft.rfftn(x)
    with pytest.raises(ValueError):
        kernels.fourier_crop(spec, (12, 12, 12), (6, 4, 6))
    with pytest.raises(ValueError):
        kernels.fourier_crop(spec, (12, 12, 12), (5, 5, 5))
    with pytest.raises(ValueError):
        kernels.fourier_crop(spec, (12, 12), (6, 6))
    with pytest.raises(ValueError):
        kernels.fourier_crop(spec, (12, 12, 10), (6, 6, 5))


def _radial_k2(n=64, v_size=2.0):
    k = torch.linspace(0.0, 1.2 / (2.0 * v_size), n)
    return k, k * k, v_size


def test_taper_start_one_is_ones():
    _, k2, v = _radial_k2()
    assert torch.equal(kernels.taper(k2, v, 1.0), torch.ones_like(k2))


def test_taper_profile():
    k, k2, v = _radial_k2()
    start = 0.6
    k_nyq = 1.0 / (2.0 * v)
    out = kernels.taper(k2, v, start)
    assert out.dtype == k2.dtype and out.shape == k2.shape
    assert torch.all(out[k <= start * k_nyq] == 1.0)
    assert torch.all(out[k >= k_nyq] == 0.0)
    mid = kernels.taper(
        torch.tensor([(0.5 * (1 + start) * k_nyq) ** 2]), v, start
    )
    assert mid.item() == pytest.approx(0.5, abs=1e-6)
    assert torch.all(out[1:] <= out[:-1] + 1e-7)


@pytest.mark.parametrize("start", [0.0, 1.5])
def test_taper_rejects_bad_start(start):
    with pytest.raises(ValueError):
        kernels.taper(torch.zeros(3), 2.0, start)
