"""Unit tests for ``polnet.render.solvent`` on synthetic inputs."""

import math

import pytest
import torch

from polnet.render import kernels, solvent

DEVICES = ["cpu"] + (["cuda"] if torch.cuda.is_available() else [])


@pytest.fixture(params=DEVICES)
def device(request):
    return request.param


def test_water_number_density():
    assert solvent.water_number_density(0.93) == pytest.approx(
        0.031086, rel=1e-3
    )


def test_ice_level_volts():
    assert solvent.ice_level(0.93) == pytest.approx(4.53, abs=5e-3)


def test_ice_level_zero_density():
    assert solvent.ice_level(0.0) == 0.0


def test_occupancy_integrates_to_vdw_volume(device):
    shape = (48, 48, 48)
    v_size = 2.0
    grid = torch.zeros(shape, dtype=torch.float32, device=device)
    vdw_volume = 4.0 / 3.0 * math.pi * 1.7**3
    grid[24, 24, 24] = vdw_volume
    k2 = kernels.k2_grid(shape, v_size, device)
    occ = solvent.occupancy(grid, v_size, k2, sigma_A=3.0)

    integral = (occ.sum() * v_size**3).item()
    expected = vdw_volume * solvent.VDW_VOLUME_SCALE
    assert integral == pytest.approx(expected, rel=1e-3)
    assert torch.all(occ <= 1.0)


def test_white_noise_deterministic_per_seed(device):
    a = solvent.white_noise((16, 16, 16), (0, 0, 0), 1, 0, device)
    b = solvent.white_noise((16, 16, 16), (0, 0, 0), 1, 0, device)
    assert torch.equal(a, b)


def test_white_noise_differs_across_seeds(device):
    a = solvent.white_noise((16, 16, 16), (0, 0, 0), 1, 0, device)
    c = solvent.white_noise((16, 16, 16), (0, 0, 0), 2, 0, device)
    assert not torch.equal(a, c)


def test_white_noise_windows_agree_on_overlap(device):
    w0 = solvent.white_noise((96, 96, 96), (0, 0, 0), 5, 3, device)
    w1 = solvent.white_noise((96, 96, 96), (32, 16, 8), 5, 3, device)
    overlap0 = w0[32:96, 16:96, 8:96]
    overlap1 = w1[0:64, 0:80, 0:88]
    assert torch.equal(overlap0, overlap1)


def test_white_noise_device_agnostic():
    if not torch.cuda.is_available():
        pytest.skip("no CUDA device visible")
    cpu_field = solvent.white_noise((16, 16, 16), (0, 0, 0), 1, 0, "cpu")
    cuda_field = solvent.white_noise((16, 16, 16), (0, 0, 0), 1, 0, "cuda")
    assert torch.equal(cpu_field, cuda_field.cpu())


def test_texture_statistics(device):
    shape = (128, 128, 128)
    v_size = 1.0
    length_A = 3.0
    k2 = kernels.k2_grid(shape, v_size, device)
    field = solvent.texture(
        shape, (0, 0, 0), v_size, length_A, 0, 0, device, k2
    )

    mean = field.mean().item()
    variance = field.var().item()
    assert mean == pytest.approx(0.0, abs=0.02)
    assert variance == pytest.approx(1.0, abs=0.05)

    lag = 3
    autocorr = (field * torch.roll(field, lag, dims=0)).mean() / field.var()
    assert autocorr.item() == pytest.approx(math.exp(-0.5), abs=0.05)


def test_hydrocarbon_continuum_at_the_native_popc_core_density():
    """B: CH2 at the native CHARMM36 POPC core's heavy-atom density (0.0365
    per A^3 on average, 0.85 g/cm^3; 0.72 at the mid-plane, the default)
    with the atoms' scattering factors."""
    assert solvent.HYDROCARBON_DENSITY_G_CM3 == 0.72
    assert solvent.hydrocarbon_level(0.72) == pytest.approx(5.28, abs=5e-3)
    assert solvent.hydrocarbon_occupancy(0.72) == pytest.approx(
        0.700, abs=1e-3
    )
    n = solvent.hydrocarbon_number_density(0.85)
    assert n == pytest.approx(0.03649, rel=1e-3)
    s0 = torch.zeros(())
    f_c, f_h = float(kernels.f_e("C", s0)), float(kernels.f_e("H", s0))
    assert solvent.hydrocarbon_level(0.85) == pytest.approx(
        n * kernels.C_SCATTERING_V_A2 * (f_c + 2 * f_h)
    )
    assert solvent.hydrocarbon_level(0.85) == pytest.approx(6.23, abs=5e-3)
    assert solvent.hydrocarbon_level(
        0.85, fold_hydrogens=False
    ) == pytest.approx(4.38, abs=5e-3)
    assert solvent.hydrocarbon_level(0.0) == 0.0
    # its own vdW occupancy: the carbon Bondi sphere, scaled like every atom
    v_c = 4.0 / 3.0 * math.pi * 1.7**3
    assert solvent.hydrocarbon_occupancy(0.85) == pytest.approx(
        n * v_c * solvent.VDW_VOLUME_SCALE
    )
    assert solvent.hydrocarbon_occupancy(0.85) == pytest.approx(
        0.826, abs=1e-3
    )
    # scales with the density, like the ice
    assert solvent.hydrocarbon_level(0.425) == pytest.approx(
        0.5 * solvent.hydrocarbon_level(0.85)
    )
