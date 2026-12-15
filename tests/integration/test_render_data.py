"""Integration tests for the density renderer against real templates.

Uses the checked-in template registry (no synthetic fixtures) to
check the interior occupancy of a large protein and the scattering
integral of a rendered template.
Runs on CUDA when a device is visible, else CPU.
"""

import numpy as np
import torch

from polnet.render import kernels
from polnet.render.density import (
    ELEMENT_SYMBOL,
    Instances,
    RenderParams,
    render_tile,
)
from polnet.templates.cache import atoms as cached_atoms

DEVICE = "cuda" if torch.cuda.is_available() else "cpu"


def _identity_instance(atom_set, position):
    """One instance of ``atom_set`` at ``position`` with no rotation."""
    return Instances(
        atoms=atom_set,
        positions=np.asarray([position], dtype=np.float32),
        quaternions=np.asarray([[1.0, 0.0, 0.0, 0.0]], dtype=np.float32),
    )


def _centre_position(shape, v_size: float) -> np.ndarray:
    """World position of a box's centre: ``(shape - 1) / 2 * v_size``."""
    centre = (np.asarray(shape, dtype=np.float64) - 1.0) / 2.0
    return (centre * v_size).astype(np.float32)


def test_large_protein_interior_occupancy_at_10A(registry):
    """Summed vdW volumes, scaled by ``VDW_VOLUME_SCALE``, fill

    protein interiors at 10 A: with the volume scale the core median
    reaches 1 and the 10th percentile about 0.86, over the render's
    core voxels (density >= 0.6 of its max) on pdb_1bxn (compact,
    18104 atoms).
    """
    v_size = 10.0
    shape = (52, 52, 52)
    atom_set = cached_atoms(registry, "pdb_1bxn")
    position = _centre_position(shape, v_size)
    instances = _identity_instance(atom_set, position)

    params = RenderParams(
        v_size=v_size,
        resolution_A=10.0,
        gaussian_sigma_factor=0.225,
        ice_density_g_cm3=0.0,
    )
    tile = render_tile([instances], shape, params, device=DEVICE)
    occ = tile.occupancy.detach().cpu().numpy()
    dens = tile.density.detach().cpu().numpy()

    max_occ = float(occ.max())
    assert max_occ == 1.0, (
        "pdb_1bxn occupancy: expected the clamp to engage somewhere "
        f"in the box, got max {max_occ}"
    )

    core = occ[dens >= 0.6 * dens.max()]
    # Measured: 224 core voxels, median 1.000, 10th
    # percentile 0.862.
    median_occ = float(np.median(core))
    p10_occ = float(np.percentile(core, 10))
    assert median_occ >= 0.95, (
        "pdb_1bxn core-voxel occupancy median: expected >= 0.95, "
        f"got {median_occ} over {core.size} voxels"
    )
    assert p10_occ >= 0.80, (
        "pdb_1bxn core-voxel occupancy 10th percentile: expected "
        f">= 0.80, got {p10_occ} over {core.size} voxels"
    )


def _render_3qm1_integral(registry, density_model, **extra):
    """Integral of a rendered ``pdb_3qm1`` (ice off) and its atom set."""
    v_size = 10.0
    shape = (48, 48, 48)
    atom_set = cached_atoms(registry, "pdb_3qm1")
    position = _centre_position(shape, v_size)
    instances = _identity_instance(atom_set, position)
    params = RenderParams(
        v_size=v_size,
        density_model=density_model,
        resolution_A=10.0,
        ice_density_g_cm3=0.0,
        **extra,
    )
    tile = render_tile([instances], shape, params, device=DEVICE)
    return (tile.density.sum() * v_size**3).item(), atom_set


def _heavy_f0(atom_set):
    """Sum of f_e(0) over the heavy atoms of ``atom_set``."""
    unique, counts = np.unique(atom_set.z, return_counts=True)
    s0 = torch.zeros(())
    return sum(
        count * float(kernels.f_e(ELEMENT_SYMBOL[int(z_val)], s0))
        for z_val, count in zip(unique, counts)
    )


def _check(integral, expected, label):
    rel_err = abs(integral - expected) / expected
    assert rel_err < 0.005, (
        f"{label} on pdb_3qm1: expected within 0.5%, got {integral} vs "
        f"{expected} ({rel_err * 100:.4f}%)"
    )


def test_scattering_integrates_to_c_times_sum_f_e0(registry):
    """scattering integral == C * (sum f_e(0) + sum(n_H) f_H(0)), 0.5%."""
    integral, atom_set = _render_3qm1_integral(registry, "scattering")
    f_h0 = float(kernels.f_e("H", torch.zeros(())))
    total_f0 = _heavy_f0(atom_set) + float(atom_set.n_h.sum()) * f_h0
    expected = kernels.C_SCATTERING_V_A2 * total_f0
    _check(integral, expected, "scattering integral vs C*(heavy + H) f_e(0)")


def test_scattering_integral_without_hydrogens(registry):
    """fold_hydrogens=False: scattering integral == C * sum(f_e(0))."""
    integral, atom_set = _render_3qm1_integral(
        registry, "scattering", fold_hydrogens=False
    )
    expected = kernels.C_SCATTERING_V_A2 * _heavy_f0(atom_set)
    _check(integral, expected, "scattering integral vs C*sum f_e(0), no fold")
