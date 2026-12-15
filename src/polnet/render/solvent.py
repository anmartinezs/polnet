"""Continuum solvent: ice level, occupancy, and the texture field.

Ice is modelled as a continuum excluded volume: a constant level, in
volts (:func:`ice_level`), filling every voxel not occupied by an
atom's van der Waals volume (:func:`vdw_fill`, :func:`occupancy`),
plus an optional textured perturbation (:func:`texture`). The texture
is the only randomness of the density render; its noise is drawn in
fixed global 64^3-voxel blocks (:func:`white_noise`) so that any tile
assembles the same noise for the same voxels. The filtered texture of
two tiles then agrees away from each tile's edges, though not to
rounding (:func:`texture`). The hydrocarbon continuum of a lipid
membrane's core (:func:`hydrocarbon_level`,
:func:`hydrocarbon_occupancy`) is defined here too.
"""

import hashlib
from collections.abc import Sequence
import math

import torch

from polnet.templates.atoms import VDW_RADIUS_A

from . import kernels

AVOGADRO = 6.02214076e23
WATER_MOLAR_MASS_G = 18.015

# Summed Bondi volumes without hydrogens underfill protein interiors;
# 1.1 is the smallest scale at which the 1bxn, 4v4r and 3qm1 core
# medians reach 0.95 at 10 A, and matches the roughly-one-tenth
# hydrogen shortfall.
VDW_VOLUME_SCALE = 1.1

# The hydrocarbon continuum of an atomistic lipid membrane's core
# (``render.band_core_fill``): liquid hydrocarbon modelled as CH2
# groups at a mass density, the way ice is H2O at ``ice_density_g_cm3``,
# with the same zero-frequency scattering factors. The fill floors the
# core at the continuum's level, so the default density,
# :data:`HYDROCARBON_DENSITY_G_CM3`, is that of the core's least dense
# region, the terminal methyls at the mid-plane: a gap between lipids
# is filled to the darkest level a packed core shows, never above the
# natural trough, and the head-core-head profile keeps its shape.
# Measured on the native CHARMM36 POPC bilayer: the 200 conformers of
# data/templates/membranes/popc_charmm36_ensemble.pdb keep the
# coordinates of NMRlipids' start.gro (Zenodo 1198158); re-wrapped into
# their 79.75 A box (the edge with no cross-lipid clash at the seam) the
# heavy-atom density is 0.0308 per A^3 over |z| <= 2.5 A (3.85 per 5 A
# voxel, all carbon, 2.2 hydrogens each), 0.72 g/cm^3 as CH2; the chain
# plateau 5 <= |z| <= 12 A is 0.0373 (0.87 g/cm^3) and the core average
# |z| <= 15 A 0.0365 (4.56 per voxel, 0.85 g/cm^3, 6 % O, 1.8 H each) --
# liquid hexadecane is 0.77, the fluid-phase methylene volume of 28.1 A^3
# (Nagle & Tristram-Nagle 2000) 0.83. At the core average the floor
# sits at the plateau (6.23 V): the whole core is flattened above the
# band-edge peaks (6.6 V on the r = 200 A vesicle) and the bimodal profile is
# lost; see docs/user_guide/configuration.md.
HYDROCARBON_MOLAR_MASS_G = 14.027  # CH2
HYDROCARBON_DENSITY_G_CM3 = 0.72

_BLOCK = 64


def water_number_density(ice_density_g_cm3: float) -> float:
    """Return the water number density of bulk ice, per A^3.

    Args:
        ice_density_g_cm3 (float): Bulk ice/water density in g/cm^3.

    Returns:
        float: Molecules per cubic A (0.0311 at 0.93 g/cm^3).
    """
    return ice_density_g_cm3 * AVOGADRO / WATER_MOLAR_MASS_G * 1e-24


def ice_level(ice_density_g_cm3: float) -> float:
    """Ice level in volts.

    Args:
        ice_density_g_cm3 (float): Bulk ice density in g/cm^3; ``0``, the
            value that disables the solvent, yields ``0.0``.

    Returns:
        float: ``n_w * C * (f_O(0) + 2 f_H(0))``, in volts (4.53 V at
        0.93 g/cm^3).
    """
    if ice_density_g_cm3 == 0:
        return 0.0
    n_w = water_number_density(ice_density_g_cm3)
    s0 = torch.zeros(())
    f_o0 = float(kernels.f_e("O", s0))
    f_h0 = float(kernels.f_e("H", s0))
    return n_w * kernels.C_SCATTERING_V_A2 * (f_o0 + 2.0 * f_h0)


def hydrocarbon_number_density(density_g_cm3: float) -> float:
    """Return the CH2 number density of a hydrocarbon continuum, per A^3.

    Args:
        density_g_cm3 (float): Hydrocarbon mass density in g/cm^3, as
            CH2 (:data:`HYDROCARBON_MOLAR_MASS_G`).

    Returns:
        float: Methylene groups per cubic A.
    """
    return density_g_cm3 * AVOGADRO / HYDROCARBON_MOLAR_MASS_G * 1e-24


def hydrocarbon_level(
    density_g_cm3: float, fold_hydrogens: bool = True
) -> float:
    """Potential of a hydrocarbon continuum in volts.

    ``n_CH2 * C * (f_C(0) + 2 f_H(0))``: the same scattering factors
    at zero frequency as the atoms and the ice. The two hydrogens of
    each methylene are counted only when the render folds hydrogens
    (:attr:`~polnet.render.density.RenderParams.fold_hydrogens`), so
    the continuum is the level the lipid tails themselves render at.

    Args:
        density_g_cm3 (float): Hydrocarbon mass density in g/cm^3, as CH2;
            ``0`` yields ``0.0``.
        fold_hydrogens (bool): Whether the render deposits the
            implicit hydrogens.

    Returns:
        float: The level in volts (5.28 V at the default 0.72 g/cm^3 with
        the hydrogens, 3.71 V without; 6.23 V / 4.38 V at 0.85).
    """
    if density_g_cm3 == 0:
        return 0.0
    n = hydrocarbon_number_density(density_g_cm3)
    s0 = torch.zeros(())
    f_c0 = float(kernels.f_e("C", s0))
    f_h0 = float(kernels.f_e("H", s0)) if fold_hydrogens else 0.0
    return n * kernels.C_SCATTERING_V_A2 * (f_c0 + 2.0 * f_h0)


def hydrocarbon_occupancy(density_g_cm3: float) -> float:
    """Van der Waals occupancy of the hydrocarbon continuum itself.

    ``n_CH2 * V_C * VDW_VOLUME_SCALE``, the carbon's Bondi sphere
    scaled as every rendered atom's is: the occupancy the lipid atoms
    of a core packed at ``density_g_cm3`` reach (0.70 at the default
    0.72 g/cm^3, 0.83 at 0.85; not 1), so it is the reference against
    which :func:`polnet.render.density.render_tile` measures each voxel's
    shortfall for the band core fill.

    Args:
        density_g_cm3 (float): Hydrocarbon mass density in g/cm^3, as CH2.

    Returns:
        float: The occupancy, unclamped.
    """
    v_c = 4.0 / 3.0 * math.pi * VDW_RADIUS_A["C"] ** 3
    return hydrocarbon_number_density(density_g_cm3) * v_c * VDW_VOLUME_SCALE


def vdw_fill(
    volume_grid: torch.Tensor,
    v_size: float,
    k2: torch.Tensor,
    sigma_A: float,
) -> torch.Tensor:
    """Unclamped, smoothed van der Waals fill of a binned volume grid.

    The deposited volume is scaled by :data:`VDW_VOLUME_SCALE` and divided
    by the voxel volume before smoothing. This is the atom-only term
    behind the clamp of :func:`occupancy`, called directly by
    :func:`polnet.render.density.render_tile` so the lipid band can be
    applied before the clamp.

    Args:
        volume_grid (torch.Tensor): Per-voxel deposited van der Waals
            volume, in A^3.
        v_size (float): Voxel size in A.
        k2 (torch.Tensor): ``|k|^2`` on the rfftn grid of ``volume_grid``.
        sigma_A (float): Smoothing Gaussian width in A.

    Returns:
        torch.Tensor: Smoothed fill, same shape as ``volume_grid``, not
        clamped to ``[0, 1]``.
    """
    spectrum = vdw_fill_spectrum(volume_grid, v_size, k2, sigma_A)
    return torch.fft.irfftn(spectrum, s=volume_grid.shape)


def vdw_fill_spectrum(
    volume_grid: torch.Tensor,
    v_size: float,
    k2: torch.Tensor,
    sigma_A: float,
) -> torch.Tensor:
    """Smoothed ``rfftn`` spectrum of the van der Waals fill.

    The part of :func:`vdw_fill` that comes before the inverse transform.

    Args:
        volume_grid (torch.Tensor): Per-voxel deposited van der Waals
            volume, in A^3.
        v_size (float): Voxel size in A.
        k2 (torch.Tensor): ``|k|^2`` on the rfftn grid of ``volume_grid``.
        sigma_A (float): Smoothing Gaussian width in A.

    Returns:
        torch.Tensor: Complex spectrum on the rfftn grid of ``volume_grid``.
    """
    density = volume_grid * VDW_VOLUME_SCALE / v_size**3
    return torch.fft.rfftn(density) * kernels.gaussian(k2, sigma_A)


def occupancy(
    volume_grid: torch.Tensor,
    v_size: float,
    k2: torch.Tensor,
    sigma_A: float,
) -> torch.Tensor:
    """Fractional van der Waals occupancy of a binned volume grid.

    Args:
        volume_grid (torch.Tensor): Per-voxel deposited van der Waals
            volume, in A^3.
        v_size (float): Voxel size in A.
        k2 (torch.Tensor): ``|k|^2`` on the rfftn grid of ``volume_grid``.
        sigma_A (float): Smoothing Gaussian width in A.

    Returns:
        torch.Tensor: :func:`vdw_fill` clamped to ``[0, 1]``, of the
        shape of ``volume_grid``.
    """
    return torch.clamp(vdw_fill(volume_grid, v_size, k2, sigma_A), 0.0, 1.0)


def _block_seed(seed: int, tomo_index: int, bx: int, by: int, bz: int) -> int:
    """Stable 64-bit seed for one global noise block."""
    digest = hashlib.blake2b()
    for value in (seed, tomo_index, bx, by, bz):
        digest.update(int(value).to_bytes(8, "little", signed=True))
    return int.from_bytes(digest.digest()[:8], "little")


def white_noise(
    shape: Sequence[int],
    origin_voxels: Sequence[int],
    seed: int,
    tomo_index: int,
    device: str | torch.device,
) -> torch.Tensor:
    """Standard-normal field assembled from fixed global 64^3 blocks.

    Block ``(bx, by, bz)`` covers the global voxels ``[64 bx, 64 bx + 64)``
    etc.; its values are drawn as a full 64^3 tensor on the CPU, from a
    generator seeded by a hash of ``(seed, tomo_index, bx, by, bz)``, and
    the assembled window is copied to ``device``, so the result does not
    depend on ``device``. Every window is cut from the same blocks: two
    windows hold the same values at the voxels they share.

    Args:
        shape (Sequence[int]): ``(nx, ny, nz)`` of the requested window.
        origin_voxels (Sequence[int]): Global voxel origin of the window.
        seed (int): Base seed.
        tomo_index (int): Tomogram index, mixed into the block seed.
        device (str | torch.device): Torch device for the returned tensor.

    Returns:
        torch.Tensor: float32 tensor of shape ``shape`` on ``device``.
    """
    shape = tuple(int(v) for v in shape)
    origin = tuple(int(v) for v in origin_voxels)
    out = torch.empty(shape, dtype=torch.float32)

    lo = [o // _BLOCK for o in origin]
    hi = [(o + s - 1) // _BLOCK for o, s in zip(origin, shape)]
    for bx in range(lo[0], hi[0] + 1):
        for by in range(lo[1], hi[1] + 1):
            for bz in range(lo[2], hi[2] + 1):
                seed_int = _block_seed(seed, tomo_index, bx, by, bz)
                generator = torch.Generator(device="cpu")
                generator.manual_seed(seed_int)
                block = torch.randn(
                    (_BLOCK, _BLOCK, _BLOCK),
                    generator=generator,
                    dtype=torch.float32,
                )
                gx, gy, gz = bx * _BLOCK, by * _BLOCK, bz * _BLOCK
                x0 = max(origin[0], gx)
                x1 = min(origin[0] + shape[0], gx + _BLOCK)
                y0 = max(origin[1], gy)
                y1 = min(origin[1] + shape[1], gy + _BLOCK)
                z0 = max(origin[2], gz)
                z1 = min(origin[2] + shape[2], gz + _BLOCK)
                if x0 >= x1 or y0 >= y1 or z0 >= z1:
                    continue
                out[
                    x0 - origin[0] : x1 - origin[0],
                    y0 - origin[1] : y1 - origin[1],
                    z0 - origin[2] : z1 - origin[2],
                ] = block[
                    x0 - gx : x1 - gx,
                    y0 - gy : y1 - gy,
                    z0 - gz : z1 - gz,
                ]
    return out.to(device)


def texture(
    shape: Sequence[int],
    origin_voxels: Sequence[int],
    v_size: float,
    length_A: float,
    seed: int,
    tomo_index: int,
    device: str | torch.device,
    k2: torch.Tensor,
    norm_shape: Sequence[int] | None = None,
) -> torch.Tensor:
    """Unit-variance Gaussian random field with a given correlation length.

    Filters :func:`white_noise` with ``H(k) = exp(-pi^2 length_A^2 k2)``
    in Fourier space, then divides by the discrete Parseval factor
    ``sqrt(mean |H(k)|^2)``. That factor is computed on ``norm_shape``
    rather than ``shape`` when given, so every tile of a tiled render
    divides by the same, whole-box factor instead of its own, tile-sized
    one. The filter is periodic on the window: two windows over the same
    voxels share the noise, but their textures differ at the window's
    edges and, less, further in. Measured, in units of the field's
    deviation: of the order of 1.6e-2 four voxels in for ``length_A = 3``
    at 10 A voxels; for 6 A at 3 A voxels the difference reaches the
    ringing floor of the filter, of the order of 5e-5, about six voxels
    in and falls only slowly from there on.

    Args:
        shape (Sequence[int]): ``(nx, ny, nz)`` of the requested window.
        origin_voxels (Sequence[int]): Global voxel origin of the window.
        v_size (float): Voxel size in A.
        length_A (float): Correlation length in A.
        seed (int): Base seed.
        tomo_index (int): Tomogram index, mixed into the block seed.
        device (str | torch.device): Torch device for the returned tensor.
        k2 (torch.Tensor): ``|k|^2`` on the rfftn grid of ``shape``.
        norm_shape (Sequence[int] | None): Shape the Parseval factor is
            computed on; ``None`` (default) uses ``shape`` itself.

    Returns:
        torch.Tensor: float32 tensor of shape ``shape`` on ``device``.
    """
    noise = white_noise(shape, origin_voxels, seed, tomo_index, device)
    h_half = torch.exp(-(math.pi**2) * length_A**2 * k2)
    filtered = torch.fft.irfftn(torch.fft.rfftn(noise) * h_half, s=shape)

    # ``|H(k)|^2 = exp(-2 pi^2 length_A^2 (kx^2 + ky^2 + kz^2))``
    # factorises over the axes, so its mean over the full grid is
    # the product of three 1-D means, computed from three
    # ``fftfreq`` vectors and never from a 3-D tensor of
    # ``norm_shape``, which at a whole-box ``norm_shape`` would be
    # a multi-GB allocation per tile call.
    nx, ny, nz = (int(s) for s in (norm_shape if norm_shape else shape))
    c = 2.0 * (math.pi**2) * length_A**2
    mean_x = torch.mean(torch.exp(-c * torch.fft.fftfreq(nx, d=v_size) ** 2))
    mean_y = torch.mean(torch.exp(-c * torch.fft.fftfreq(ny, d=v_size) ** 2))
    mean_z = torch.mean(torch.exp(-c * torch.fft.fftfreq(nz, d=v_size) ** 2))
    factor = torch.sqrt(mean_x * mean_y * mean_z).to(device)
    return filtered / factor
