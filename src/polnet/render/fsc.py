"""Fourier shell correlation between two real-space density fields.

:func:`fsc` is the shell-averaged correlation in Fourier space
between two volumes, e.g. a render and a reference;
:func:`resolution_at` reads a resolution off a curve at a threshold
crossing, the usual "FSC = 0.5" convention.

:func:`fourier_crop` and :func:`jitter_bound` serve the render
self-consistency check across voxel sizes
(``tests/integration/test_render_consistency.py``): the same sample
rendered at ``v`` and at a finer ``v_fine``, the fine volume
Fourier-cropped to the coarse grid, and the FSC between the two held
above a band threshold and above the incoherent nearest-voxel jitter bound.
"""

import math
from collections.abc import Sequence

import torch

from .kernels import _fold_axis


def fsc(
    a: torch.Tensor,
    b: torch.Tensor,
    v_size: float,
    n_shells: int | None = None,
) -> tuple[torch.Tensor, torch.Tensor]:
    """Shell-averaged Fourier shell correlation of two real fields.

    Both fields are Fourier-transformed in full (``fftn``, not the
    half-spectrum ``rfftn``). The shells are ``n_shells`` bins of equal
    width in ``|k|``, from ``0`` to the Nyquist frequency
    ``1 / (2 * v_size)``; the frequencies beyond it (the corners of the
    spectrum) are added to the last shell. The per-shell value is
    ``Re(sum A conj(B)) / sqrt(sum |A|^2 * sum |B|^2)``, accumulated in
    float64, and ``0`` where that denominator is zero.

    Args:
        a (torch.Tensor): Real tensor of shape ``(nx, ny, nz)``.
        b (torch.Tensor): Real tensor of the same shape as ``a``, on the
            same device.
        v_size (float): Voxel size in A.
        n_shells (int | None): Number of shells; ``None`` takes
            ``min(shape) // 2``.

    Returns:
        tuple[torch.Tensor, torch.Tensor]: ``(freq, curve)``, float32
        tensors of shape ``(n_shells,)`` on the device of ``a``: the shell
        centre frequencies in 1/A, and the FSC value in each shell.
    """
    shape = tuple(a.shape)
    if n_shells is None:
        n_shells = min(shape) // 2

    device = a.device
    spectrum_a = torch.fft.fftn(a)
    spectrum_b = torch.fft.fftn(b)

    freqs = [torch.fft.fftfreq(s, d=v_size, device=device) for s in shape]
    k2 = (
        freqs[0][:, None, None] ** 2
        + freqs[1][None, :, None] ** 2
        + freqs[2][None, None, :] ** 2
    )
    k = torch.sqrt(k2)

    nyquist = 1.0 / (2.0 * v_size)
    width = nyquist / n_shells
    shell_idx = torch.clamp((k / width).long(), max=n_shells - 1)
    flat_idx = shell_idx.reshape(-1)

    numerator = (spectrum_a * torch.conj(spectrum_b)).real
    numerator = numerator.reshape(-1).to(torch.float64)
    power_a = spectrum_a.abs().pow(2).reshape(-1).to(torch.float64)
    power_b = spectrum_b.abs().pow(2).reshape(-1).to(torch.float64)

    sum_num = torch.zeros(n_shells, dtype=torch.float64, device=device)
    sum_a = torch.zeros(n_shells, dtype=torch.float64, device=device)
    sum_b = torch.zeros(n_shells, dtype=torch.float64, device=device)
    sum_num.index_add_(0, flat_idx, numerator)
    sum_a.index_add_(0, flat_idx, power_a)
    sum_b.index_add_(0, flat_idx, power_b)

    denom = torch.sqrt(sum_a * sum_b)
    curve = torch.where(denom > 0, sum_num / denom, torch.zeros_like(denom))

    shell_freq = (
        torch.arange(n_shells, dtype=torch.float64, device=device) + 0.5
    ) * width

    return shell_freq.to(torch.float32), curve.to(torch.float32)


def resolution_at(
    freq: torch.Tensor, curve: torch.Tensor, threshold: float = 0.5
) -> float:
    """Resolution at the first shell where the curve drops below a threshold.

    Finds the first pair of consecutive shells where ``curve`` goes
    from at or above ``threshold`` to below it, and linearly
    interpolates the crossing frequency between them.

    Args:
        freq (torch.Tensor): Shell centre frequencies in 1/A, as returned
            by :func:`fsc`.
        curve (torch.Tensor): FSC value per shell, same shape as ``freq``.
        threshold (float): Crossing threshold.

    Returns:
        float: ``1 / freq`` at the crossing, in A; ``inf`` when there is no
        such pair, which includes a curve that is below the threshold from
        its first shell on.
    """
    freq = freq.detach().to("cpu")
    curve = curve.detach().to("cpu")
    for i in range(1, freq.shape[0]):
        c0, c1 = float(curve[i - 1]), float(curve[i])
        if c1 < threshold <= c0:
            f0, f1 = float(freq[i - 1]), float(freq[i])
            frac = (threshold - c0) / (c1 - c0)
            freq_cross = f0 + frac * (f1 - f0)
            return 1.0 / freq_cross
    return float("inf")


def fourier_crop(
    fine: torch.Tensor, coarse_shape: Sequence[int]
) -> torch.Tensor:
    """Fourier-crop a fine-grid volume down to a coarser grid.

    Forward ``fftn``, a crop of each axis to ``coarse_shape``
    (:func:`polnet.render.kernels._fold_axis`), inverse ``fftn``, and the
    real part scaled by the voxel-count ratio so the mean is preserved.
    This is the band-limited resampling of the fine render onto the coarse
    grid: at an integer ratio, a field with no power at or above the
    coarse Nyquist comes back as its own samples at every ratio-th node,
    to float32 rounding.

    Args:
        fine (torch.Tensor): Real tensor, the fine-grid volume; transformed
            as float32.
        coarse_shape (Sequence[int]): Target shape, one entry per axis of
            ``fine`` and none larger than that axis.

    Returns:
        torch.Tensor: float32 tensor of shape ``coarse_shape`` on the
        device of ``fine``.

    Raises:
        ValueError: If ``coarse_shape`` has another number of axes than
            ``fine``, or exceeds it on some axis.
        IndexError: If a size of ``coarse_shape`` is 0, which is not
            checked here; :func:`polnet.render.kernels.fourier_crop`, the
            same crop on an ``rfftn`` spectrum, raises ``ValueError``
            for it.
    """
    if len(coarse_shape) != fine.ndim or any(
        m > n for m, n in zip(coarse_shape, fine.shape)
    ):
        raise ValueError(
            f"coarse_shape {tuple(coarse_shape)} does not fit inside "
            f"{tuple(fine.shape)}"
        )
    spectrum = torch.fft.fftn(fine.to(torch.float32))
    for axis, m in enumerate(coarse_shape):
        if m != spectrum.shape[axis]:
            spectrum = _fold_axis(spectrum, axis, m)
    out = torch.fft.ifftn(spectrum).real
    scale = float(math.prod(coarse_shape)) / float(math.prod(fine.shape))
    return (out * scale).to(torch.float32)


def jitter_bound(k: float, v_coarse: float, v_fine: float) -> float:
    """Incoherent lower bound on the FSC of two nearest-voxel renders.

    A nearest-voxel deposit is a uniform position jitter of ``+-v/2``; its
    coherent fraction at frequency ``k`` is ``sinc(pi k v)``, with
    ``sinc(x) = sin(x) / x``. In the worst case, an incoherent structure
    factor, the FSC of the two renders is the product of the two voxel
    sizes' fractions.

    Args:
        k (float): Frequency in 1/A.
        v_coarse (float): Voxel size of one render, in A.
        v_fine (float): Voxel size of the other render, in A.

    Returns:
        float: ``sinc(pi k v_coarse) * sinc(pi k v_fine)``, which is 1 at
        ``k = 0``.
    """
    return float(_sinc(math.pi * k * v_coarse) * _sinc(math.pi * k * v_fine))


def _sinc(x: float) -> float:
    """``sin(x) / x`` with the limit 1 at ``x = 0``."""
    return 1.0 if x == 0.0 else math.sin(x) / x
