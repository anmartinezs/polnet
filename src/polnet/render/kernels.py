"""Per-element Fourier kernels for the density renderer.

One density model, :func:`kernel` ("scattering"): the electron
scattering factors of Peng, Ren, Dudarev and Whelan (1996, Acta Cryst.
A52:257-276), :func:`f_e`, times the resolution-anchor Gaussian
:func:`gaussian` and an optional extra Debye-Waller damping.
:mod:`polnet.render.density` bins atoms into a grid, multiplies its
rFFT by this kernel, and transforms back; the anchor Gaussian alone is
the kernel of its Z-weighted footprint path. Also here:
:func:`k2_grid` (``|k|^2`` on an rfftn grid) and, for the supersampled
render, :func:`fourier_crop` and :func:`taper`.
"""

import math
from collections.abc import Sequence

import torch

C_SCATTERING_V_A2 = 47.878

# Peng, Ren, Dudarev and Whelan 1996, five-Gaussian coefficients:
# element -> (a1..a5 in A, b1..b5 in A^2).
PENG_1996: dict[str, tuple[tuple[float, ...], tuple[float, ...]]] = {
    "H": (
        (0.0349, 0.1201, 0.1970, 0.0573, 0.1195),
        (0.5347, 3.5867, 12.3471, 18.9525, 38.6269),
    ),
    "C": (
        (0.0893, 0.2563, 0.7570, 1.0487, 0.3575),
        (0.2465, 1.7100, 6.4094, 18.6113, 50.2523),
    ),
    "N": (
        (0.1022, 0.3219, 0.7982, 0.8197, 0.1715),
        (0.2451, 1.7481, 6.1925, 17.3894, 48.1431),
    ),
    "O": (
        (0.0974, 0.2921, 0.6910, 0.6990, 0.2039),
        (0.2067, 1.3815, 4.6943, 12.7105, 32.4726),
    ),
    "P": (
        (0.2548, 0.6106, 1.4541, 2.3204, 0.8477),
        (0.2908, 1.8740, 8.5176, 24.3434, 63.2996),
    ),
    "S": (
        (0.2497, 0.5628, 1.3899, 2.1865, 0.7715),
        (0.2681, 1.6711, 7.0267, 19.5377, 50.3888),
    ),
}


def k2_grid(
    shape: Sequence[int], v_size: float, device: str | torch.device
) -> torch.Tensor:
    """Return ``|k|^2`` on the rfftn grid of a real array of ``shape``.

    Args:
        shape (Sequence[int]): ``(nx, ny, nz)`` of the real-space array.
        v_size (float): Voxel size in A.
        device (str | torch.device): Torch device of the returned tensor.

    Returns:
        torch.Tensor: float32 tensor of shape ``(nx, ny, nz // 2 + 1)``,
        in 1/A^2, ``k`` being in cycles per A (``torch.fft.fftfreq``).
    """
    nx, ny, nz = shape
    kx = torch.fft.fftfreq(nx, d=v_size, device=device)
    ky = torch.fft.fftfreq(ny, d=v_size, device=device)
    kz = torch.fft.rfftfreq(nz, d=v_size, device=device)
    k2 = (
        kx[:, None, None] ** 2
        + ky[None, :, None] ** 2
        + kz[None, None, :] ** 2
    )
    return k2.to(torch.float32)


def f_e(element: str, s: torch.Tensor) -> torch.Tensor:
    """Electron scattering factor, Peng et al. (1996) five-Gaussian sum.

    Args:
        element (str): Element symbol, a key of :data:`PENG_1996`.
        s (torch.Tensor): ``|k| / 2`` in 1/A, any tensor shape.

    Returns:
        torch.Tensor: ``sum_i a_i exp(-b_i s^2)`` in A, a tensor of
        the shape of ``s``.

    Raises:
        KeyError: If ``element`` has no tabulated coefficients; the
            exception carries the element name.
    """
    a, b = PENG_1996[element]
    result = torch.zeros_like(s)
    for a_i, b_i in zip(a, b):
        result = result + a_i * torch.exp(-b_i * s * s)
    return result


def gaussian(k2: torch.Tensor, sigma_A: float) -> torch.Tensor:
    """Resolution-anchor Gaussian, ``exp(-2 pi^2 sigma_A^2 k2)``.

    Args:
        k2 (torch.Tensor): ``|k|^2`` in 1/A^2, as
            :func:`k2_grid` returns it.
        sigma_A (float): Real-space Gaussian width in A.

    Returns:
        torch.Tensor: Same shape as ``k2``.
    """
    return torch.exp(-2.0 * math.pi**2 * sigma_A**2 * k2)


def kernel(
    model: str,
    element: str,
    k2: torch.Tensor,
    *,
    sigma_A: float,
    b_factor_A2: float = 0.0,
) -> torch.Tensor:
    """Radial Fourier kernel of the density model.

    ``C f_e(s) exp(-2 pi^2 sigma_A^2 k2) exp(-b_factor_A2 s^2)`` with
    ``s = |k| / 2``, in volts times A^3 per atom.

    Args:
        model (str): ``"scattering"``, the only model.
        element (str): Element symbol, a key of :data:`PENG_1996`.
        k2 (torch.Tensor): ``|k|^2`` in 1/A^2, as
            :func:`k2_grid` returns it.
        sigma_A (float): Real-space width of the resolution anchor, in A.
        b_factor_A2 (float): Extra Debye-Waller damping on top of the
            anchor, in A^2.

    Returns:
        torch.Tensor: Same shape as ``k2``.

    Raises:
        ValueError: If ``model`` is not ``"scattering"``.
        KeyError: If ``model`` is ``"scattering"`` and ``element`` has no
            tabulated Peng coefficients.
    """
    if model != "scattering":
        raise ValueError(f"unknown density model: {model!r}")
    s = torch.sqrt(k2) / 2.0
    return (
        C_SCATTERING_V_A2
        * f_e(element, s)
        * gaussian(k2, sigma_A)
        * torch.exp(-b_factor_A2 * s * s)
    )


def _fold_axis(spectrum: torch.Tensor, axis: int, m: int) -> torch.Tensor:
    """Crop one axis of a natural-order spectrum down to ``m`` bins.

    Copies the low positive and negative frequencies and,
    for an even ``m``, folds the discarded companion of the shared
    Nyquist bin into the kept one by summation,
    the downsampling rule of ``scipy.signal.resample``.
    A plain central crop (fftshift, slice, ifftshift) leaves that
    one bin non-real, which surfaces as a whole-box checkerboard
    after the inverse transform.
    Only called for ``m`` strictly less than the current axis size.
    """
    m2 = m // 2 + 1
    out_shape = list(spectrum.shape)
    out_shape[axis] = m
    out = torch.zeros(out_shape, dtype=spectrum.dtype, device=spectrum.device)

    def _sl(a: int, b: int | None) -> tuple[slice, ...]:
        """Index tuple selecting ``a:b`` along ``axis``."""
        idx = [slice(None)] * spectrum.ndim
        idx[axis] = slice(a, b)
        return tuple(idx)

    out[_sl(0, m2)] = spectrum[_sl(0, m2)]
    if m2 < m:
        out[_sl(m2 - m, None)] = spectrum[_sl(m2 - m, None)]
    if m % 2 == 0:
        idx = [slice(None)] * spectrum.ndim
        idx[axis] = -(m // 2)
        idx = tuple(idx)
        out[idx] += spectrum[idx]
    return out


def fourier_crop(
    spectrum: torch.Tensor,
    fine_shape: Sequence[int],
    coarse_shape: Sequence[int],
) -> torch.Tensor:
    """Crop an ``rfftn`` spectrum from a fine grid to a coarse grid.

    Band-limited resampling done directly in the half-spectrum layout:
    the coarse voxel ``i`` is the fine voxel ``i * factor``. Where a
    coarse size is even, the two fine bins that fall on its Nyquist bin
    are summed (:func:`_fold_axis` on the full axes), the downsampling
    rule of ``scipy.signal.resample``. The result is scaled by
    ``prod(coarse_shape) / prod(fine_shape)`` so the mean of the real
    field is preserved.

    Args:
        spectrum (torch.Tensor): ``torch.fft.rfftn`` of a real grid
            of ``fine_shape``.
        fine_shape (Sequence[int]): Shape of the real fine grid.
        coarse_shape (Sequence[int]): Shape of the real coarse
            grid; every axis divides the matching fine axis by the same
            integer factor.

    Returns:
        torch.Tensor: The ``rfftn`` layout of ``coarse_shape``;
        ``spectrum`` itself when the shapes are equal.

    Raises:
        ValueError: If either shape does not have 3 axes, a coarse size
            is not positive or does not divide its fine size, the axes
            do not share one factor, or ``spectrum`` does not have the
            ``rfftn`` layout of ``fine_shape``.
    """
    fine_shape = tuple(int(n) for n in fine_shape)
    coarse_shape = tuple(int(m) for m in coarse_shape)
    if len(fine_shape) != 3 or len(coarse_shape) != 3:
        raise ValueError("fine_shape and coarse_shape must have 3 axes")
    if any(m <= 0 for m in coarse_shape) or any(
        n % m for n, m in zip(fine_shape, coarse_shape)
    ):
        raise ValueError(
            f"fine_shape {fine_shape} is not an integer multiple of "
            f"coarse_shape {coarse_shape}"
        )
    factors = {n // m for n, m in zip(fine_shape, coarse_shape)}
    if len(factors) != 1:
        raise ValueError(
            f"fine_shape {fine_shape} over coarse_shape {coarse_shape} "
            "must use the same multiple on every axis"
        )
    expected = fine_shape[:2] + (fine_shape[2] // 2 + 1,)
    if tuple(spectrum.shape) != expected:
        raise ValueError(
            f"spectrum shape {tuple(spectrum.shape)} does not match the "
            f"rfftn layout {expected} of fine_shape {fine_shape}"
        )
    if fine_shape == coarse_shape:
        return spectrum
    out = spectrum
    for axis in (0, 1):
        if coarse_shape[axis] != fine_shape[axis]:
            out = _fold_axis(out, axis, coarse_shape[axis])
    m = coarse_shape[2]
    # The last (half) axis keeps its first ``m // 2 + 1`` bins; for
    # an even coarse size ``m`` the kept Nyquist bin becomes
    # ``fine[kx, ky, m/2] + conj(fine[-kx, -ky, m/2])``, with the
    # index negation taken modulo the cropped full-axis sizes.
    half = out[..., : m // 2 + 1]
    if m % 2 == 0:
        nyq = out[..., m // 2]
        neg = torch.roll(torch.flip(nyq, (0, 1)), shifts=(1, 1), dims=(0, 1))
        half = half.clone()
        half[..., m // 2] = nyq + torch.conj(neg)
    scale = math.prod(coarse_shape) / math.prod(fine_shape)
    return half * scale


def taper(k2: torch.Tensor, v_size: float, start: float) -> torch.Tensor:
    """Raised-cosine taper on ``|k|`` reaching zero at the Nyquist.

    With ``k_nyq = 1 / (2 v_size)`` and
    ``t = clamp((|k| / k_nyq - start) / (1 - start), 0, 1)``
    the value is ``0.5 (1 + cos(pi t))``: one up to ``start * k_nyq``,
    zero from ``k_nyq`` on. ``start == 1`` disables the taper: the
    result is one everywhere, beyond ``k_nyq`` too.

    Args:
        k2 (torch.Tensor): ``|k|^2`` in 1/A^2, as
            :func:`k2_grid` returns it.
        v_size (float): Voxel size, in A, of the grid whose Nyquist the
            taper ends at (the coarse one of a supersampled render,
            ``k2`` being the fine grid's).
        start (float): Fraction of the Nyquist where the roll-off
            begins, in ``(0, 1]``.

    Returns:
        torch.Tensor: Same shape and dtype as ``k2``.

    Raises:
        ValueError: If ``start`` is not in ``(0, 1]``.
    """
    if not 0.0 < start <= 1.0:
        raise ValueError(f"taper start must be in (0, 1], got {start}")
    if start == 1.0:
        return torch.ones_like(k2)
    k_nyq = 1.0 / (2.0 * v_size)
    t = (torch.sqrt(k2) / k_nyq - start) / (1.0 - start)
    t = torch.clamp(t, 0.0, 1.0)
    return 0.5 * (1.0 + torch.cos(math.pi * t))
