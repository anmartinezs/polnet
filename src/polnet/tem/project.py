"""Torch forward projector of the TEM stage.

:func:`project` rotates a volume about the ``y`` axis (the tilt
axis) and sums it along the beam to produce a tilt series. Every
``y`` slice is an independent ``(nz, nx)`` image, projected with an
exact Fourier-slice sum:
``P(k) = sum_z F_z(k cos t) exp(-2 pi i k z sin t)``, with ``F_z``
the spectrum of the row at height ``z``, evaluated at the scaled
frequencies by a chirp-z transform (Bluestein; ``_czt_plan``,
``_czt_rows``); the projection is the inverse FFT of ``P``. No
spatial interpolation kernel is involved, so the views carry no
blur along ``x``.

Geometry: a point at centred ``(x0, z0)`` lands on the detector at
``u = x0 * cos(t) + z0 * sin(t)``; the sign of ``t`` is that of
IMOD's ``xyzproj -ax Y``
(``tests/unit/test_tem_project.py::test_matches_xyzproj``).
"""

import math
from collections.abc import Sequence
from typing import Any

import numpy as np
import torch


def _czt_plan(
    nx: int, m_out: int, ratio: complex, device: str | torch.device
) -> dict[str, Any]:
    """Build the Bluestein buffers of a chirp-z transform.

    The transform is ``F[m] = sum_n f[n] ratio**(n * m)`` for
    ``n = 0 .. nx - 1`` and ``m = 0 .. m_out - 1``, with ``ratio``
    of unit modulus. With ``w = ratio`` and
    ``n * m = (n**2 + m**2 - (m - n)**2) / 2`` it becomes
    ``F[m] = w**(m**2 / 2) * (y * v)[m]``, where
    ``y[n] = f[n] * w**(n**2 / 2)`` and ``v[d] = w**(-d**2 / 2)``
    for ``d = -(nx - 1) .. m_out - 1``.

    The chirp phases are ``phi * n**2 / 2`` with ``phi`` the
    argument of ``ratio``; they are built in float64 and cast to
    complex64 with no modular reduction, which is accurate for the
    few thousand samples used here.

    Args:
        nx (int): Number of input samples.
        m_out (int): Number of output frequencies.
        ratio (complex): Unit-modulus Python complex, e.g.
            ``exp(-2j * pi * cos_t / W)``.
        device (str | torch.device): Torch device that will hold the
            buffers.

    Returns:
        dict[str, Any]: ``chirp_in`` ``(nx,)``, ``fft_v`` ``(L,)``,
        ``chirp_out`` ``(m_out,)`` (complex64 on ``device``) and the
        ints ``L``, ``nx``, ``m_out``. ``v`` is zero-padded to
        ``L = next_pow2(nx + m_out - 1)`` with ``v[d]`` stored at
        index ``d + nx - 1``, so the circular convolution output for
        ``F[m]`` sits at index ``m + nx - 1`` (offset ``nx - 1``).
    """
    phi = math.atan2(complex(ratio).imag, complex(ratio).real)
    n_len = _next_pow2(nx + m_out - 1)
    dev = torch.device(device)

    def chirp(idx: torch.Tensor, sign: float) -> torch.Tensor:
        """Unit-modulus chirp ``exp(i * sign * phi * idx**2 / 2)``."""
        angle = sign * phi * idx * idx / 2.0
        return torch.polar(torch.ones_like(angle), angle)

    n_in = torch.arange(nx, dtype=torch.float64)
    m_idx = torch.arange(m_out, dtype=torch.float64)
    d_idx = torch.arange(-(nx - 1), m_out, dtype=torch.float64)
    v = torch.zeros(n_len, dtype=torch.complex128)
    v[: nx + m_out - 1] = chirp(d_idx, -1.0)
    return {
        "chirp_in": chirp(n_in, 1.0).to(torch.complex64).to(dev),
        "fft_v": torch.fft.fft(v).to(torch.complex64).to(dev),
        "chirp_out": chirp(m_idx, 1.0).to(torch.complex64).to(dev),
        "L": n_len,
        "nx": nx,
        "m_out": m_out,
    }


def _czt_rows(rows: torch.Tensor, plan: dict) -> torch.Tensor:
    """Chirp-z transform of the last axis of real rows.

    Args:
        rows (torch.Tensor): Real ``(chunk, nz, nx)`` tensor on the
            plan's device.
        plan (dict): Buffers from :func:`_czt_plan`.

    Returns:
        torch.Tensor: Complex64 ``(chunk, nz, m_out)`` tensor with
        ``F[m] = sum_n rows[..., n] * ratio**(n * m)`` along the
        last axis.
    """
    y = rows.to(torch.complex64) * plan["chirp_in"]
    conv = torch.fft.ifft(
        torch.fft.fft(y, n=plan["L"], dim=-1) * plan["fft_v"], dim=-1
    )
    start = plan["nx"] - 1
    return conv[..., start : start + plan["m_out"]] * plan["chirp_out"]


def _next_pow2(n: int) -> int:
    """Smallest power of two that is at least ``n``."""
    return 1 << max(int(n) - 1, 0).bit_length()


def project(
    volume: np.ndarray,
    angles_deg: Sequence[float],
    v_size: float,
    device: str = "cpu",
    budget_gb: float = 4.0,
) -> np.ndarray:
    """Forward-project a density volume onto a tilt series.

    The volume is rotated about the ``y`` axis (the tilt axis) by each
    angle in turn and summed along the beam, which runs along ``z`` in
    the box's own frame, with the Fourier-slice sum of the module
    docstring. A point at ``(x0, z0)`` from the box centre
    ``((nx - 1) / 2, (nz - 1) / 2)`` lands on column
    ``(nx - 1) / 2 + x0 cos t + z0 sin t``, half a column higher when
    ``nx`` is odd. The sign of ``t`` is that of IMOD's
    ``xyzproj -ax Y``: ``tests/unit/test_tem_project.py`` checks it
    with a point source and with a Pearson correlation against
    ``xyzproj`` output at several tilt angles. Rays outside the box
    see zeros.

    Args:
        volume (np.ndarray): ``(nx, ny, nz)`` array, xyz convention, as
            returned by :func:`polnet.utils.lio.load_mrc`; it is
            projected as float32.
        angles_deg (Sequence[float]): Tilt angles in degrees.
        v_size (float): Isotropic voxel size in A; the summed ray is
            multiplied by this to turn a voxel count into a length.
        device (str): Torch device the transforms run on.
        budget_gb (float): Memory budget, in GiB, for the Bluestein
            buffers of one chunk of ``y`` rows held on ``device``; a
            chunk holds at least one row.

    Returns:
        np.ndarray: ``(n_tilts, ny, nx)`` float32 tilt series.
    """
    nx, ny, nz = volume.shape
    device = torch.device(device)
    angles = [float(a) for a in angles_deg]

    # (ny, nz, nx): a batch of ny images, each (nz, nx).
    batch = torch.from_numpy(volume).permute(1, 2, 0).contiguous()

    t_max = math.radians(max((abs(a) for a in angles), default=0.0))
    # The row length W is a power of two sized from the largest
    # |angle| of the call, so that the stretched and shifted rows
    # do not wrap; the same W serves every angle.
    w_len = _next_pow2(
        max(
            nx,
            math.ceil(nx / math.cos(t_max) + nz * abs(math.sin(t_max))),
        )
    )
    m_out = w_len // 2 + 1
    lo = (w_len - nx) // 2

    z_idx = torch.arange(nz, dtype=torch.float64) - (nz - 1) / 2.0
    k_idx = torch.arange(m_out, dtype=torch.float64) / w_len

    stack = np.empty((len(angles), ny, nx), dtype=np.float32)
    for a_idx, angle_deg in enumerate(angles):
        theta = math.radians(angle_deg)
        cos_t = math.cos(theta)
        sin_t = math.sin(theta)

        plan = _czt_plan(
            nx,
            m_out,
            complex(
                math.cos(2 * math.pi * cos_t / w_len),
                -math.sin(2 * math.pi * cos_t / w_len),
            ),
            device,
        )
        ramp = torch.exp(
            -2j * math.pi * k_idx[None, :] * (z_idx[:, None] * sin_t)
        )
        ramp = ramp.to(device=device, dtype=torch.complex64)
        centre = torch.exp(
            2j * math.pi * k_idx * (cos_t * (nx - 1) / 2.0)
            - 2j * math.pi * k_idx * ((w_len - 1) / 2.0)
        )
        centre = centre.to(device=device, dtype=torch.complex64)

        # Budget estimate: three complex64 (nz, L) buffers per y row.
        row_bytes = nz * plan["L"] * 8 * 3
        chunk_rows = max(1, int(budget_gb * 2**30 // row_bytes))
        for start in range(0, ny, chunk_rows):
            stop = min(start + chunk_rows, ny)
            rows = batch[start:stop].to(device=device, dtype=torch.float32)
            spec = _czt_rows(rows, plan)
            del rows
            # Fourier-slice sum: the spectrum of each z row, evaluated
            # at the frequencies scaled by cos t, is multiplied by the
            # phase ramp exp(-2 pi i k z sin t) and summed over z; the
            # inverse FFT of the sum is the projected row.
            spec = (spec * ramp).sum(dim=1) * centre
            line = torch.fft.irfft(spec, n=w_len, dim=-1)
            # nx of the W columns are kept, from (W - nx) // 2.
            out = line[:, lo : lo + nx] * v_size
            stack[a_idx, start:stop] = out.cpu().numpy()

    return stack
