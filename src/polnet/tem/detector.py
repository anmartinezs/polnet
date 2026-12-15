"""Tilt scheme, Gaussian detector noise and tilt-series misalignment.

* :func:`build_tilt_scheme` turns a tilt range and step into the
  sorted angle array and the acquisition-order index array
  (``dose_symmetric``, ``unidirectional`` or ``bidirectional``).
* :func:`resolve_snr` and :func:`gaussian_noise` are the
  ``gaussian`` noise mode: a fixed or drawn variance-ratio SNR and
  zero-mean Gaussian noise with no rescaling of the clean image.
* :func:`misalign` applies a random, tilt-dependent in-plane shift
  to every view.

Every random draw comes from the ``numpy.random.Generator`` passed
by the caller.
"""

import numpy as np
from scipy.ndimage import shift as sp_shift

_SCHEMES = ("unidirectional", "dose_symmetric", "bidirectional")


def build_tilt_scheme(
    tilt_min: float,
    tilt_max: float,
    tilt_step: float,
    scheme: str = "dose_symmetric",
) -> tuple[np.ndarray, np.ndarray]:
    """Build the sorted tilt angles and their acquisition order.

    Args:
        tilt_min (float): Lower bound of the angular range in degrees,
            the first angle of the grid.
        tilt_max (float): Upper bound of the angular range in degrees
            (equal to ``tilt_min`` for a single view).
        tilt_step (float): Angular step in degrees; must be positive.
        scheme (str): The scheme, matched lower-cased and with ``-`` read
            as ``_``. ``"dose_symmetric"`` (default) is acquired as
            ``0, +step, -step, +2*step, -2*step, ...``; it assumes,
            without checking, that 0 is one of the grid angles and that
            the grid has no more angles above 0 than below it.
            ``"unidirectional"`` is acquired from ``tilt_min`` to
            ``tilt_max``. ``"bidirectional"`` is acquired from the grid
            angle nearest zero (the non-negative one on a tie) down to
            ``tilt_min``, then from just above the start up to the
            last grid angle.

    Returns:
        tuple[np.ndarray, np.ndarray]: ``sorted_angles``, float64, the
        grid ``tilt_min + i * tilt_step`` up to its last angle below
        ``tilt_max + tilt_step / 2`` (the single angle ``[tilt_min]``
        when the bounds are equal); and ``acq_order``, int, indices into
        ``sorted_angles`` giving the acquisition order.

    Raises:
        ValueError: If ``tilt_step`` is not positive, if
            ``tilt_min > tilt_max``, or if ``scheme`` is unknown.
    """
    if tilt_step <= 0:
        raise ValueError("tilt_step must be positive")
    if tilt_min > tilt_max:
        raise ValueError("tilt_min must not exceed tilt_max")

    scheme = scheme.lower().replace("-", "_")
    if scheme not in _SCHEMES:
        raise ValueError(
            f"Unknown tilt scheme '{scheme}'; choose 'unidirectional', "
            "'dose_symmetric' or 'bidirectional'"
        )

    if tilt_min == tilt_max:
        # One view: the dose_symmetric branch assumes zero is on the
        # grid, so a single (possibly non-zero) angle skips all three.
        return (
            np.array([tilt_min], dtype=np.float64),
            np.array([0], dtype=int),
        )

    sorted_angles = np.arange(
        tilt_min, tilt_max + tilt_step * 0.5, tilt_step, dtype=np.float64
    )

    if scheme == "unidirectional":
        acq_order = np.arange(len(sorted_angles), dtype=int)

    elif scheme == "dose_symmetric":

        def _idx(angle: float) -> int:
            """Index of ``angle`` in ``sorted_angles``.

            ``sorted_angles[i] == tilt_min + i * tilt_step``, so the
            index is ``round((angle - tilt_min) / tilt_step)``.
            """
            return int(
                round((float(angle) - float(tilt_min)) / float(tilt_step))
            )

        positives = np.arange(
            0, tilt_max + tilt_step * 0.5, tilt_step, dtype=np.float64
        )
        negatives = np.arange(
            -tilt_step,
            tilt_min - tilt_step * 0.5,
            -tilt_step,
            dtype=np.float64,
        )

        acq_indices: list[int] = []
        pos_iter = iter(positives)
        neg_iter = iter(negatives)
        acq_indices.append(_idx(next(pos_iter)))  # start at 0 degrees
        for p, n in zip(pos_iter, neg_iter):
            acq_indices.append(_idx(p))
            acq_indices.append(_idx(n))
        for p in pos_iter:
            acq_indices.append(_idx(p))
        for n in neg_iter:
            acq_indices.append(_idx(n))
        acq_order = np.array(acq_indices, dtype=int)

    elif scheme == "bidirectional":
        # Start at the grid angle nearest zero (the non-negative one
        # on a tie), then the negative branch, then the positive one.
        n_angles = len(sorted_angles)
        start = int(np.floor(-float(tilt_min) / float(tilt_step) + 0.5 + 1e-9))
        start = min(max(start, 0), n_angles - 1)

        acq_indices = [start]
        acq_indices.extend(range(start - 1, -1, -1))
        acq_indices.extend(range(start + 1, n_angles))
        acq_order = np.array(acq_indices, dtype=int)

    else:
        raise ValueError(
            f"Unknown tilt scheme '{scheme}'; choose 'unidirectional', "
            "'dose_symmetric' or 'bidirectional'"
        )

    return sorted_angles, acq_order


def resolve_snr(
    detector_snr: float | list[float] | tuple[float, ...],
    rng: np.random.Generator,
) -> float:
    """Resolve a scalar-or-range ``.tem`` value such as ``DETECTOR_SNR``.

    Args:
        detector_snr (float | list[float] | tuple[float, ...]): The value
            from the ``.tem`` file. A scalar is returned as a float. Of a
            list or tuple with two or more elements, the first two are a
            range ``[lo, hi]`` from which a value is drawn uniformly and
            rounded to 2 decimals; one with a single element gives that
            element and does not touch ``rng``.
        rng (np.random.Generator): Seeded generator; a range takes one
            uniform draw from it.

    Returns:
        float: The resolved value; for ``DETECTOR_SNR``, the target SNR
        of the ``gaussian`` mode, a variance ratio.
    """
    if isinstance(detector_snr, (list, tuple)) and len(detector_snr) >= 2:
        lo, hi = float(detector_snr[0]), float(detector_snr[1])
        return round(lo + (hi - lo) * rng.uniform(), 2)
    if isinstance(detector_snr, (list, tuple)):
        return float(detector_snr[0])
    return float(detector_snr)


def gaussian_noise(
    image: np.ndarray, snr: float, rng: np.random.Generator
) -> np.ndarray:
    """Add zero-mean Gaussian noise at a variance-ratio SNR.

    The clean image is not rescaled and no mean pedestal is added. The
    noise has standard deviation ``std(image) / sqrt(snr)``.

    Args:
        image (np.ndarray): The clean (CTF-filtered) image.
        snr (float): Target variance ratio, ``var(image) / var(noise)``.
        rng (np.random.Generator): Seeded generator.

    Returns:
        np.ndarray: ``image`` plus noise, float32, a new array.
    """
    sigma = np.std(image) / np.sqrt(snr)
    noisy = image + rng.normal(0, sigma, image.shape)
    return noisy.astype(np.float32)


def misalign(
    stack: np.ndarray,
    angles_deg: np.ndarray,
    mn: float,
    mx: float,
    n_sigma_divider: float,
    rng: np.random.Generator,
) -> np.ndarray:
    """Apply a random, angle-dependent in-plane shift to every tilt.

    The shift magnitude of a view at angle ``a`` is
    ``mn + (mx - mn) * sin|a| / sin(max|a|)`` plus Gaussian noise of
    standard deviation ``mx / n_sigma_divider``, clipped from below
    at ``mn``; its direction is uniform in ``[0, 2*pi)``. All
    shift-magnitude noise is drawn before any direction. The views are
    shifted with cubic-spline interpolation, their edge values extended.

    Args:
        stack (np.ndarray): ``(n_tilts, ny, nx)`` tilt series.
        angles_deg (np.ndarray): Tilt angle of each image in degrees,
            same order as ``stack``'s first axis.
        mn (float): Minimum shift magnitude in pixels.
        mx (float): Maximum base shift magnitude in pixels (at the
            largest tilt angle), before noise; ``0`` turns the
            misalignment off.
        n_sigma_divider (float): Divisor of ``mx`` giving the standard
            deviation of the shift-magnitude noise.
        rng (np.random.Generator): Seeded generator.

    Returns:
        np.ndarray: The shifted stack, same shape and dtype as ``stack``;
        a new array, ``stack`` is not modified. When ``mx == 0`` it is
        ``stack`` itself, not a copy.

    Raises:
        ValueError: If ``mx < mn`` and ``mx != 0``.
    """
    if mx == 0:
        return stack
    if mx < mn:
        raise ValueError("mx must be >= mn.")

    angs = np.abs(np.radians(np.asarray(angles_deg, dtype=np.float64)))
    n_angs = len(angs)

    # A set of views all at zero tilt (a single zero-tilt view) has no
    # tilt-driven drift: the ratio would be 0/0, so it is taken as 0.
    sin_max = np.sin(angs.max())
    ratio = np.sin(angs) / sin_max if sin_max > 0 else np.zeros(n_angs)

    shifts = (
        mn + (mx - mn) * ratio + rng.normal(0, mx / n_sigma_divider, n_angs)
    )
    shifts = np.clip(shifts, a_min=mn, a_max=None)
    thetas = rng.uniform(0, 2 * np.pi, n_angs)

    out = np.empty_like(stack)
    for i, (shift_mag, theta) in enumerate(zip(shifts, thetas)):
        # stack[i] is (ny, nx); dy runs along axis 0, dx along axis 1.
        dy = shift_mag * np.sin(theta)
        dx = shift_mag * np.cos(theta)
        out[i] = sp_shift(
            stack[i],
            (dy, dx),
            output=None,
            order=3,
            mode="nearest",
            prefilter=True,
        )

    return out
