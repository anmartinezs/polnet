"""Per-microtubule sampling of lattice, curl, bend, jitter and holes.

Contains :class:`MTSamplingSpec`, the ``(lo, hi)`` ranges declared in a
``.flms`` configuration, and :func:`sample_mt_build`, which draws one
concrete build for a microtubule (MT) placement attempt in
:class:`~polnet.sample.filaments.mt.network.NetMT`. The helical start
number and the supertwist are derived from the drawn protofilament
count by :func:`start_for` and :func:`supertwist_for`.
"""

import math
import random
from dataclasses import dataclass

import numpy as np

from .defects import HoleSpec, hole_mask
from .disorder import Jitter
from .lattice import MTBend, MTLatticeParams, PFCurl

MIN_N_PF = 11
MAX_N_PF = 16


def start_for(n_pf: int) -> int:
    """Helical start number for ``n_pf`` protofilaments.

    The start number is the one with the smallest lattice mismatch,
    below half a subunit (Chrétien and Wade 1991): 3 up to and
    including 15 PFs, 4 above. For 15 PFs the mismatch is 0.46
    subunits with 3 starts and 0.54 with 4.

    Args:
        n_pf (int): Number of protofilaments.

    Returns:
        int: 3 if ``n_pf <= 15``, else 4.
    """
    return 3 if n_pf <= 15 else 4


def supertwist_for(
    n_pf: int, start: int, mon_len: float, mon_width: float
) -> tuple[int, float]:
    """Lattice-closure supertwist for an ``n_pf``/``start`` lattice.

    Implements the closure rule of Chrétien and Wade 1991. The lateral
    stagger that the B-lattice contact prefers is that of the canonical
    13_3 lattice, ``3 * mon_len / 13``. Closing an ``n_pf``-PF,
    ``start``-start lattice demands ``start * mon_len / n_pf`` instead,
    and the protofilaments skew to absorb the difference::

        delta = start * mon_len / n_pf - 3 * mon_len / 13
        tan(theta) = delta / mon_width
        r = mon_width / (2 * sin(pi / n_pf))
        pitch = 2 * pi * r / abs(tan(theta))

    ``st_hand`` is the sign of ``delta``; negative is left-handed, as
    in :attr:`MTLatticeParams.st_hand`. ``delta == 0`` (13_3) gives
    ``(0, inf)``, the marker for no supertwist.

    Args:
        n_pf (int): Number of protofilaments.
        start (int): Helical start number, from :func:`start_for`.
        mon_len (float): Monomer longitudinal length in A.
        mon_width (float): Monomer lateral width in A.

    Returns:
        tuple[int, float]: ``(st_hand, st_pitch)``, with ``st_hand`` in
        ``{-1, 0, 1}`` and ``st_pitch`` in A (``inf`` when ``st_hand``
        is 0).
    """
    delta = start * mon_len / n_pf - 3.0 * mon_len / 13.0
    if abs(delta) < 1e-9 * mon_len:
        return 0, float("inf")
    tan_theta = delta / mon_width
    r = mon_width / (2.0 * math.sin(math.pi / n_pf))
    pitch = 2.0 * math.pi * r / abs(tan_theta)
    st_hand = 1 if delta > 0 else -1
    return st_hand, pitch


def _as_int_range(
    value: float | list[float] | tuple[float, ...], name: str
) -> tuple[int, int]:
    """Coerce a scalar or ``(lo, hi)`` to an int pair with lo <= hi."""
    if isinstance(value, (list, tuple)):
        if len(value) != 2:
            raise ValueError(f"{name} must be a scalar or a (lo, hi) pair.")
        lo, hi = int(value[0]), int(value[1])
    else:
        lo = hi = int(value)
    if lo > hi:
        raise ValueError(f"{name} range must satisfy lo <= hi.")
    return (lo, hi)


def _as_float_range(
    value: float | list[float] | tuple[float, ...],
    name: str,
    lo_bound: float | None = None,
    hi_bound: float | None = None,
) -> tuple[float, float]:
    """Coerce a scalar or ``(lo, hi)`` to a float tuple with lo <= hi."""
    if isinstance(value, (list, tuple)):
        if len(value) != 2:
            raise ValueError(f"{name} must be a scalar or a (lo, hi) pair.")
        lo, hi = float(value[0]), float(value[1])
    else:
        lo = hi = float(value)
    if lo > hi:
        raise ValueError(f"{name} range must satisfy lo <= hi.")
    if lo_bound is not None and lo < lo_bound:
        raise ValueError(f"{name} lo must be >= {lo_bound}.")
    if hi_bound is not None and hi > hi_bound:
        raise ValueError(f"{name} hi must be <= {hi_bound}.")
    return (lo, hi)


@dataclass(frozen=True)
class MTSamplingSpec:
    """Per-MT sampling ranges consumed by :func:`sample_mt_build`.

    Every range is a ``(lo, hi)`` pair drawn uniformly; ``(x, x)`` is
    deterministic. Attribute names match the ``.flms`` keys,
    lowercased.

    Attributes:
        n_pf (tuple[int, int]): Range for the protofilament count; every value
            in ``[MIN_N_PF, MAX_N_PF]``, that is ``[11, 16]``.
        n_dimers (tuple[int, int]): Range for the nominal number of dimers per
            PF, the longest a PF can have, counted from the minus end
            (``s = 0``). ``end_spread`` may shorten each PF at its plus end.
        mon_len (float): Monomer longitudinal length in A.
        mon_width (float): Monomer lateral width in A.
        curl_prob (float): Probability, in ``[0, 1]``, that the MT curls.
        curl_fraction (tuple[float, float]): Range for the fraction of each
            PF's arc that is curled, so ``onset_arc = (1 - f) * total_arc``.
        curl_kappa (tuple[float, float]): Range for :attr:`PFCurl.kappa_max`,
            in 1/A.
        curl_ramp_frac (tuple[float, float]): Range for the ramp length as a
            fraction of the curled segment.
        bend_prob (float): Probability, in ``[0, 1]``, that the MT has a
            whole-lattice planar bend. Independent of ``curl_prob``.
        bend_kappa (tuple[float, float]): Range for :attr:`MTBend.kappa_max`,
            in 1/A. No upper bound is enforced.
        bend_onset_frac (tuple[float, float]): Range for the fraction of the
            nominal arc, the drawn ``n_dimers`` times the dimer step, at which
            the curvature starts to ramp up. ``(0, 0)`` bends from the base.
        bend_ramp_frac (tuple[float, float]): Range for the fraction of the
            nominal arc over which kappa ramps from 0 to its maximum.
            ``(1, 1)`` is a ramp along the full length.
        jitter_trans (tuple[float, float]): Range for the standard deviation of
            the per-dimer translation jitter, in A. One value is drawn
            per MT; ``(0, 0)`` disables it.
        jitter_rot (tuple[float, float]): Range for the standard deviation of
            the per-dimer rotation jitter, in degrees. One value is drawn per
            MT; ``(0, 0)`` disables it.
        end_spread (tuple[int, int]): Range for the plus-end raggedness, in
            dimers. One ``spread`` is drawn per MT and each PF then loses
            ``randint(0, spread)`` dimers at its plus end (high arc length,
            local ``+z``), keeping at least one. The minus end stays flush.
            ``(0, 0)`` disables it.
        hole_rate (float): Expected number of interior holes per micron of
            axial length, the mean of a Poisson count. ``0.0`` disables holes.
        hole_size (tuple[tuple[int, int], tuple[int, int]]):
            ``(n_pf_range, n_dimer_range)``, each an inclusive ``(lo, hi)``
            pair of ints with ``1 <= lo <= hi``: the width in PFs and the
            height in dimers of a hole. See
            :func:`~polnet.sample.filaments.mt.defects.hole_mask`.

    Raises:
        ValueError: On construction, if a range is not ordered or
            lies outside the bounds listed above, if ``mon_len`` or
            ``mon_width`` is not positive, or if a probability lies
            outside ``[0, 1]``.
    """

    n_pf: tuple[int, int] = (14, 14)
    n_dimers: tuple[int, int] = (15, 15)
    mon_len: float = 40.0
    mon_width: float = 50.0
    curl_prob: float = 0.0
    curl_fraction: tuple[float, float] = (0.0, 0.0)
    curl_kappa: tuple[float, float] = (0.0, 0.0)
    curl_ramp_frac: tuple[float, float] = (0.5, 0.5)
    bend_prob: float = 0.0
    bend_kappa: tuple[float, float] = (0.0, 0.0)
    bend_onset_frac: tuple[float, float] = (0.0, 0.0)
    bend_ramp_frac: tuple[float, float] = (1.0, 1.0)
    jitter_trans: tuple[float, float] = (0.0, 0.0)
    jitter_rot: tuple[float, float] = (0.0, 0.0)
    end_spread: tuple[int, int] = (0, 0)
    hole_rate: float = 0.0
    hole_size: tuple[tuple[int, int], tuple[int, int]] = ((1, 1), (1, 1))

    def __post_init__(self) -> None:
        if not (MIN_N_PF <= self.n_pf[0] <= self.n_pf[1] <= MAX_N_PF):
            raise ValueError(
                f"n_pf range must lie in [{MIN_N_PF}, {MAX_N_PF}] "
                "with lo <= hi."
            )
        if self.n_dimers[0] < 1 or self.n_dimers[1] < self.n_dimers[0]:
            raise ValueError("n_dimers range must satisfy 1 <= lo <= hi.")
        if self.mon_len <= 0 or self.mon_width <= 0:
            raise ValueError("mon_len and mon_width must be > 0.")
        if not 0.0 <= self.curl_prob <= 1.0:
            raise ValueError("curl_prob must be in [0, 1].")
        for name, rng in (
            ("curl_fraction", self.curl_fraction),
            ("curl_ramp_frac", self.curl_ramp_frac),
        ):
            if not (0.0 <= rng[0] <= rng[1] <= 1.0):
                raise ValueError(f"{name} must lie in [0, 1] with lo <= hi.")
        if self.curl_kappa[0] < 0 or self.curl_kappa[1] < self.curl_kappa[0]:
            raise ValueError("curl_kappa range must satisfy 0 <= lo <= hi.")
        if not 0.0 <= self.bend_prob <= 1.0:
            raise ValueError("bend_prob must be in [0, 1].")
        if self.bend_kappa[0] < 0 or self.bend_kappa[1] < self.bend_kappa[0]:
            raise ValueError("bend_kappa range must satisfy 0 <= lo <= hi.")
        for name, rng in (
            ("bend_onset_frac", self.bend_onset_frac),
            ("bend_ramp_frac", self.bend_ramp_frac),
        ):
            if not (0.0 <= rng[0] <= rng[1] <= 1.0):
                raise ValueError(f"{name} must lie in [0, 1] with lo <= hi.")
        if (
            self.jitter_trans[0] < 0
            or self.jitter_trans[1] < self.jitter_trans[0]
        ):
            raise ValueError("jitter_trans range must satisfy 0 <= lo <= hi.")
        if self.jitter_rot[0] < 0 or self.jitter_rot[1] < self.jitter_rot[0]:
            raise ValueError("jitter_rot range must satisfy 0 <= lo <= hi.")
        if self.end_spread[0] < 0 or self.end_spread[1] < self.end_spread[0]:
            raise ValueError("end_spread range must satisfy 0 <= lo <= hi.")
        if self.hole_rate < 0.0:
            raise ValueError("hole_rate must be >= 0.")
        n_pf_rng, n_dimer_rng = self.hole_size
        for name, rng in (
            ("hole_size n_pf_range", n_pf_rng),
            ("hole_size n_dimer_range", n_dimer_rng),
        ):
            if rng[0] < 1 or rng[1] < rng[0]:
                raise ValueError(f"{name} must satisfy 1 <= lo <= hi.")


def sample_mt_build(
    spec: MTSamplingSpec,
) -> tuple[
    MTLatticeParams,
    np.ndarray,
    list[PFCurl] | None,
    MTBend | None,
    Jitter,
    np.ndarray,
]:
    """Draw the lattice, curl, bend, jitter and site mask of one MT.

    Called once per placement attempt in
    :meth:`~polnet.sample.filaments.mt.network.NetMT.build_network`.
    The draws follow a fixed order, so a seed reproduces them: PF
    count and nominal PF length, plus-end shortfalls, curl, bend,
    jitter and holes. The jitter standard deviations are always
    drawn, so the MT always gets a :class:`Jitter`, inactive if the
    ranges are degenerate at zero. The holes are drawn by
    :func:`~polnet.sample.filaments.mt.defects.hole_mask` from the
    global ``numpy.random`` stream.

    Args:
        spec (MTSamplingSpec): Sampling ranges.

    Returns:
        tuple[MTLatticeParams, np.ndarray, list[PFCurl] | None, MTBend | None,
        Jitter, np.ndarray]: Six items, in this order: ``lattice_params``,
        ``n_dimers_per_pf``, ``curl_per_pf``, ``bend``, ``jitter`` and
        ``site_mask``. ``lattice_params`` is a new :class:`MTLatticeParams`.
        ``n_dimers_per_pf`` is an ``(n_pf,)`` int array. ``curl_per_pf`` is
        ``None`` if no curl was drawn, else a list with one :class:`PFCurl` per
        PF. ``bend`` is ``None`` or a :class:`MTBend`. ``jitter`` is a
        :class:`Jitter`. ``site_mask`` is a boolean array of shape
        ``(n_pf, max(n_dimers_per_pf))``.
    """
    n_pf = random.randint(spec.n_pf[0], spec.n_pf[1])
    n_dimers = random.randint(spec.n_dimers[0], spec.n_dimers[1])
    start = start_for(n_pf)
    st_hand, st_pitch = supertwist_for(
        n_pf, start, spec.mon_len, spec.mon_width
    )

    lattice = MTLatticeParams(
        n_pf=n_pf,
        start=start,
        mon_len=spec.mon_len,
        mon_width=spec.mon_width,
        st_pitch=st_pitch,
        st_hand=st_hand,
    )

    spread = random.randint(*spec.end_spread)
    n_dimers_per_pf = np.full(n_pf, n_dimers, dtype=int)
    if spread > 0:
        for i in range(n_pf):
            shortfall = random.randint(0, spread)
            n_dimers_per_pf[i] = max(1, n_dimers - shortfall)

    # Curl: every PF shares fraction, kappa and ramp fraction, but the
    # onset and the ramp are measured on the PF's own length, so a
    # shorter PF curls sooner in absolute arc length.
    curl_per_pf = None
    if spec.curl_prob > 0.0 and random.random() < spec.curl_prob:
        fraction = random.uniform(*spec.curl_fraction)
        kappa = random.uniform(*spec.curl_kappa)
        ramp_frac = random.uniform(*spec.curl_ramp_frac)
        curl_per_pf = []
        for n_i in n_dimers_per_pf:
            pf_arc = int(n_i) * lattice.dimer_step
            curled_len = fraction * pf_arc
            onset_arc = pf_arc - curled_len
            ramp_length = ramp_frac * curled_len
            curl_per_pf.append(
                PFCurl(
                    onset_arc=onset_arc,
                    kappa_max=kappa,
                    ramp_length=ramp_length,
                )
            )

    total_arc = n_dimers * lattice.dimer_step

    # Bend: independent of the curl; its onset and ramp are fractions
    # of the nominal arc (n_dimers times the dimer step), not of the
    # longest surviving PF.
    bend = None
    if spec.bend_prob > 0.0 and random.random() < spec.bend_prob:
        kappa = random.uniform(*spec.bend_kappa)
        phi = random.uniform(0.0, 2.0 * math.pi)
        onset_frac = random.uniform(*spec.bend_onset_frac)
        ramp_frac = random.uniform(*spec.bend_ramp_frac)
        bend = MTBend(
            kappa_max=kappa,
            phi=phi,
            onset_arc=onset_frac * total_arc,
            ramp_length=ramp_frac * total_arc,
        )

    sigma_trans = random.uniform(*spec.jitter_trans)
    sigma_rot = random.uniform(*spec.jitter_rot)
    jitter = Jitter(sigma_trans_A=sigma_trans, sigma_rot_deg=sigma_rot)

    site_mask = hole_mask(
        n_pf,
        n_dimers_per_pf,
        lattice.dimer_step,
        HoleSpec(spec.hole_rate, spec.hole_size[0], spec.hole_size[1]),
        rng=None,
    )

    return lattice, n_dimers_per_pf, curl_per_pf, bend, jitter, site_mask
