"""CPU lipid packing: parameters, rigid-body relaxation and orchestration.

Packs the lipids of a placed bilayer so that its rigid conformers stop
overlapping, in two steps: the selection in context at placement (step 1,
:mod:`~polnet.sample.membranes.selection`) and the rigid-body relaxation
(step 2, :func:`relax_rigid`). On by default for every atomistic membrane;
``MB_LIPID_PACKING = off`` (the comparison mode) leaves the plain
placement: one conformer and one azimuth drawn per insertion point,
without regard to its neighbours.

* :class:`PackingParams`, :func:`packing_requested`,
  :func:`resolve_backend`: the ``MB_LIPID_PACKING*`` knobs and the choice
  of the ``cpu`` or ``gpu`` backend.
* :class:`FieldGeometry`: the leaflet level sets, their normals and the
  Newton re-projection onto them.
* :func:`relax_rigid`, :func:`swap_sweep`, :func:`recentre_leaflets`: the
  relaxation on the CPU (the GPU one
  is :mod:`~polnet.sample.membranes.packing_gpu`).
* :func:`geometry_stats`, :func:`tilt_angles`: overlap, tilt and
  phosphorus-depth statistics.
* :func:`pack_leaflets`: runs the relaxation of the backend in use and
  returns the placement with its ``packing`` record.

All lengths are in A.
"""

from __future__ import annotations

import logging
import os
import time
from collections.abc import Callable, Sequence
from concurrent.futures import ThreadPoolExecutor
from dataclasses import asdict, dataclass, replace
from typing import TYPE_CHECKING

import numpy as np
from scipy.spatial import cKDTree
from scipy.spatial.transform import Rotation

from .field import ScalarField, gradient_normals_at
from .lipid import Lipid
from .overlap import (
    _SCORE_NEIGHBOURS,
    DEFAULT_NEIGHBOURS,
    STAT_CUTOFFS_A,
    _lipid_energies,
    _Threads,
    overlap_fractions,
    pair_forces,
)
from .placement import LeafletPlacement
from .selection import ensemble_arrays, pose, rotations_align

if TYPE_CHECKING:  # annotations only: no run-time use of the class here
    from typing import Self
    from .placement import BilayerPlacement

logger = logging.getLogger("polnet")

#: The ``.mbs`` key of the packing, **on by default** (absent, ``True``,
#: ``on``, ``yes``, ``1``); ``off`` (``False``, ``no``, ``0``) is the
#: comparison mode, the blind draw of the plain placement, byte for byte.
MBS_KEY = "MB_LIPID_PACKING"

#: Spellings of :data:`MBS_KEY`'s value (case-insensitive) that mean on / off.
_ON_WORDS = ("true", "1", "yes", "on")
_OFF_WORDS = ("false", "0", "no", "off")

#: Optional ``.mbs`` keys and the :class:`PackingParams` field each one sets.
MBS_PARAM_KEYS = {
    "MB_LIPID_PACKING_K": "n_candidates",
    "MB_LIPID_PACKING_CONTEXT_A": "context_radius_a",
    "MB_LIPID_PACKING_SCHEDULE": "rc_schedule",
    "MB_LIPID_PACKING_TILT_MAX_DEG": "tilt_max_deg",
    "MB_LIPID_PACKING_SWAP_EVERY": "swap_every",
    "MB_LIPID_PACKING_SWAP_FRAC": "swap_frac",
    "MB_LIPID_PACKING_NORMAL_A": "normal_freedom_a",
    "MB_LIPID_PACKING_MAX_LIPIDS": "max_lipids",
    "MB_LIPID_PACKING_SWAP_BATCH": "swap_batch",
    "MB_LIPID_PACKING_WORKERS": "workers",
    "MB_LIPID_PACKING_BACKEND": "backend",
}

#: Values of ``PackingParams.backend``. ``cpu`` is the relaxation of this
#: module and ``gpu`` the Warp port of
#: :mod:`~polnet.sample.membranes.packing_gpu`, with a fall-back to the CPU
#: when it cannot run.
BACKENDS = ("cpu", "gpu")

#: Values of the ``.mbs`` key ``MB_LIPID_PACKING_BACKEND`` (and of
#: ``MB_LIPID_FIELD_BACKEND``): :data:`BACKENDS` plus ``auto``, resolved to
#: one of them by :func:`resolve_backend` when the ``.mbs`` is read.
MBS_BACKENDS = ("auto",) + BACKENDS
DEFAULT_MBS_BACKEND = "auto"

#: Default of ``max_lipids`` per backend, applied to the backend that
#: actually runs (``backend_used``): the CPU relaxation costs about 8 ms per
#: lipid (2.3 h at 1 M on 12 cores), the GPU one about 0.1 ms per lipid and
#: 8 GB of device memory per million lipids, so the GPU cap is what a 32 GB
#: card holds with margin.
DEFAULT_MAX_LIPIDS = {"cpu": 100_000, "gpu": 3_000_000}

#: How :func:`swap_sweep` groups its candidates (recorded as ``swap_scheme``;
#: the GPU backend records its own,
#: :data:`~polnet.sample.membranes.packing_gpu.SWAP_SCHEME`).
SWAP_SCHEME = "colouring"

#: Heavy atoms a candidate pose is scored on first in :func:`swap_sweep`'s
#: cascade (every other one): their energy is a lower bound of the pose's.
_CASCADE_STRIDE = 2

#: Poses with the lowest bound scored in full before the bound prunes the
#: rest (the lowest of their energies tightens the threshold).
_CASCADE_PROBES = 16

#: Fewest lipids a thread is given in the per-lipid phases of an iteration
#: (pose, moves, rotations: 52 atoms of work per row, so shorter ranges
#: than the atom-wise ones of :mod:`~polnet.sample.membranes.overlap`).
_MIN_LIPID_ROWS = 1_000

#: Leaflet ids of the ``leaflet`` arrays here and of the motif table's
#: ``polymer`` column: ``0`` outer (the ``d > 0`` side), ``1`` inner.
LEAFLET_OUTER = 0
#: Leaflet id of the inner leaflet (the ``d < 0`` side).
LEAFLET_INNER = 1


# ======================================================================
# parameters
# ======================================================================
@dataclass(frozen=True)
class PackingParams:
    """The knobs of both packing steps, with the measured defaults.

    The steps are the selection in context at placement
    (:func:`~polnet.sample.membranes.selection.select_candidate`) and the
    rigid-body relaxation (:func:`relax_rigid`). With these defaults, on a
    200 A-radius lipid sphere (15 770 lipids), the heavy atoms within 2 A
    of another lipid's go from 30.8 % to 0.35 %, with the count and the
    area per lipid unchanged and the tilt bounded at 20 deg.

    Attributes:
        n_candidates (int): (conformer, azimuth) pairs scored per site by
            the selection in context. ``1`` keeps the plain placement's
            choice (the first draw); the relaxation still runs.
        context_radius_a (float): Radius about a site, in A, within which
            a lipid's phosphorus makes the lipid part of the site's context.
        score_cutoff_a (float): Cut-off of the overlap energy that scores
            the candidates and the conformer swaps, in A.
        rc_schedule (tuple[tuple[float, int], ...]): ``(r_c, iterations)``
            pairs: the relaxation runs ``iterations`` steps at each
            cut-off ``r_c``, in A, in turn. Zero iterations in total skip
            the relaxation (selection only).
        tilt_max_deg (float): Bound on the angle between a lipid's
            head-tail axis and the tail direction ``-sign(d) grad d``, in
            degrees, within [0, 90]. ``0`` keeps the axis on the normal
            (spin and slide only).
        step_max_a (float): Largest displacement of a phosphorus per
            iteration, in A.
        rot_max_deg (float): Largest rotation of a lipid per iteration,
            in degrees.
        eta_t (float): Translation per unit force, in A per unit of
            ``(r_c - d)``.
        eta_r (float): Rotation per unit torque, in rad per A unit of force.
        swap_every (int): Iterations between two conformer-swap sweeps;
            ``0`` disables the swaps.
        swap_start (int): First iteration a swap sweep may run at.
        swap_frac (float): Fraction of the lipids, the worst by overlap
            energy, that a sweep revisits, within [0, 1].
        swap_azimuths (int): Azimuths tried per conformer in a swap.
        normal_freedom_a (float): Bound on ``|d(P)| - offset``, in A: how
            far a phosphorus may leave its level set along the normal,
            under a harmonic restraint. ``0`` pins it exactly.
        normal_stiffness (float): Restoring force per A of normal
            displacement, in units of the pair force.
        max_lipids (int | None): Membranes with more lipids than this are
            not packed (warning and record). ``None`` takes the default
            of the backend that runs (:data:`DEFAULT_MAX_LIPIDS`: 100 000
            on the CPU, 3 000 000 on the GPU); ``0`` lifts the cap.
        neighbours (int): Neighbours per atom asked of the KD-tree in the
            pair search; raised automatically when an atom saturates it.
        swap_batch (int): Swap candidates scored together by the GPU
            backend's ``"batches"`` sweep scheme
            (:data:`~polnet.sample.membranes.packing_gpu.SWAP_SCHEMES`).
            The CPU sweep and the GPU's default scheme ignore it.
        workers (int): Threads of the pair search, of the swap scores and
            of the per-lipid arithmetic of an iteration; ``-1`` uses
            every core the process may run on. Changes the wall time
            only, never the result.
        backend (str): One of :data:`BACKENDS`. ``"gpu"`` asks for the
            Warp port of the selection and the relaxation
            (:mod:`~polnet.sample.membranes.packing_gpu`) and falls back
            to the CPU, with a warning, when Warp or a CUDA device is
            missing. The GPU relaxation is not bit-identical to the
            CPU's; both meet the packing statistics that
            ``tests/unit/test_engine_packing.py`` bounds.

    Raises:
        ValueError: If a value is outside its range.
    """

    n_candidates: int = 100
    context_radius_a: float = 45.0
    score_cutoff_a: float = 3.0
    rc_schedule: tuple[tuple[float, int], ...] = (
        (4.0, 60),
        (3.5, 60),
        (3.0, 180),
    )
    tilt_max_deg: float = 20.0
    step_max_a: float = 0.5
    rot_max_deg: float = 3.0
    eta_t: float = 0.1
    eta_r: float = 0.02
    swap_every: int = 30
    swap_start: int = 20
    swap_frac: float = 0.15
    swap_azimuths: int = 8
    normal_freedom_a: float = 2.0
    normal_stiffness: float = 2.0
    max_lipids: int | None = None
    neighbours: int = DEFAULT_NEIGHBOURS
    swap_batch: int = 24
    workers: int = -1
    backend: str = "cpu"

    def __post_init__(self) -> None:
        schedule = tuple(
            (float(r_c), int(n_it)) for r_c, n_it in self.rc_schedule
        )
        object.__setattr__(self, "rc_schedule", schedule)
        if int(self.n_candidates) < 1:
            raise ValueError(
                f"n_candidates must be >= 1, got {self.n_candidates}"
            )
        if not float(self.context_radius_a) > 0.0:
            raise ValueError(
                f"context_radius_a must be > 0, got {self.context_radius_a}"
            )
        if not float(self.score_cutoff_a) > 0.0:
            raise ValueError(
                f"score_cutoff_a must be > 0, got {self.score_cutoff_a}"
            )
        if not schedule:
            raise ValueError(
                "rc_schedule must hold at least one (r_c, iterations) pair"
            )
        for r_c, n_it in schedule:
            if not r_c > 0.0 or n_it < 0:
                raise ValueError(
                    "rc_schedule entries need r_c > 0 and iterations >= 0, "
                    f"got {(r_c, n_it)}"
                )
        if not 0.0 <= float(self.tilt_max_deg) <= 90.0:
            raise ValueError(
                f"tilt_max_deg must be in [0, 90], got {self.tilt_max_deg}"
            )
        if (
            not float(self.step_max_a) > 0.0
            or not float(self.rot_max_deg) > 0.0
        ):
            raise ValueError("step_max_a and rot_max_deg must be > 0")
        if (
            int(self.swap_every) < 0
            or int(self.swap_start) < 0
            or int(self.swap_azimuths) < 1
        ):
            raise ValueError(
                "swap_every and swap_start must be >= 0, swap_azimuths >= 1"
            )
        if not 0.0 <= float(self.swap_frac) <= 1.0:
            raise ValueError(
                f"swap_frac must be in [0, 1], got {self.swap_frac}"
            )
        if (
            float(self.normal_freedom_a) < 0.0
            or float(self.normal_stiffness) < 0.0
        ):
            raise ValueError(
                "normal_freedom_a and normal_stiffness must be >= 0"
            )
        if (self.max_lipids is not None and int(self.max_lipids) < 0) or int(
            self.neighbours
        ) < 1:
            raise ValueError(
                "max_lipids must be >= 0 (or None, the backend's default) and "
                "neighbours >= 1"
            )
        if int(self.swap_batch) < 1:
            raise ValueError(f"swap_batch must be >= 1, got {self.swap_batch}")
        if int(self.workers) != -1 and int(self.workers) < 1:
            raise ValueError(
                f"workers must be -1 (every core) or >= 1, got {self.workers}"
            )
        backend = str(self.backend).strip().lower()
        if backend not in BACKENDS:
            raise ValueError(
                f"backend must be one of {BACKENDS}, got {self.backend!r}"
            )
        object.__setattr__(self, "backend", backend)

    @property
    def n_threads(self) -> int:
        """The thread count ``workers`` resolves to on this machine."""
        if int(self.workers) != -1:
            return int(self.workers)
        try:
            return len(os.sched_getaffinity(0))
        except AttributeError:  # not on Linux
            return os.cpu_count() or 1

    @property
    def n_iterations(self) -> int:
        """Total relaxation iterations over the schedule."""
        return int(sum(n_it for _, n_it in self.rc_schedule))

    def to_record(self) -> dict:
        """Return a JSON-serialisable copy of the parameters.

        Returns:
            dict: One entry per field, the schedule as a list of
            ``[r_c, iterations]`` lists.
        """
        record = asdict(self)
        record["rc_schedule"] = [
            [float(r_c), int(n_it)] for r_c, n_it in self.rc_schedule
        ]
        return record

    @classmethod
    def from_record(cls, record: dict) -> "Self":
        """Invert :meth:`to_record`.

        Args:
            record (dict): Field names and their values; the schedule may
                be a list of lists.

        Returns:
            PackingParams: The parameters ``record`` describes.

        Raises:
            ValueError: If ``record`` holds a key that is not a field.
        """
        fields = set(cls.__dataclass_fields__)
        unknown = set(record) - fields
        if unknown:
            raise ValueError(f"unknown packing parameters {sorted(unknown)}")
        values = dict(record)
        if "rc_schedule" in values:
            values["rc_schedule"] = tuple(
                tuple(pair) for pair in values["rc_schedule"]
            )
        return cls(**values)

    @classmethod
    def from_mbs(cls, params: dict) -> "Self | None":
        """Return the parameters an ``.mbs`` dict asks for, or ``None`` if off.

        ``MB_LIPID_PACKING`` absent or on means **on**; ``off`` is the
        comparison mode, in which the caller runs the plain placement
        (:func:`packing_requested`). The optional keys of
        :data:`MBS_PARAM_KEYS` override the defaults.
        ``MB_LIPID_PACKING_BACKEND`` (``auto`` when absent) is resolved to
        one of :data:`BACKENDS` here (:func:`resolve_backend`), so the GPU
        is probed once, when the ``.mbs`` is read.

        Args:
            params (dict): The keys and values of an ``.mbs`` file.

        Returns:
            PackingParams | None: The parameters, or ``None`` when the
            packing is off.

        Raises:
            ValueError: If ``params`` holds an ``MB_LIPID_PACKING_*`` key
                that is not in :data:`MBS_PARAM_KEYS`, or a value outside
                its range.
        """
        if not packing_requested(params):
            return None
        unknown = [
            key
            for key in params
            if key.startswith(MBS_KEY + "_") and key not in MBS_PARAM_KEYS
        ]
        if unknown:
            raise ValueError(
                f"unknown lipid packing keys {sorted(unknown)}; known: "
                f"{sorted(MBS_PARAM_KEYS)}"
            )
        values = {
            field: params[key]
            for key, field in MBS_PARAM_KEYS.items()
            if key in params
        }
        values["backend"] = resolve_backend(
            values.get("backend", DEFAULT_MBS_BACKEND),
            key="MB_LIPID_PACKING_BACKEND",
            what="Lipid packing",
        )
        return cls(**values)


def packing_requested(params: dict) -> bool:
    """Whether an ``.mbs`` dict asks for the packing.

    Args:
        params (dict): The keys and values of an ``.mbs`` file.
            ``MB_LIPID_PACKING`` may be a bool or one of the words
            ``true``, ``1``, ``yes``, ``on``, ``false``, ``0``, ``no``
            and ``off``, in upper or lower case.

    Returns:
        bool: ``True`` unless ``MB_LIPID_PACKING`` is off. An absent key
        means on.

    Raises:
        ValueError: If ``MB_LIPID_PACKING`` is any other string.
    """
    flag = params.get(MBS_KEY, True)
    if isinstance(flag, str):
        word = flag.strip().lower()
        if word in _ON_WORDS:
            return True
        if word in _OFF_WORDS:
            return False
        raise ValueError(
            f"{MBS_KEY} must be one of {_ON_WORDS + _OFF_WORDS}, got {flag!r}"
        )
    return bool(flag)


def resolve_backend(value: str, *, key: str, what: str) -> str:
    """One of :data:`BACKENDS` for an ``.mbs`` backend value.

    ``cpu`` and ``gpu`` are returned as written: an explicit ``gpu`` is not
    probed here, and its fall-back is the caller's. ``auto`` is the GPU when
    :func:`~polnet.sample.membranes.packing_gpu.unavailable_reason` finds
    nothing in the way (Warp installed, a CUDA device, a probe kernel that
    compiles and runs on it) and the CPU otherwise, with the reason logged
    at ``INFO``. The GPU module is imported only to resolve ``auto``.

    Args:
        value (str): The ``.mbs`` value, one of :data:`MBS_BACKENDS` in
            any case.
        key (str): The ``.mbs`` key it came from, for the error and the log.
        what (str): What the backend is for, for the log
            (``"Lipid packing"``).

    Returns:
        str: ``"cpu"`` or ``"gpu"``.

    Raises:
        ValueError: If ``value`` is not one of :data:`MBS_BACKENDS`.
    """
    backend = str(value).strip().lower()
    if backend not in MBS_BACKENDS:
        raise ValueError(f"{key} must be one of {MBS_BACKENDS}, got {value!r}")
    if backend != "auto":
        return backend
    from . import packing_gpu  # lazy: the CPU backend never imports it

    reason = packing_gpu.unavailable_reason()
    if reason is None:
        logger.info("%s: %s = auto resolves to the GPU backend.", what, key)
        return "gpu"
    logger.info(
        "%s: %s = auto resolves to the CPU backend (%s).", what, key, reason
    )
    return "cpu"


# ======================================================================
# geometry
# ======================================================================
class FieldGeometry:
    """The leaflet level sets ``d = +/-offset`` of a signed distance field.

    Gives the value of the field and its gradient normal at any point, with
    the trilinear interpolants the placement uses
    (:func:`~polnet.sample.membranes.field.gradient_normals_at` for the
    normal), and the Newton projection that puts a point back on a level set.

    Args:
        field (ScalarField): The signed distance field, negative inside.
        offset (float): Mid-surface-to-phosphorus distance in A. ``+offset``
            is the outer leaflet's level set, ``-offset`` the inner one's.
        values_at (Callable[[ScalarField, np.ndarray], np.ndarray]):
            ``(field, points) -> (P,)`` trilinear interpolant of
            ``field.values`` (``lipids.field_values_at``).
        newton_steps (int): Most Newton iterations of :meth:`set_depth`. The
            field is a distance (``|grad d| = 1``), so one step is nearly
            exact; the gradient is a finite difference and not the
            interpolant's own, which makes the convergence linear.
        tolerance (float): Residual ``|d - target|`` in A at which
            :meth:`set_depth` stops early.
    """

    def __init__(
        self,
        field: ScalarField,
        offset: float,
        values_at: Callable[[ScalarField, np.ndarray], np.ndarray],
        newton_steps: int = 8,
        tolerance: float = 1e-9,
    ) -> None:
        self.field = field
        self.offset = float(offset)
        # passed in, so that this module does not import the adapter
        self._values_at = values_at
        self.newton_steps = int(newton_steps)
        self.tolerance = float(tolerance)

    def normal(self, points: np.ndarray) -> np.ndarray:
        """Outward unit normals ``+grad d`` at points.

        Args:
            points (np.ndarray): ``(N, 3)`` positions in A.

        Returns:
            np.ndarray: ``(N, 3)`` unit normals.
        """
        return gradient_normals_at(self.field, points)

    def depth(self, points: np.ndarray) -> np.ndarray:
        """Signed distance ``d`` at points.

        Args:
            points (np.ndarray): ``(N, 3)`` positions in A.

        Returns:
            np.ndarray: ``(N,)`` distances in A, negative inside.
        """
        return np.asarray(
            self._values_at(self.field, points), dtype=np.float64
        )

    def tail(self, points: np.ndarray, leaflet: np.ndarray) -> np.ndarray:
        """Tail directions ``-sign(d) grad d`` at points.

        Args:
            points (np.ndarray): ``(N, 3)`` positions in A.
            leaflet (np.ndarray): ``(N,)`` :data:`LEAFLET_OUTER`
                or :data:`LEAFLET_INNER`.

        Returns:
            np.ndarray: ``(N, 3)`` unit vectors: ``-n`` on the outer leaflet,
            ``+n`` on the inner one, ``n`` being the outward normal.
        """
        normals = self.normal(points)
        return np.where((leaflet == LEAFLET_OUTER)[:, None], -normals, normals)

    def target_depth(self, leaflet: np.ndarray) -> np.ndarray:
        """Return the level set of each lipid.

        Args:
            leaflet (np.ndarray): ``(N,)`` :data:`LEAFLET_OUTER`
                or :data:`LEAFLET_INNER`.

        Returns:
            np.ndarray: ``(N,)`` signed distances in A: ``+offset`` on the
            outer leaflet, ``-offset`` on the inner one.
        """
        return np.where(leaflet == LEAFLET_OUTER, self.offset, -self.offset)

    def set_depth(self, points: np.ndarray, target: np.ndarray) -> np.ndarray:
        """Move each point along the normal until ``d(point) = target``.

        Args:
            points (np.ndarray): ``(N, 3)`` positions in A.
            target (np.ndarray): ``(N,)`` signed distance wanted at each
                point, in A.

        Returns:
            np.ndarray: ``(N, 3)`` the moved points (a copy).
        """
        moved = np.array(points, dtype=np.float64, copy=True)
        for _ in range(self.newton_steps):
            residual = self.depth(moved) - target
            if np.abs(residual).max() <= self.tolerance:
                break
            moved -= residual[:, None] * self.normal(moved)
        return moved


# ======================================================================
# step 2: rigid-body relaxation
# ======================================================================
def _colour_candidates(
    order: np.ndarray, anchors: np.ndarray, exclusion: float
) -> list[np.ndarray]:
    """Colour the candidates greedily, in visiting order.

    Per colour, the anchors are at least ``exclusion`` apart.

    Returns the candidates of each colour, in visiting order, colours in
    the order of their first (worst) member. A KD-tree over the candidates'
    anchors gives every pair under ``exclusion``; each candidate takes the
    lowest colour none of its earlier neighbours holds (0.8 s for the 150 k
    candidates of a 1 M-lipid membrane, 26 colours). Shared with the GPU
    backend's sweep.
    """
    n = len(order)
    pairs = cKDTree(anchors[order]).query_pairs(
        float(exclusion), output_type="ndarray"
    )
    later, earlier = pairs[:, 1], pairs[:, 0]
    by_later = np.argsort(later, kind="stable")
    later, earlier = later[by_later], earlier[by_later]
    starts = np.searchsorted(later, np.arange(n + 1))
    colours = np.zeros(n, dtype=np.int64)
    for j in range(n):
        lo, hi = starts[j], starts[j + 1]
        if lo == hi:
            continue
        used = colours[earlier[lo:hi]]
        taken = np.zeros(int(used.max()) + 2, dtype=bool)
        taken[used] = True
        colours[j] = int(np.argmin(taken))
    return [order[colours == k] for k in range(int(colours.max()) + 1)]


def _pose_on(
    threads: _Threads,
    local: np.ndarray,
    conformer: np.ndarray,
    rotations: np.ndarray,
    anchors: np.ndarray,
) -> np.ndarray:
    """Run :func:`~polnet.sample.membranes.selection.pose` by lipid ranges.

    The ranges run on ``threads`` and give the same bits.
    """
    parts = threads.map(
        len(anchors),
        lambda lo, hi: pose(
            local, conformer[lo:hi], rotations[lo:hi], anchors[lo:hi]
        ),
        _MIN_LIPID_ROWS,
    )
    return parts[0] if len(parts) == 1 else np.concatenate(parts)


def _pose_energies(
    tree: cKDTree, poses: np.ndarray, cutoff: float, k: int
) -> np.ndarray:
    """Return ``(P,)`` overlap energies of ``(P, H, 3)`` poses.

    Scored against a built context tree with the arithmetic of
    :func:`~polnet.sample.membranes.overlap.overlap_energy`.
    """
    distances, _ = tree.query(
        poses.reshape(-1, 3), k=k, distance_upper_bound=cutoff, workers=1
    )
    distances = np.where(np.isfinite(distances), distances, cutoff)
    return ((cutoff - distances) ** 2).reshape(len(poses), -1).sum(axis=1)


def swap_sweep(
    local: np.ndarray,
    axes: np.ndarray,
    conformer: np.ndarray,
    rotations: np.ndarray,
    anchors: np.ndarray,
    leaflet: np.ndarray,
    geom: FieldGeometry,
    params: PackingParams,
    cutoff: float,
) -> tuple[np.ndarray, np.ndarray, int]:
    """One conformer-swap sweep over the worst ``swap_frac`` of the lipids.

    Each candidate lipid tries every conformer at ``swap_azimuths``
    azimuths, aligned to its tail direction with no tilt. The best pose
    replaces the lipid when its overlap energy against the lipids whose
    anchor lies within ``context_radius_a`` is lower than the lipid's own.
    The candidates go from the worst down, ties broken by index, in
    independent sets (``_colour_candidates``): a set is scored against
    the state the previous sets left and applied before the next. The
    result does not depend on the thread count, and the swap applied is the
    one a full scoring of every pose would apply.

    Args:
        local (np.ndarray): ``(C, H, 3)`` heavy atoms per conformer about
            the phosphorus, in A.
        axes (np.ndarray): ``(C, 3)`` head-tail axis per conformer.
        conformer (np.ndarray): ``(N,)`` conformer index per lipid; updated
            in place.
        rotations (np.ndarray): ``(N, 3, 3)`` rotation per lipid about its
            phosphorus; updated in place.
        anchors (np.ndarray): ``(N, 3)`` phosphorus positions in A.
        leaflet (np.ndarray): ``(N,)`` :data:`LEAFLET_OUTER`
            or :data:`LEAFLET_INNER`.
        geom (FieldGeometry): The leaflets' level sets and normals.
        params (PackingParams): The knobs.
        cutoff (float): Cut-off of the overlap energy, in A.

    Returns:
        tuple[np.ndarray, np.ndarray, int]: ``(conformer, rotations,
        n_swapped)``: the two arrays passed in and the number of
        lipids swapped.
    """
    n_lipids, n_heavy = len(anchors), local.shape[1]
    lipid_id = np.repeat(np.arange(n_lipids), n_heavy)
    with _Threads(params.workers) as threads:
        posed = _pose_on(threads, local, conformer, rotations, anchors)
    energies = _lipid_energies(
        posed.reshape(-1, 3),
        lipid_id,
        n_lipids,
        cutoff,
        params.neighbours,
        params.workers,
    )
    n_candidates = int(params.swap_frac * n_lipids)
    order = np.lexsort((np.arange(n_lipids), -energies))[:n_candidates]
    order = order[energies[order] > 0.0]
    if order.size == 0:
        return conformer, rotations, 0
    reach = float(np.linalg.norm(local, axis=2).max())
    # independent sets: anchors further apart than twice the reach plus the
    # cut-off, so that no member of a set can touch or see another
    colours = _colour_candidates(order, anchors, 2.0 * reach + cutoff)
    anchor_tree = cKDTree(anchors)
    tails = geom.tail(anchors, leaflet)
    n_conformers = len(local)
    grid = np.arange(params.swap_azimuths) * (
        2.0 * np.pi / params.swap_azimuths
    )
    conformer_ids = np.tile(np.arange(n_conformers), params.swap_azimuths)
    local_ids = local[conformer_ids]  # (A*C, H, 3)
    probe_atoms = np.arange(0, n_heavy, _CASCADE_STRIDE)
    # of a lipid's context, only the atoms within the conformers' reach plus
    # the cut-off of its anchor can score
    score_radius_sq = (reach + cutoff) ** 2

    def best_swap(
        index: int, neighbours: list
    ) -> tuple[int, int, np.ndarray, np.ndarray] | None:
        """Return the improving swap of one lipid, or ``None``.

        The swap is (index, conformer, rotation, posed); reads ``posed`` only.
        """
        others = np.array(
            [j for j in neighbours if j != index], dtype=np.int64
        )
        if others.size == 0:
            return None
        context = posed[others].reshape(-1, 3)
        offset = context - anchors[index]
        context = context[
            np.einsum("ij,ij->i", offset, offset) < score_radius_sq
        ]
        if len(context) == 0:
            return None
        tree = cKDTree(context)
        k = min(_SCORE_NEIGHBOURS, len(context))
        current = _pose_energies(tree, posed[index][None], cutoff, k)[0]
        tail = tails[index]
        # a fixed grid of azimuths, offset per lipid by the golden angle so
        # that the grids do not line up across lipids
        azimuths = (
            grid + (index * 0.618033988749895 * 2.0 * np.pi) % (2.0 * np.pi)
        ) % (2.0 * np.pi)
        spins = Rotation.from_rotvec(
            np.outer(azimuths, tail)
        ).as_matrix()  # (A, 3, 3)
        aligns = rotations_align(
            axes, np.broadcast_to(tail, (n_conformers, 3))
        )  # (C, 3, 3)
        candidates_rot = np.matmul(spins[:, None], aligns[None]).reshape(
            -1, 3, 3
        )  # (A*C, 3, 3)
        candidates = (
            np.matmul(local_ids, candidates_rot.transpose(0, 2, 1))
            + anchors[index]
        )
        # the cascade: bounds for every pose, the full energy for the probes
        # and the survivors. The energy of the probe atoms is a lower bound
        # of a pose's energy, so a pose that could be the first lowest one,
        # or beat the lipid, is never pruned: the choice is the full
        # scoring's
        bounds = _pose_energies(tree, candidates[:, probe_atoms], cutoff, k)
        probes = np.argsort(bounds, kind="stable")[:_CASCADE_PROBES]
        threshold = min(
            current - 1e-9,
            float(_pose_energies(tree, candidates[probes], cutoff, k).min()),
        )
        survivors = np.flatnonzero(bounds <= threshold)
        if survivors.size == 0:
            return None
        scored = _pose_energies(tree, candidates[survivors], cutoff, k)
        best = int(survivors[int(np.argmin(scored))])
        if float(scored.min()) < current - 1e-9:
            # copies: a view would keep the candidate's 1 600 poses (2 MB)
            # alive until its whole colour is applied, thousands of candidates
            # at 1 M lipids
            return (
                index,
                int(conformer_ids[best]),
                candidates_rot[best].copy(),
                candidates[best].copy(),
            )
        return None

    n_threads = params.n_threads
    pool = ThreadPoolExecutor(n_threads) if n_threads > 1 else None
    n_swapped = 0
    try:
        for colour in colours:
            jobs = list(
                zip(
                    colour.tolist(),
                    anchor_tree.query_ball_point(
                        anchors[colour], params.context_radius_a
                    ),
                )
            )
            if pool is None:
                results = [
                    best_swap(index, neighbours) for index, neighbours in jobs
                ]
            else:
                # the whole colour scored before any of it is applied
                results = list(
                    pool.map(lambda job: best_swap(job[0], job[1]), jobs)
                )
            for result in results:
                if result is None:
                    continue
                index, new_conformer, new_rotation, new_posed = result
                conformer[index] = new_conformer
                rotations[index] = new_rotation
                posed[index] = new_posed
                n_swapped += 1
    finally:
        if pool is not None:
            pool.shutdown()
    return conformer, rotations, n_swapped


def relax_rigid(
    local: np.ndarray,
    axes: np.ndarray,
    conformer: np.ndarray,
    rotations: np.ndarray,
    anchors: np.ndarray,
    leaflet: np.ndarray,
    geom: FieldGeometry,
    params: PackingParams,
    *,
    log_every: int = 30,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, list]:
    """Rigid-body relaxation of every lipid against the others.

    Every lipid is a rigid conformer with five degrees of freedom: spin
    about its tail axis, tilt (bounded by ``tilt_max_deg``), lateral slide
    on its leaflet's level set and a displacement along the normal bounded
    by ``normal_freedom_a``. Heavy atoms of different lipids repel through
    the penalty ``(r_c - d)^2`` below a cut-off ``r_c`` that ``rc_schedule``
    steps down (4 -> 3.5 -> 3 A by default), and a conformer-swap sweep
    (:func:`swap_sweep`) runs every ``swap_every`` iterations. There is no
    random draw: the result is a deterministic function of the placement,
    whatever the thread count.

    Two idealisations of the placement are relaxed, both recorded per
    membrane (``lipid.packing`` in the label registry). The head-tail axis
    lies within ``tilt_max_deg`` of ``grad d`` instead of exactly along it
    (the MD reference tilts 23 deg on average), and the phosphorus may
    leave its level set by up to ``normal_freedom_a`` under a harmonic
    restraint (the MD phosphate plane is 2.2 A rough). Each leaflet's mean
    phosphorus depth is put back on its level set at the end
    (:func:`recentre_leaflets`), so D_PP stays the species' value.

    Args:
        local (np.ndarray): ``(C, H, 3)`` heavy atoms per conformer about
            the phosphorus, in A.
        axes (np.ndarray): ``(C, 3)`` head-tail axis per conformer.
        conformer (np.ndarray): ``(N,)`` conformer index per lipid.
        rotations (np.ndarray): ``(N, 3, 3)`` rotation per lipid about
            its phosphorus.
        anchors (np.ndarray): ``(N, 3)`` phosphorus positions in A.
        leaflet (np.ndarray): ``(N,)`` :data:`LEAFLET_OUTER`
            or :data:`LEAFLET_INNER`.
        geom (FieldGeometry): The leaflets' level sets and normals.
        params (PackingParams): The knobs.
        log_every (int): Iterations between two debug log lines; ``0``
            logs none.

    Returns:
        tuple[np.ndarray, np.ndarray, np.ndarray, list]: ``(rotations,
        anchors, conformer, history)``: updated copies of the three arrays,
        and one dict per iteration with ``it``, ``r_c``, ``energy``,
        ``overlap_lt_2A``, ``overlap_lt_3A``, ``swept`` and ``n_swapped``.
    """
    rotations = np.array(rotations, dtype=np.float64, copy=True)
    anchors = np.array(anchors, dtype=np.float64, copy=True)
    conformer = np.array(conformer, dtype=np.int64, copy=True)
    n_lipids, n_heavy = len(anchors), local.shape[1]
    lipid_id = np.repeat(np.arange(n_lipids), n_heavy)
    target = geom.target_depth(leaflet)
    z_max = float(params.normal_freedom_a)
    tilt_limit = np.radians(params.tilt_max_deg)
    rot_limit = np.radians(params.rot_max_deg)
    history: list[dict] = []
    iteration = 0
    # cached once here, not by the first thread to ask for a normal
    # pylint: disable-next=pointless-statement
    geom.field.grid_gradient
    with _Threads(params.workers) as threads:
        for cutoff, n_iterations in params.rc_schedule:
            for _ in range(n_iterations):
                n_swapped = 0
                swept = bool(
                    params.swap_every
                    and iteration >= params.swap_start
                    and iteration % params.swap_every == 0
                )
                if swept:
                    # the sweep scores against the stage's own cut-off, like
                    # the forces
                    conformer, rotations, n_swapped = swap_sweep(
                        local,
                        axes,
                        conformer,
                        rotations,
                        anchors,
                        leaflet,
                        geom,
                        params,
                        cutoff,
                    )
                posed = _pose_on(threads, local, conformer, rotations, anchors)
                # the pair search is rebuilt at every iteration: the rotations
                # move the atoms too far for a cached Verlet list
                forces_atom, energy, fractions = pair_forces(
                    posed.reshape(-1, 3),
                    lipid_id,
                    cutoff,
                    params.neighbours,
                    workers=params.workers,
                )
                history.append(
                    {
                        "it": iteration,
                        "r_c": float(cutoff),
                        "energy": float(energy),
                        "overlap_lt_2A": fractions[2.0],
                        "overlap_lt_3A": fractions[3.0],
                        "swept": swept,
                        "n_swapped": int(n_swapped),
                    }
                )
                if log_every and iteration % log_every == 0:
                    logger.debug(
                        "lipid packing it %d r_c %.1f A: energy %.1f, heavy "
                        "atoms < 2 A %.4f, < 3 A %.4f, swapped %d",
                        iteration,
                        cutoff,
                        energy,
                        fractions[2.0],
                        fractions[3.0],
                        n_swapped,
                    )
                forces_atom = forces_atom.reshape(n_lipids, n_heavy, 3)

                def push(lo: int, hi: int) -> tuple:
                    """Compute the torque and move of each lipid of the range.

                    The move is the clipped slide plus the restrained normal
                    move.
                    """
                    force = forces_atom[lo:hi].sum(axis=1)
                    torque = np.cross(
                        posed[lo:hi] - anchors[lo:hi, None, :],
                        forces_atom[lo:hi],
                    ).sum(axis=1)
                    # translation: tangential slide, plus the restrained normal
                    # move
                    normals = geom.normal(anchors[lo:hi])
                    force_normal = np.einsum("ni,ni->n", force, normals)
                    step = params.eta_t * (
                        force - force_normal[:, None] * normals
                    )
                    if z_max > 0.0:
                        displacement = (
                            geom.depth(anchors[lo:hi]) - target[lo:hi]
                        )
                        step = (
                            step
                            + params.eta_t
                            * (
                                force_normal
                                - params.normal_stiffness * displacement
                            )[:, None]
                            * normals
                        )
                    step_norm = np.linalg.norm(step, axis=1, keepdims=True)
                    step = step * np.minimum(
                        1.0, params.step_max_a / np.maximum(step_norm, 1e-12)
                    )
                    moved = anchors[lo:hi] + step
                    if z_max > 0.0:
                        displacement = np.clip(
                            geom.depth(moved) - target[lo:hi], -z_max, z_max
                        )
                    else:
                        displacement = np.zeros(hi - lo)
                    return moved, displacement, normals, torque

                parts = threads.map(n_lipids, push, _MIN_LIPID_ROWS)
                moved, displacement, normals, torque = (
                    np.concatenate([part[i] for part in parts])
                    for i in range(4)
                )
                # the re-projection stops on the worst residual of every lipid:
                # one call, not per range
                moved = geom.set_depth(moved, target + displacement)

                def turn(lo: int, hi: int) -> np.ndarray:
                    """Turn the frame of each lipid of the range.

                    The frame is carried with the surface, rotated by the
                    torque and tilt-clamped.
                    """
                    new_normals = geom.normal(moved[lo:hi])
                    # carry the frame with the surface (parallel transport)
                    turned = (
                        rotations_align(normals[lo:hi], new_normals)
                        @ rotations[lo:hi]
                    )
                    # rotation about the phosphorus, clipped
                    omega = params.eta_r * torque[lo:hi]
                    omega_norm = np.linalg.norm(omega, axis=1, keepdims=True)
                    omega = omega * np.minimum(
                        1.0, rot_limit / np.maximum(omega_norm, 1e-12)
                    )
                    turned = Rotation.from_rotvec(omega).as_matrix() @ turned
                    return _clamp_tilt(
                        turned,
                        axes[conformer[lo:hi]],
                        geom.tail(moved[lo:hi], leaflet[lo:hi]),
                        tilt_limit,
                    )

                parts = threads.map(n_lipids, turn, _MIN_LIPID_ROWS)
                rotations = (
                    parts[0] if len(parts) == 1 else np.concatenate(parts)
                )
                anchors = moved
                iteration += 1
    if z_max > 0.0 and iteration > 0:
        # the leaflet means back on their level sets (D_PP), frames carried
        # with the normal and the tilt bound re-imposed; not after a zero
        # schedule, which leaves the placement's anchors untouched
        normals = geom.normal(anchors)
        anchors = recentre_leaflets(geom, anchors, leaflet, z_max)
        rotations = rotations_align(normals, geom.normal(anchors)) @ rotations
        rotations = _clamp_tilt(
            rotations, axes[conformer], geom.tail(anchors, leaflet), tilt_limit
        )
    return rotations, anchors, conformer, history


def tilt_angles(
    rotations: np.ndarray, axes_local: np.ndarray, tails: np.ndarray
) -> tuple[np.ndarray, np.ndarray]:
    """Return the posed head-tail axes and their tilt from the tail directions.

    Args:
        rotations (np.ndarray): ``(N, 3, 3)`` rotation per lipid.
        axes_local (np.ndarray): ``(N, 3)`` head-tail axis of each lipid's
            conformer, in the conformer's frame.
        tails (np.ndarray): ``(N, 3)`` unit tail directions.

    Returns:
        tuple[np.ndarray, np.ndarray]: ``(axis_now, tilt)``: the ``(N, 3)``
        posed axes ``R axis`` and the ``(N,)`` angles between them and
        ``tails``, in radians.
    """
    axis_now = np.einsum("nij,nj->ni", rotations, axes_local)
    return axis_now, np.arccos(
        np.clip(np.einsum("ni,ni->n", axis_now, tails), -1.0, 1.0)
    )


def _clamp_tilt(
    rotations: np.ndarray,
    axes_local: np.ndarray,
    tails: np.ndarray,
    tilt_limit: float,
) -> np.ndarray:
    """Rotate the lipids that exceed the tilt bound back onto it.

    A lipid exceeds it when its head-tail axis is more than ``tilt_limit``
    (rad) off its tail direction.
    """
    axis_now, angle = tilt_angles(rotations, axes_local, tails)
    over = angle > tilt_limit
    if over.any():
        back_axis = np.cross(axis_now[over], tails[over])
        back_axis /= np.maximum(
            np.linalg.norm(back_axis, axis=1, keepdims=True), 1e-12
        )
        back = Rotation.from_rotvec(
            back_axis * (angle[over] - tilt_limit)[:, None]
        ).as_matrix()
        rotations[over] = back @ rotations[over]
    return rotations


def recentre_leaflets(
    geom: FieldGeometry, anchors: np.ndarray, leaflet: np.ndarray, z_max: float
) -> np.ndarray:
    """Put each leaflet's **mean** phosphorus depth back on its level set.

    Under the restrained normal freedom the heads drift outward on average
    (about 0.1 A per leaflet on a 200 A-radius sphere: the inside of a
    bilayer is the more crowded side), which would move D_PP off the
    species' value. Subtracting the leaflet mean from every lipid's depth
    keeps D_PP exactly and leaves the per-lipid stagger the relaxation
    produced; a lipid that would end past the bound is clipped to it.

    Args:
        geom (FieldGeometry): The leaflets' level sets and normals.
        anchors (np.ndarray): ``(N, 3)`` phosphorus positions in A.
        leaflet (np.ndarray): ``(N,)`` :data:`LEAFLET_OUTER`
            or :data:`LEAFLET_INNER`.
        z_max (float): Bound on ``|d(P)| - offset`` after the recentring,
            in A.

    Returns:
        np.ndarray: ``(N, 3)`` the recentred phosphorus positions.
    """
    target = geom.target_depth(leaflet)
    deviation = geom.depth(anchors) - target
    new_target = target.copy()
    for side in (LEAFLET_OUTER, LEAFLET_INNER):
        sel = leaflet == side
        if sel.any():
            centred = deviation[sel] - deviation[sel].mean()
            new_target[sel] = target[sel] + np.clip(centred, -z_max, z_max)
    return geom.set_depth(anchors, new_target)


# ======================================================================
# statistics
# ======================================================================
def geometry_stats(
    local: np.ndarray,
    axes: np.ndarray,
    conformer: np.ndarray,
    rotations: np.ndarray,
    anchors: np.ndarray,
    leaflet: np.ndarray,
    geom: FieldGeometry,
    neighbours: int = PackingParams.neighbours,
    workers: int = -1,
) -> dict:
    """Overlap, tilt and phosphorus-depth statistics of a set of posed lipids.

    The numbers of the ``before`` and ``after`` blocks of the packing
    record (:func:`pack_leaflets`).

    Args:
        local (np.ndarray): ``(C, H, 3)`` heavy atoms per conformer about
            the phosphorus, in A.
        axes (np.ndarray): ``(C, 3)`` head-tail axis per conformer.
        conformer (np.ndarray): ``(N,)`` conformer index per lipid.
        rotations (np.ndarray): ``(N, 3, 3)`` rotation per lipid about
            its phosphorus.
        anchors (np.ndarray): ``(N, 3)`` phosphorus positions in A.
        leaflet (np.ndarray): ``(N,)`` :data:`LEAFLET_OUTER`
            or :data:`LEAFLET_INNER`.
        geom (FieldGeometry): The leaflets' level sets and normals.
        neighbours (int): Neighbours per atom asked of the KD-tree in the
            pair search.
        workers (int): Threads of the pair search; ``-1`` uses every core
            the process may run on.

    Returns:
        dict: ``overlap_lt_2A`` / ``overlap_lt_3A`` (fraction of heavy atoms
        with a heavy atom of another lipid closer than 2 / 3 A),
        ``pairs_lt_2A_per_lipid``, ``tilt_mean_deg`` / ``tilt_p95_deg`` /
        ``tilt_max_deg`` (head-tail axis against ``-sign(d) grad d``),
        ``P_depth_sd_A`` / ``P_depth_max_dev_A`` (``|d(P)| - offset``) and
        ``n_lipids``. Only ``n_lipids`` when there is no lipid.
    """
    n_lipids = len(anchors)
    out = {
        "n_lipids": int(n_lipids),
    }
    if n_lipids == 0:
        return out
    n_heavy = local.shape[1]
    lipid_id = np.repeat(np.arange(n_lipids), n_heavy)
    posed = pose(local, conformer, rotations, anchors).reshape(-1, 3)
    fractions = overlap_fractions(
        posed, lipid_id, STAT_CUTOFFS_A, neighbours, workers
    )
    for cutoff in STAT_CUTOFFS_A:
        out[f"overlap_lt_{cutoff:g}A"] = float(fractions[cutoff])
    pairs = cKDTree(posed).query_pairs(
        min(STAT_CUTOFFS_A), output_type="ndarray"
    )
    foreign = (
        lipid_id[pairs[:, 0]] != lipid_id[pairs[:, 1]]
        if len(pairs)
        else np.zeros(0, dtype=bool)
    )
    out[f"pairs_lt_{min(STAT_CUTOFFS_A):g}A_per_lipid"] = float(
        foreign.sum() / n_lipids
    )
    tilt = np.degrees(
        tilt_angles(rotations, axes[conformer], geom.tail(anchors, leaflet))[1]
    )
    out.update(
        tilt_mean_deg=float(tilt.mean()),
        tilt_p95_deg=float(np.percentile(tilt, 95)),
        tilt_max_deg=float(tilt.max()),
    )
    deviation = geom.depth(anchors) - geom.target_depth(leaflet)
    out.update(
        P_depth_sd_A=float(deviation.std()),
        P_depth_max_dev_A=float(np.abs(deviation).max()),
    )
    return out


# ======================================================================
# the orchestrator
# ======================================================================
def _leaflet_arrays(
    leaflet_placement: LeafletPlacement, leaflet_id: int
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Return copies of the arrays of one ``LeafletPlacement``.

    In order: anchors, rotations, conformer, leaflet id.
    """
    n = len(leaflet_placement)
    anchors = np.array(leaflet_placement.anchors, dtype=np.float64, copy=True)
    rotations = np.array(
        leaflet_placement.rotations, dtype=np.float64, copy=True
    )
    conformer = np.array(
        leaflet_placement.conformer, dtype=np.int64, copy=True
    )
    return (
        anchors,
        rotations,
        conformer,
        np.full(n, leaflet_id, dtype=np.int64),
    )


def _selection_backend(placement: BilayerPlacement) -> str | None:
    """Return ``LeafletPlacement.selection_backend`` of both leaflets as one.

    ``None`` without selection in context, ``"mixed"`` if they differ.
    """
    used = {
        lf.selection_backend
        for lf in (placement.outer, placement.inner)
        if lf.selection_backend is not None
    }
    if not used:
        return None
    return used.pop() if len(used) == 1 else "mixed"


def pack_leaflets(
    placement: BilayerPlacement,
    ensemble: Sequence[Lipid],
    geom: FieldGeometry,
    params: PackingParams,
) -> BilayerPlacement:
    """Relax a placed bilayer and return it with its ``packing`` record.

    Args:
        placement (BilayerPlacement): Both leaflets placed, with the
            selection in context already applied when it was asked for.
        ensemble (Sequence[Lipid]): The conformers the placement indexes.
        geom (FieldGeometry): The leaflets' level sets on the placement field.
        params (PackingParams): The knobs.

    Returns:
        BilayerPlacement: A new placement. Every ``PlacedLipid`` carries its
        new ``lipid`` (rebuilt as ``anchor + (template - P_template) @ R.T``,
        the identity ``tests/unit/test_engine_place_leaflet.py`` pins),
        ``conformer_index``, ``anchor`` and ``rotation``; ``azimuth`` and
        ``point_index`` are the placement's own. ``placement.packing`` is
        the JSON-able record: the parameters, the statistics before and
        after, the cost (``wall_s``, which the adapter keeps out of the
        motif table so that a seed writes one table), and
        ``applied = False`` with a ``reason`` when the membrane exceeded
        ``max_lipids``. ``backend_used`` says which relaxation ran
        (``params.backend``, or ``"cpu"`` when the GPU backend was asked
        for and could not run), ``selection_backend_used`` which backend
        chose the conformers in context when the placement was selected
        (``LeafletPlacement.selection_backend``; ``None`` for a plain
        placement, ``"mixed"`` should the two leaflets differ),
        ``max_lipids_applied`` the cap that held for it, and ``swap_scheme``
        how the sweeps grouped their candidates (:data:`SWAP_SCHEME` here,
        ``packing_gpu.SWAP_SCHEME`` on the GPU).
    """
    ensemble = (ensemble,) if isinstance(ensemble, Lipid) else tuple(ensemble)
    local, axes = ensemble_arrays(ensemble)
    outer = _leaflet_arrays(placement.outer, LEAFLET_OUTER)
    inner = _leaflet_arrays(placement.inner, LEAFLET_INNER)
    anchors = np.concatenate([outer[0], inner[0]])
    rotations = np.concatenate([outer[1], inner[1]])
    conformer = np.concatenate([outer[2], inner[2]])
    leaflet = np.concatenate([outer[3], inner[3]])
    n_lipids = len(anchors)
    record = {
        "params": params.to_record(),
        "n_lipids": int(n_lipids),
        "applied": False,
    }
    if n_lipids == 0:
        record["reason"] = "no lipids"
        return replace(placement, packing=record)
    relax, stats, backend_used, swap_scheme = (
        relax_rigid,
        geometry_stats,
        "cpu",
        SWAP_SCHEME,
    )
    if params.backend == "gpu":
        from . import packing_gpu  # lazy: the CPU backend never imports it

        reason = packing_gpu.unavailable_reason()
        if reason is None:
            relax, stats, backend_used = (
                packing_gpu.relax_rigid_gpu,
                packing_gpu.geometry_stats_gpu,
                "gpu",
            )
            swap_scheme = packing_gpu.SWAP_SCHEME
        else:
            logger.warning(
                "Lipid packing: GPU backend unavailable (%s); using the "
                "CPU backend.",
                reason,
            )
    record["backend_used"] = backend_used
    record["swap_scheme"] = swap_scheme
    record["selection_backend_used"] = _selection_backend(placement)
    # the cap of the backend that runs: a GPU-sized membrane is not packed on
    # the CPU the GPU fell back to
    cap = (
        DEFAULT_MAX_LIPIDS[backend_used]
        if params.max_lipids is None
        else int(params.max_lipids)
    )
    record["max_lipids_applied"] = int(cap)
    if cap and n_lipids > cap:
        record["reason"] = (
            f"{n_lipids} lipids exceed MB_LIPID_PACKING_MAX_LIPIDS = {cap} "
            f"(the {backend_used} backend's "
            f"{'default' if params.max_lipids is None else 'setting'}); the "
            "membrane was left as placed"
        )
        logger.warning("Lipid packing skipped: %s.", record["reason"])
        return replace(placement, packing=record)

    t_start = time.perf_counter()
    before = stats(
        local,
        axes,
        conformer,
        rotations,
        anchors,
        leaflet,
        geom,
        params.neighbours,
        params.workers,
    )
    new_rotations, new_anchors, new_conformer, history = relax(
        local, axes, conformer, rotations, anchors, leaflet, geom, params
    )
    after = stats(
        local,
        axes,
        new_conformer,
        new_rotations,
        new_anchors,
        leaflet,
        geom,
        params.neighbours,
        params.workers,
    )
    slide = np.linalg.norm(new_anchors - anchors, axis=1)
    after.update(
        slide_median_A=float(np.median(slide)),
        slide_p95_A=float(np.percentile(slide, 95)),
        slide_max_A=float(slide.max()),
    )
    wall = time.perf_counter() - t_start
    changed = int((new_conformer != conformer).sum())
    record.update(
        applied=True,
        iterations=int(len(history)),
        swap_sweeps=int(sum(1 for h in history if h["swept"])),
        n_conformer_changes=changed,
        conformer_change_fraction=float(changed / n_lipids),
        wall_s=float(wall),
        before=before,
        after=after,
        energy=(
            [float(history[0]["energy"]), float(history[-1]["energy"])]
            if history
            else None
        ),
        history=[
            dict(h) for h in history if h["it"] % 10 == 0 or h is history[-1]
        ],
    )

    # the leaflets with their new arrays, in placement order; the atoms are
    # rebuilt on demand by ``LeafletPlacement`` (``placement.posed_atoms``)
    offset = 0
    leaflets = []
    for leaflet_placement in (placement.outer, placement.inner):
        rows = slice(offset, offset + len(leaflet_placement))
        offset += len(leaflet_placement)
        leaflets.append(
            LeafletPlacement(
                anchors=new_anchors[rows].copy(),
                rotations=new_rotations[rows].copy(),
                conformer=new_conformer[rows].copy(),
                azimuths=leaflet_placement.azimuths,
                point_index=leaflet_placement.point_index,
                ensemble=ensemble,
                n_skipped=leaflet_placement.n_skipped,
                selection_backend=leaflet_placement.selection_backend,
            )
        )
    return replace(
        placement, outer=leaflets[0], inner=leaflets[1], packing=record
    )
