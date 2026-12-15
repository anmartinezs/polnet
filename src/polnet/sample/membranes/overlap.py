"""Pair kernels of the lipid packing on the CPU: k-nearest search and overlaps.

Contents (the overview is the :mod:`~polnet.sample.membranes.packing`
docstring): the chunked k-nearest pair search between heavy atoms of
*different* lipids (:func:`foreign_pairs`, reduced to forces by
:func:`pair_forces`, to statistics by :func:`overlap_fractions` and to
per-lipid energies by ``_lipid_energies``), the overlap energy of
candidate poses against a context (:func:`overlap_energy`) and the
thread pool they run on (``_Threads``, :func:`n_threads`). Every
atom gets the same neighbour list whatever the thread count, so nothing
here depends on ``workers``.

All lengths are in A.
"""

from __future__ import annotations

import os
from collections.abc import Callable, Iterator, Sequence
from concurrent.futures import ThreadPoolExecutor
from typing import TYPE_CHECKING

import numpy as np
from scipy.spatial import cKDTree

if TYPE_CHECKING:  # annotations only
    from typing import Self

#: Overlap cut-offs reported in the statistics, in A.
STAT_CUTOFFS_A = (2.0, 3.0)

#: Default of the ``neighbours`` knob, the nearest neighbours asked per atom
#: in the pair search (``PackingParams.neighbours``). Any value gives the
#: same pairs (a saturated atom is re-queried wider, ``_knn_chunks``); what
#: it sets is the cost, which grows with the ``(chunk, k)`` arrays the query
#: writes and the kernels scan: 24 is the smallest value no atom of a packed
#: membrane saturates at the 4 A cut-off (max 37 within 4 A on 100 k lipids,
#: 0.4 % of the atoms over 24; at 3 A max 23), so the re-query stays rare.
DEFAULT_NEIGHBOURS = 24

#: Atoms per chunk of the k-nearest pair search (bounds the memory of the
#: ``(chunk, k)`` query arrays to ~40 MB at ``k = 24``).
_PAIR_CHUNK = 100_000

#: Options of the ``cKDTree`` over every posed atom (:func:`_knn_chunks`).
#: The sliding-midpoint split without node compaction and 32 points per
#: leaf builds 3x faster than the default balanced tree (52 M atoms: 16 s
#: -> 5.2 s, single-threaded either way) and queries at the same speed; the
#: tree is rebuilt at every iteration, where the default tree's build
#: takes 27 % of the packing at 1 M lipids.
_TREE_OPTIONS = {
    "balanced_tree": False,
    "compact_nodes": False,
    "leafsize": 32,
}

#: Nearest neighbours asked per atom when scoring a candidate pose.
_SCORE_NEIGHBOURS = 8

#: Guard against a vanishing pair distance in the force law.
_MIN_PAIR_DISTANCE = 1e-6

#: Fewest rows (atoms, pairs) a thread of :class:`_Threads` is given by
#: default: below twice this a call runs on the caller's thread, above it
#: the rows are cut into as many ranges as threads, each at least this
#: long (a range of 4 000 atoms by 24 slots is ~0.3 ms of work against
#: ~0.05 ms to hand it to a thread).
_MIN_ROWS = 4_000


def n_threads(workers: int) -> int:
    """Return the thread count ``workers`` resolves to.

    Args:
        workers (int): A thread count, or ``-1`` for every core the process
            may run on.

    Returns:
        int: ``workers`` itself, at least 1, or the number of cores for ``-1``.
    """
    if int(workers) != -1:
        return max(1, int(workers))
    try:
        return len(os.sched_getaffinity(0))
    except AttributeError:  # not on Linux
        return os.cpu_count() or 1


class _Threads:
    """A pool for per-row numpy work.

    :meth:`map` runs ``fn(lo, hi)`` over consecutive ranges of ``range(n)``.

    Only for work whose rows are independent -- elementwise arithmetic,
    per-lipid reductions, a compaction whose parts are concatenated in
    order -- so the ranges are a matter of wall time alone and the result
    is the single call's bit for bit, whatever ``workers``. numpy releases
    the GIL in the loops of such work, which is why the ranges run in
    parallel at all. The packing runs its pose update, its force
    arithmetic and its pair compaction on it (on one thread they are
    half of its wall time at 100 k lipids).
    """

    def __init__(self, workers: int) -> None:
        self.n_threads = n_threads(workers)
        self._pool = (
            ThreadPoolExecutor(self.n_threads) if self.n_threads > 1 else None
        )

    def map(
        self,
        n: int,
        fn: Callable[[int, int], object],
        min_rows: int = _MIN_ROWS,
    ) -> list:
        """Return ``[fn(lo, hi), ...]`` over consecutive ranges, in order.

        The ranges cover ``range(n)``.
        """
        n = int(n)
        if self._pool is None or n < 2 * min_rows:
            return [fn(0, n)]
        n_ranges = min(self.n_threads, n // min_rows)
        bounds = [n * i // n_ranges for i in range(n_ranges + 1)]
        return list(
            self._pool.map(
                lambda lo_hi: fn(*lo_hi), zip(bounds[:-1], bounds[1:])
            )
        )

    def close(self) -> None:
        """Shut the pool down; a second call does nothing."""
        if self._pool is not None:
            self._pool.shutdown()
            self._pool = None

    def __enter__(self) -> "Self":
        return self

    def __exit__(self, *exc: object) -> None:
        self.close()


def overlap_energy(
    candidates: np.ndarray,
    neighbours: np.ndarray,
    cutoff: float,
    workers: int = 1,
) -> np.ndarray:
    """Overlap energy of each candidate pose against a context.

    Args:
        candidates (np.ndarray): ``(K, H, 3)`` heavy atoms of the candidate
            poses, in A.
        neighbours (np.ndarray): ``(n, 3)`` heavy atoms of the context
            lipids, in A.
        cutoff (float): Pairs further apart than this contribute nothing,
            in A.
        workers (int): Threads of the KD-tree query; ``-1`` uses every core.
            The energies are bit-identical for any value.

    Returns:
        np.ndarray: ``(K,)`` energy ``sum (cutoff - d)^2`` of each pose over,
        per atom, its ``_SCORE_NEIGHBOURS`` nearest context atoms closer
        than ``cutoff``. Zero without context.
    """
    n_candidates = len(candidates)
    if len(neighbours) == 0 or n_candidates == 0:
        return np.zeros(n_candidates, dtype=np.float64)
    tree = cKDTree(neighbours)
    k = min(_SCORE_NEIGHBOURS, len(neighbours))
    distances, _ = tree.query(
        candidates.reshape(-1, 3),
        k=k,
        distance_upper_bound=cutoff,
        workers=workers,
    )
    distances = np.where(np.isfinite(distances), distances, cutoff)
    return ((cutoff - distances) ** 2).reshape(n_candidates, -1).sum(axis=1)


def _knn_chunks(
    flat: np.ndarray,
    radius: float,
    k: int,
    workers: int,
    threads: _Threads | None = None,
) -> Iterator[tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]]:
    """Yield the ``k`` nearest atoms within ``radius`` of each atom, by chunks.

    Each item is ``(rows, distances, indices, valid)``.

    One KD-tree over ``flat`` (:data:`_TREE_OPTIONS`), queried in chunks of
    :data:`_PAIR_CHUNK` rows (``rows`` are the atom indices of the block)
    on ``workers`` threads (``valid`` is sifted by row ranges on ``threads``
    when given). An atom that fills its ``k`` slots may have
    more neighbours under ``radius``: its slots are marked invalid in the
    chunk's block and the atom is re-queried with ``2 k`` (again if that
    fills) in a second block that follows the chunk's, so no neighbour under
    ``radius`` is ever dropped whatever ``k``. ``valid`` marks the slots
    that hold a neighbour (the rest are ``inf`` / ``n_atoms``). The three
    kernels below reduce these blocks; :func:`foreign_pairs` puts a
    re-queried atom's pairs back in its place.
    """
    n_atoms = len(flat)
    tree = cKDTree(flat, **_TREE_OPTIONS)
    query_k = min(int(k), n_atoms)
    for start in range(0, n_atoms, _PAIR_CHUNK):
        rows = np.arange(start, min(start + _PAIR_CHUNK, n_atoms))
        kk = query_k
        while True:
            distances, indices = tree.query(
                flat[rows], k=kk, distance_upper_bound=radius, workers=workers
            )
            distances = distances.reshape(len(rows), -1)
            indices = indices.reshape(len(rows), -1)
            if threads is None:
                valid = np.isfinite(distances)
            else:
                parts = threads.map(
                    len(rows), lambda lo, hi: np.isfinite(distances[lo:hi])
                )
                valid = parts[0] if len(parts) == 1 else np.concatenate(parts)
            full = (
                valid.all(axis=1)
                if kk < n_atoms
                else np.zeros(len(rows), dtype=bool)
            )
            if full.any():
                valid[full] = False
            yield rows, distances, indices, valid
            if not full.any():
                break
            rows = rows[full]
            kk = min(2 * kk, n_atoms)


def foreign_pairs(
    flat: np.ndarray,
    lipid_id: np.ndarray,
    radius: float,
    k: int,
    workers: int = -1,
    threads: _Threads | None = None,
) -> tuple[np.ndarray, np.ndarray]:
    """Every pair of atoms of different lipids closer than ``radius``, once.

    On a packed membrane that is about 0.3 pairs per atom under 3 A, against
    the ``k`` slots per atom the query returns (mostly the atom's own
    lipid). No pair under ``radius`` is dropped whatever ``k``, and the list
    has a fixed order (atom by atom, then by distance) whatever the thread
    count or ``k``.

    Args:
        flat (np.ndarray): ``(A, 3)`` posed heavy atoms, in A.
        lipid_id (np.ndarray): ``(A,)`` lipid index of each atom.
        radius (float): Largest distance of a pair, in A.
        k (int): Neighbours asked per atom of the KD-tree; an atom that
            fills them is asked again for more.
        workers (int): Threads of the KD-tree query; ``-1`` uses every core.
        threads (_Threads | None): The pool that compacts the pairs; one of
            ``workers`` threads when ``None``.

    Returns:
        tuple[np.ndarray, np.ndarray]: ``(first, second)``: the atom indices
        of each pair, with ``first < second``.
    """
    if len(flat) == 0:
        return np.empty(0, dtype=np.int64), np.empty(0, dtype=np.int64)
    if threads is None:
        with _Threads(workers) as own:
            return foreign_pairs(flat, lipid_id, radius, k, workers, own)
    blocks: list[tuple[np.ndarray, np.ndarray, int]] = []
    for rows, _, indices, valid in _knn_chunks(
        flat, radius, k, workers, threads
    ):

        def compact(lo: int, hi: int) -> tuple[np.ndarray, np.ndarray]:
            """Return the foreign pairs of the range, each once."""
            kept = valid[lo:hi]
            first = np.broadcast_to(rows[lo:hi, None], kept.shape)[kept]
            second = indices[lo:hi][kept]
            keep = (first < second) & (lipid_id[first] != lipid_id[second])
            return first[keep], second[keep]

        parts = threads.map(len(rows), compact)
        first = np.concatenate([part[0] for part in parts])
        second = np.concatenate([part[1] for part in parts])
        if blocks and rows[0] <= blocks[-1][2]:
            # the wider re-query of some atoms of the last chunk: back into row
            # order
            chunk_first, chunk_second, last = blocks.pop()
            at = np.searchsorted(chunk_first, first, side="left")
            blocks.append(
                (
                    np.insert(chunk_first, at, first),
                    np.insert(chunk_second, at, second),
                    last,
                )
            )
        else:
            blocks.append((first, second, int(rows[-1])))
    return np.concatenate([b[0] for b in blocks]), np.concatenate(
        [b[1] for b in blocks]
    )


def _joined(columns: list, i: int) -> np.ndarray:
    """Return ``np.concatenate(columns[i])`` and release the pieces.

    Each piece is released (``columns[i] = None``) as soon as it is joined.
    """
    pieces = columns[i]
    columns[i] = None
    return pieces[0] if len(pieces) == 1 else np.concatenate(pieces)


def pair_forces(
    flat: np.ndarray,
    lipid_id: np.ndarray,
    cutoff: float,
    k: int,
    stat_cutoffs: Sequence[float] = STAT_CUTOFFS_A,
    workers: int = -1,
) -> tuple[np.ndarray, float, dict]:
    """Harmonic repulsion between heavy atoms of different lipids.

    The energy is ``E = 1/2 sum_pairs (cutoff - d)^2`` over the pairs of
    different lipids closer than ``cutoff``; the force on atom ``a`` is
    ``sum_b (cutoff - d) (x_a - x_b) / d``.

    Args:
        flat (np.ndarray): ``(A, 3)`` posed heavy atoms, in A.
        lipid_id (np.ndarray): ``(A,)`` lipid index of each atom.
        cutoff (float): Cut-off of the repulsion, in A.
        k (int): Neighbours asked per atom of the
            KD-tree (:func:`foreign_pairs`).
        stat_cutoffs (Sequence[float]): Cut-offs of the overlap statistics,
            in A.
        workers (int): Threads of the pair search and of the arithmetic;
            ``-1`` uses every core.

    Returns:
        tuple[np.ndarray, float, dict]: ``(forces, energy, hits)``: the
        ``(A, 3)`` forces, the energy, and per cut-off of ``stat_cutoffs``
        the fraction of atoms with an atom of another lipid closer than it.
    """
    n_atoms = len(flat)
    # one pair search, out to the largest of the cut-offs, serves the forces
    # and the statistics; the pair list is rebuilt at every call
    radius = max([float(cutoff), *(float(c) for c in stat_cutoffs)])
    with _Threads(workers) as threads:
        first, second = foreign_pairs(
            flat, lipid_id, radius, k, workers, threads
        )

        def arithmetic(lo: int, hi: int) -> tuple:
            """Compute the pair arithmetic of the range.

            Per pair: the distance, whether it is under ``cutoff``, and the
            pull on the first atom of the close ones.
            """
            difference = flat[first[lo:hi]] - flat[second[lo:hi]]
            distance = np.sqrt(np.einsum("pi,pi->p", difference, difference))
            close = distance < cutoff
            d_close = distance[close]
            weight = (cutoff - d_close) / np.maximum(
                d_close, _MIN_PAIR_DISTANCE
            )
            return distance, close, difference[close] * weight[:, None]

        columns = [
            list(column)
            for column in zip(*threads.map(len(first), arithmetic))
        ]
    # the pair arrays are the packing's memory peak: join them column by
    # column, each column's pieces released once joined
    distance, close, pull = (_joined(columns, i) for i in range(3))
    d_close = distance[close]
    forces = np.empty((n_atoms, 3), dtype=np.float64)
    for axis in range(3):
        forces[:, axis] = np.bincount(
            first[close], pull[:, axis], minlength=n_atoms
        ) - np.bincount(second[close], pull[:, axis], minlength=n_atoms)
    energy = 0.5 * float(((cutoff - d_close) ** 2).sum())
    fractions = {}
    for c in stat_cutoffs:
        hit = np.zeros(n_atoms, dtype=bool)
        under = distance < c
        hit[first[under]] = True
        hit[second[under]] = True
        fractions[float(c)] = float(hit.mean()) if n_atoms else 0.0
    return forces, energy, fractions


def overlap_fractions(
    flat: np.ndarray,
    lipid_id: np.ndarray,
    cutoffs: Sequence[float] = STAT_CUTOFFS_A,
    k: int = DEFAULT_NEIGHBOURS,
    workers: int = -1,
) -> dict:
    """Fraction of atoms with an atom of another lipid closer than a cut-off.

    The statistic of :func:`pair_forces` without the forces: chunked, with
    no ``(A, 3)`` allocation, so it is cheap enough to run on a
    tomogram-scale table.

    Args:
        flat (np.ndarray): ``(A, 3)`` posed heavy atoms, in A.
        lipid_id (np.ndarray): ``(A,)`` lipid index of each atom.
        cutoffs (Sequence[float]): The cut-offs, in A.
        k (int): Neighbours asked per atom of the KD-tree.
        workers (int): Threads of the KD-tree query; ``-1`` uses every core.

    Returns:
        dict: The fraction per cut-off, keyed by the cut-off as a float.
        Zeros when there is no atom.
    """
    n_atoms = len(flat)
    hits = {float(c): np.zeros(n_atoms, dtype=bool) for c in cutoffs}
    if n_atoms == 0:
        return {c: 0.0 for c in hits}
    cutoff = max(hits)
    for rows, distances, indices, valid in _knn_chunks(
        flat, cutoff, k, workers
    ):
        foreign = valid & (
            lipid_id[np.where(valid, indices, 0)] != lipid_id[rows, None]
        )
        for c in hits:
            hits[c][rows] |= (foreign & (distances < c)).any(axis=1)
    return {c: float(h.mean()) for c, h in hits.items()}


def _lipid_energies(
    flat: np.ndarray,
    lipid_id: np.ndarray,
    n_lipids: int,
    cutoff: float,
    k: int,
    workers: int = -1,
) -> np.ndarray:
    """Return the ``(N,)`` overlap energy per lipid.

    The sum over its atoms of the foreign-pair penalties.
    """
    energies = np.zeros(n_lipids, dtype=np.float64)
    for rows, distances, indices, valid in _knn_chunks(
        flat, cutoff, k, workers
    ):
        safe = np.where(valid, indices, 0)
        foreign = valid & (lipid_id[safe] != lipid_id[rows, None])
        per_atom = np.where(foreign, (cutoff - distances) ** 2, 0.0).sum(
            axis=1
        )
        energies += np.bincount(
            lipid_id[rows], weights=per_atom, minlength=n_lipids
        )
    return energies
