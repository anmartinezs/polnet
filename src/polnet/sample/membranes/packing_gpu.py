"""GPU backend of the lipid packing (NVIDIA Warp): selection and relaxation.

Runs when ``PackingParams.backend = "gpu"`` and :func:`unavailable_reason`
is ``None`` (Warp installed, a CUDA device, a probe kernel that runs on
it); otherwise the callers log the reason and run the CPU code. Nothing of
this module is imported unless the GPU backend is asked for, and the
kernels (:mod:`~polnet.sample.membranes._packing_warp`) only once it
is available.

* :func:`unavailable_reason`, :func:`available`: the availability probe.
* ``_Engine``: the device-resident state of a relaxation and the
  kernels over it, with optional frozen ghost lipids and a cropped field
  for the placement by blocks.
* :func:`relax_rigid_gpu`, :func:`geometry_stats_gpu`: the twins of
  ``packing.relax_rigid`` and ``packing.geometry_stats``.
* ``_SelectionEngine``, :func:`select_in_context_gpu`: the selection
  in context of ``placement.place_leaflet`` as a wavefront over the sites'
  dependency levels, making the choices of the CPU selection except at
  ties of the energy.

All lengths are in A.
"""

from __future__ import annotations

import logging
from collections.abc import Sequence
from typing import TYPE_CHECKING

import numpy as np

from .lipid import Lipid, head_tail_axis
from .overlap import _SCORE_NEIGHBOURS, STAT_CUTOFFS_A
from .packing import (
    LEAFLET_INNER,
    LEAFLET_OUTER,
    FieldGeometry,
    PackingParams,
    _colour_candidates,
)
from .placement import LeafletPlacement, _conformer_generator, pose_rotation
from .selection import PlacedContext, ensemble_arrays, select_candidate

if TYPE_CHECKING:  # annotations only: Warp is imported lazily
    from types import ModuleType

    import numpy.typing as npt
    import warp

logger = logging.getLogger("polnet")

#: The CUDA device the backend runs on.
DEVICE = "cuda:0"

#: How the swap sweeps batch their candidates, recorded as ``swap_scheme``.
#: ``"batches"`` visits the candidates in batches of ``swap_batch``,
#: rebuilding the grid after every batch so a candidate sees every swap
#: applied before it. ``"colouring"`` groups the candidates into independent
#: sets (anchors further apart than twice the conformers' reach plus the
#: cut-off, so the members of a set can neither touch nor see each other;
#: ``packing._colour_candidates``, the CPU sweep's own grouping), scores a
#: whole set per launch and applies it before the next, in the visiting
#: order of the worst lipid of each set. Both are deterministic; neither
#: gives the CPU's bits (float32 pair arithmetic). The default is chosen by
#: measurement (overlap statistics and energy per sweep against the CPU on
#: lipid spheres of 100 A and 200 A radius).
SWAP_SCHEME = "colouring"
#: The values ``swap_scheme`` accepts.
SWAP_SCHEMES = ("colouring", "batches")

#: Bounds of the hash-grid table size per axis. The grid is a hash, not a
#: cover of the box, so the table follows the atom count, ``(4 n)^(1/3)``.
#: Measured at 100 k lipids (5.1 M atoms): a 256^3 table queries as fast as
#: one covering the box (264^3), a 128^3 one twice as slow; at 1 M (52 M
#: atoms) 512^3 costs 15 % over the 814^3 cover, 768^3 (3.6 GB) less.
_GRID_MIN, _GRID_MAX = 64, 768


def _init_quietly(wp: ModuleType) -> None:
    """Run ``wp.init()`` without the banner and the module-load lines.

    Warnings and errors still print.
    """
    wp.config.log_level = wp.LOG_WARNING
    wp.init()


def unavailable_reason(device: str = DEVICE) -> str | None:
    """Why the GPU backend cannot run here, or ``None`` when it can.

    Imports Warp lazily, asks for a CUDA device and launches a probe kernel
    on it (compiled for the device's own architecture by Warp's bundled
    NVRTC; the compile is cached on disk). Every failure (no package, no
    device, no compiler support for the architecture, a driver too old)
    comes back as the reason, never as an exception.

    Args:
        device (str): The CUDA device to probe.

    Returns:
        str | None: One line saying why not, or ``None`` when the backend
        can run.
    """
    try:
        import warp as wp  # pylint: disable=import-outside-toplevel
    except ImportError as exc:
        return f"warp-lang is not installed ({exc}); pip install polnet[gpu]"
    try:
        _init_quietly(wp)
        if wp.get_cuda_device_count() < 1:
            return "no CUDA device"
        dev = wp.get_device(device)
        # pylint: disable-next=import-outside-toplevel
        from . import _packing_warp as kernels

        x = wp.array(np.arange(8, dtype=np.float32), dtype=float, device=dev)
        out = wp.zeros(8, dtype=float, device=dev)
        wp.launch(kernels.probe_kernel, dim=8, inputs=[x, out], device=dev)
        wp.synchronize_device(dev)
        if not np.array_equal(
            out.numpy(), 2.0 * np.arange(8, dtype=np.float32) + 1.0
        ):
            return f"the probe kernel gave wrong results on {dev.name}"
    # pylint: disable-next=broad-exception-caught
    except Exception as exc:  # noqa: BLE001
        return f"{type(exc).__name__}: {exc}"
    return None


def available(device: str = DEVICE) -> bool:
    """Whether the GPU backend can run here.

    Args:
        device (str): The CUDA device to probe.

    Returns:
        bool: ``True`` when :func:`unavailable_reason` finds nothing in
        the way.
    """
    return unavailable_reason(device) is None


def _grid_dims(n_atoms: int) -> int:
    """Hash-grid table size per axis for ``n_atoms`` (module constants)."""
    return int(
        min(
            _GRID_MAX,
            max(_GRID_MIN, round((4.0 * max(int(n_atoms), 1)) ** (1.0 / 3.0))),
        )
    )


def _warp() -> tuple[ModuleType, ModuleType]:
    """Return the initialised ``warp`` module and the kernels module.

    Both are imported lazily.
    """
    import warp as wp  # pylint: disable=import-outside-toplevel

    _init_quietly(wp)
    # pylint: disable-next=import-outside-toplevel
    from . import _packing_warp as kernels

    return wp, kernels


class _Engine:
    """The device-resident state of a relaxation and the kernels over it.

    The whole iteration of ``packing.relax_rigid`` runs on the device,
    statement for statement, with a hash grid over the posed atoms rebuilt
    at every iteration (exact by radius, so the k-nearest search of
    :mod:`~polnet.sample.membranes.overlap` and its ``neighbours`` knob
    have no counterpart here). Positions are float32 relative to ``origin``
    and accumulations float64 in the pair kernels; the pose state, its
    update and the candidate rotations are float64. One thread per atom,
    per lipid or per pose and no atomic adds, so a run is bit-reproducible.

    Args:
        local (np.ndarray): ``(C, H, 3)`` heavy atoms per conformer about the
            phosphorus.
        axes (np.ndarray): ``(C, 3)`` head-tail axes per conformer.
        conformer (np.ndarray): The conformer of each lipid, as
            ``relax_rigid`` takes it.
        rotations (np.ndarray): The rotation of each lipid, likewise.
        anchors (np.ndarray): The anchor of each lipid, likewise.
        leaflet (np.ndarray): The leaflet id of each lipid, likewise.
        geom (FieldGeometry): The leaflets' level sets on the field. A field
            cropped to a block
            (:class:`~polnet.sample.membranes.tiling.FieldCrop`: ``offset`` and
            ``global_origin`` attributes) is read with the global grid's index
            arithmetic, so the interpolants give the global field's bits
            wherever the stencil lies in the crop.
        device (str): Warp device name.
        frozen (np.ndarray | None): ``(N,)`` bool, keyword-only: the **ghost**
            lipids of a block (:mod:`~polnet.sample.membranes.tiling`). They
            are posed and enter the hash grid, so they push the others, but the
            pose update, the recentring and the swap sweeps leave them alone,
            and the energy, the overlap fractions and the statistics are over
            the other (**own**) lipids only. ``None``: no ghost.
        origin (np.ndarray | None): ``(3,)`` keyword-only: the origin of the
            pair kernels' float32 frame; the mean anchor by default. A block
            passes the global membrane's, which with the lipids in ascending
            global order gives the global run's pair sums bit for bit (the hash
            grid visits a cell's points in index order).
    """

    def __init__(
        self,
        local: np.ndarray,
        axes: np.ndarray,
        conformer: np.ndarray,
        rotations: np.ndarray,
        anchors: np.ndarray,
        leaflet: np.ndarray,
        geom: FieldGeometry,
        device: str = DEVICE,
        *,
        frozen: np.ndarray | None = None,
        origin: np.ndarray | None = None,
    ) -> None:
        wp, kernels = _warp()
        self.wp, self.kernels = wp, kernels
        self.device = dev = wp.get_device(device)
        n_conformers, n_heavy = local.shape[0], local.shape[1]
        self.n_lipids, self.n_heavy, self.n_conformers = (
            int(len(anchors)),
            int(n_heavy),
            int(n_conformers),
        )
        self.n_atoms = self.n_lipids * self.n_heavy
        self.reach = float(
            np.linalg.norm(np.asarray(local, dtype=np.float64), axis=2).max()
        )
        self.geom = geom
        self.leaflet_host = np.asarray(leaflet, dtype=np.int64)
        self.target_host = np.asarray(
            geom.target_depth(self.leaflet_host), dtype=np.float64
        )
        # the ghosts: frozen on the device, left out of every sum and statistic
        if frozen is None:
            frozen = np.zeros(self.n_lipids, dtype=bool)
        self.frozen_host = np.asarray(frozen, dtype=bool).reshape(
            self.n_lipids
        )
        self.own_host = ~self.frozen_host
        self.n_own = int(self.own_host.sum())
        self.n_own_atoms = self.n_own * self.n_heavy
        self.frozen = wp.array(
            self.frozen_host.astype(np.int32), dtype=int, device=dev
        )
        # the float32 frame of the pair kernels: positions relative to the mean
        # anchor (or the frame given)
        if origin is None:
            origin = np.asarray(anchors, dtype=np.float64).mean(axis=0)
        origin = np.asarray(origin, dtype=np.float64).reshape(3)
        self.origin = wp.vec3d(
            float(origin[0]), float(origin[1]), float(origin[2])
        )
        # the pose state, float64
        self.anchors_d = wp.array(
            np.ascontiguousarray(anchors, dtype=np.float64),
            dtype=wp.vec3d,
            device=dev,
        )
        self.rotations_d = wp.array(
            np.ascontiguousarray(rotations, dtype=np.float64),
            dtype=wp.mat33d,
            device=dev,
        )
        self.conformer = wp.array(
            np.ascontiguousarray(conformer, dtype=np.int32),
            dtype=int,
            device=dev,
        )
        self.leaflet = wp.array(
            np.ascontiguousarray(leaflet, dtype=np.int32),
            dtype=int,
            device=dev,
        )
        self.axes = wp.array(
            np.ascontiguousarray(axes, dtype=np.float64),
            dtype=wp.vec3d,
            device=dev,
        )
        self.target = wp.array(self.target_host, dtype=wp.float64, device=dev)
        # the field: float32 values (float32-quantised already), float64
        # gradient (the tilt clamp lands on the CPU's bound to 1e-9 deg; a
        # float32 gradient left it 1e-5 deg over), float64 arithmetic in the
        # kernels
        field = geom.field
        self.vol = wp.array(
            np.ascontiguousarray(field.values, dtype=np.float32),
            dtype=float,
            device=dev,
        )
        self.grad = wp.array(
            np.ascontiguousarray(field.grid_gradient, dtype=np.float64),
            dtype=wp.vec3d,
            device=dev,
        )
        # a cropped field: the global origin and the crop's index offset in the
        # global grid (a whole field: its own origin and no offset)
        field_origin = np.asarray(
            getattr(field, "global_origin", field.origin), dtype=np.float64
        ).reshape(3)
        self.field_origin = wp.vec3d(
            float(field_origin[0]),
            float(field_origin[1]),
            float(field_origin[2]),
        )
        offset = np.asarray(
            getattr(field, "offset", (0, 0, 0)), dtype=np.int64
        ).reshape(3)
        self.field_offset = wp.vec3i(
            int(offset[0]), int(offset[1]), int(offset[2])
        )
        self.spacing = float(field.spacing)
        # the pair kernels' arrays
        self.local = wp.array(
            np.ascontiguousarray(local, dtype=np.float32),
            dtype=wp.vec3,
            device=dev,
        )  # (C, H)
        self.rotations = wp.zeros(self.n_lipids, dtype=wp.mat33, device=dev)
        self.anchors = wp.zeros(self.n_lipids, dtype=wp.vec3, device=dev)
        self.posed = wp.zeros(self.n_atoms, dtype=wp.vec3, device=dev)
        self.lipid_id = wp.array(
            np.repeat(np.arange(self.n_lipids, dtype=np.int32), self.n_heavy),
            dtype=int,
            device=dev,
        )
        self.force_atom = wp.zeros(self.n_atoms, dtype=wp.vec3d, device=dev)
        self.energy_atom = wp.zeros(self.n_atoms, dtype=wp.float64, device=dev)
        self.hits_atom = wp.zeros(self.n_atoms, dtype=int, device=dev)
        self.force = wp.zeros(self.n_lipids, dtype=wp.vec3d, device=dev)
        self.torque = wp.zeros(self.n_lipids, dtype=wp.vec3d, device=dev)
        self.energy = wp.zeros(self.n_lipids, dtype=wp.float64, device=dev)
        self.hits_lo = wp.zeros(self.n_lipids, dtype=wp.float64, device=dev)
        self.hits_hi = wp.zeros(self.n_lipids, dtype=wp.float64, device=dev)
        self.scalar = wp.zeros(
            self.n_lipids, dtype=wp.float64, device=dev
        )  # scratch per lipid
        self.grid_dim = _grid_dims(self.n_atoms)
        self.grid = wp.HashGrid(
            self.grid_dim, self.grid_dim, self.grid_dim, device=dev
        )

    # --- host <-> device ---------------------------------------------------
    def download(self) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Return ``(conformer, rotations, anchors)`` as host arrays.

        Their types are int64, float64 and float64.
        """
        return (
            self.conformer.numpy().astype(np.int64),
            self.rotations_d.numpy().astype(np.float64),
            self.anchors_d.numpy().astype(np.float64),
        )

    # --- the kernels ---------------------------------------------------------
    def pose(self) -> None:
        """Compute the float32 pose of every heavy atom from the float64 state.

        The arithmetic of ``selection.pose``.
        """
        wp, kernels = self.wp, self.kernels
        wp.launch(
            kernels.cast_kernel,
            dim=self.n_lipids,
            inputs=[
                self.anchors_d,
                self.rotations_d,
                self.origin,
                self.anchors,
                self.rotations,
            ],
            device=self.device,
        )
        wp.launch(
            kernels.pose_kernel,
            dim=self.n_atoms,
            inputs=[
                self.local,
                self.conformer,
                self.rotations,
                self.anchors,
                self.n_heavy,
                self.posed,
            ],
            device=self.device,
        )

    def forces(self, cutoff: float) -> tuple[float, dict]:
        """Compute the per-lipid pair forces on the device.

        The pair forces on the posed atoms, reduced per lipid:
        ``overlap.pair_forces`` followed by the per-lipid sums of
        ``relax_rigid``. The force and the torque about the anchor stay on
        the device (``force``, ``torque``); returns the energy ``1/2
        sum_pairs (cutoff - d)^2`` and, per cut-off of
        ``overlap.STAT_CUTOFFS_A``, the fraction of atoms with a foreign
        atom closer than it. With ghosts, the energy is the own lipids'
        share (their atoms' quarters of every pair they are in) and the
        fractions are over the own atoms.
        """
        wp, kernels = self.wp, self.kernels
        stat_lo, stat_hi = (float(c) for c in STAT_CUTOFFS_A)
        radius = max(float(cutoff), stat_lo, stat_hi)
        self.grid.build(self.posed, radius)
        wp.launch(
            kernels.force_kernel,
            dim=self.n_atoms,
            inputs=[
                self.grid.id,
                self.posed,
                self.lipid_id,
                float(cutoff),
                radius,
                stat_lo,
                stat_hi,
                self.force_atom,
                self.energy_atom,
                self.hits_atom,
            ],
            device=self.device,
        )
        wp.launch(
            kernels.reduce_kernel,
            dim=self.n_lipids,
            inputs=[
                self.posed,
                self.anchors,
                self.force_atom,
                self.energy_atom,
                self.hits_atom,
                self.n_heavy,
                self.frozen,
                self.force,
                self.torque,
                self.energy,
                self.hits_lo,
                self.hits_hi,
            ],
            device=self.device,
        )
        energy = float(wp.utils.array_sum(self.energy))
        fractions = {
            stat_lo: float(wp.utils.array_sum(self.hits_lo))
            / self.n_own_atoms,
            stat_hi: float(wp.utils.array_sum(self.hits_hi))
            / self.n_own_atoms,
        }
        return energy, fractions

    def move(self, params: PackingParams) -> None:
        """Apply the pose update of ``relax_rigid`` on the device.

        It reads the device forces and torques (float64); the ghosts stay.
        """
        wp, kernels = self.wp, self.kernels
        geom = self.geom
        wp.launch(
            kernels.move_kernel,
            dim=self.n_lipids,
            inputs=[
                self.vol,
                self.grad,
                self.field_origin,
                self.spacing,
                self.field_offset,
                self.frozen,
                self.force,
                self.torque,
                self.target,
                self.leaflet,
                self.axes,
                self.conformer,
                float(params.eta_t),
                float(params.eta_r),
                float(params.normal_stiffness),
                float(params.normal_freedom_a),
                float(params.step_max_a),
                float(np.radians(params.rot_max_deg)),
                float(np.radians(params.tilt_max_deg)),
                int(geom.newton_steps),
                float(geom.tolerance),
                self.anchors_d,
                self.rotations_d,
            ],
            device=self.device,
        )

    def deviations(self) -> np.ndarray:
        """Return the ``(N,)`` host array of ``d(anchor) - target`` per lipid.

        The ghosts are included; the caller selects.
        """
        wp, kernels = self.wp, self.kernels
        wp.launch(
            kernels.deviation_kernel,
            dim=self.n_lipids,
            inputs=[
                self.vol,
                self.field_origin,
                self.spacing,
                self.field_offset,
                self.anchors_d,
                self.target,
                self.scalar,
            ],
            device=self.device,
        )
        return self.scalar.numpy()

    def recentre(
        self, params: PackingParams, means: dict | None = None
    ) -> None:
        """Run the end of ``relax_rigid``.

        ``recentre_leaflets`` + transport + tilt clamp (leaflet means over the
        own lipids; the ghosts stay).

        ``means`` (``{leaflet id: mean deviation}``) replaces the means
        computed here: a block of a tiled membrane recentres on the
        **membrane's** leaflet means, gathered over every block's own lipids
        (:mod:`~polnet.sample.membranes.tiled`), not on its own. ``None`` (the
        global run) uses the means computed here.
        """
        wp, kernels = self.wp, self.kernels
        geom = self.geom
        z_max = float(params.normal_freedom_a)
        deviation = self.deviations()
        new_target = self.target_host.copy()
        for side in (LEAFLET_OUTER, LEAFLET_INNER):
            sel = (self.leaflet_host == side) & self.own_host
            if sel.any():
                mean = (
                    deviation[sel].mean()
                    if means is None
                    else float(means[side])
                )
                centred = deviation[sel] - mean
                new_target[sel] = self.target_host[sel] + np.clip(
                    centred, -z_max, z_max
                )
        self.scalar.assign(new_target)
        wp.launch(
            kernels.recentre_kernel,
            dim=self.n_lipids,
            inputs=[
                self.vol,
                self.grad,
                self.field_origin,
                self.spacing,
                self.field_offset,
                self.frozen,
                self.scalar,
                self.leaflet,
                self.axes,
                self.conformer,
                int(geom.newton_steps),
                float(geom.tolerance),
                float(np.radians(params.tilt_max_deg)),
                self.anchors_d,
                self.rotations_d,
            ],
            device=self.device,
        )

    def stats(self) -> dict:
        """Return the ``geometry_stats`` of the device state.

        Overlap fractions, pairs under 2 A, tilt and depth statistics, over the
        own lipids.
        """
        wp, kernels = self.wp, self.kernels
        out = {
            "n_lipids": int(self.n_own),
        }
        self.pose()
        _, fractions = self.forces(max(STAT_CUTOFFS_A))
        for cutoff in STAT_CUTOFFS_A:
            out[f"overlap_lt_{cutoff:g}A"] = float(fractions[float(cutoff)])
        wp.launch(
            kernels.pair_count_kernel,
            dim=self.n_lipids,
            inputs=[
                self.grid.id,
                self.posed,
                self.lipid_id,
                float(min(STAT_CUTOFFS_A)),
                self.n_heavy,
                self.frozen,
                self.scalar,
            ],
            device=self.device,
        )
        # every foreign pair is seen from both lipids (from its own end only
        # when the other is a ghost)
        out[f"pairs_lt_{min(STAT_CUTOFFS_A):g}A_per_lipid"] = float(
            wp.utils.array_sum(self.scalar) / 2.0 / self.n_own
        )
        tilt = wp.zeros(self.n_lipids, dtype=wp.float64, device=self.device)
        wp.launch(
            kernels.lipid_stats_kernel,
            dim=self.n_lipids,
            inputs=[
                self.vol,
                self.grad,
                self.field_origin,
                self.spacing,
                self.field_offset,
                self.anchors_d,
                self.rotations_d,
                self.target,
                self.leaflet,
                self.axes,
                self.conformer,
                tilt,
                self.scalar,
            ],
            device=self.device,
        )
        tilt_deg = tilt.numpy()[self.own_host]
        deviation = self.scalar.numpy()[self.own_host]
        out.update(
            tilt_mean_deg=float(tilt_deg.mean()),
            tilt_p95_deg=float(np.percentile(tilt_deg, 95)),
            tilt_max_deg=float(tilt_deg.max()),
        )
        out.update(
            P_depth_sd_A=float(deviation.std()),
            P_depth_max_dev_A=float(np.abs(deviation).max()),
        )
        return out

    def lipid_stats(self) -> dict:
        """Return the numbers of :meth:`stats` **per lipid**, as host arrays.

        The arrays run over the block's **own** lipids.

        ``overlap_lt_2A`` / ``overlap_lt_3A``: the fraction of the lipid's
        heavy atoms with a foreign heavy atom closer than 2 / 3 A;
        ``pairs_lt_2A``: its foreign pairs under 2 A (each pair seen from
        both lipids when both are own, from the own side alone otherwise);
        ``tilt_deg``; ``deviation_A`` (``d(P) - target``). Their means and
        percentiles over every block's own lipids are the membrane's
        statistics (:mod:`~polnet.sample.membranes.tiled` gathers them, and
        stratifies them by the distance to the seams).
        """
        wp, kernels = self.wp, self.kernels
        own = self.own_host
        self.pose()
        self.forces(max(STAT_CUTOFFS_A))
        out = {
            f"overlap_lt_{STAT_CUTOFFS_A[0]:g}A": self.hits_lo.numpy()[own]
            / self.n_heavy,
            f"overlap_lt_{STAT_CUTOFFS_A[1]:g}A": self.hits_hi.numpy()[own]
            / self.n_heavy,
        }
        wp.launch(
            kernels.pair_count_kernel,
            dim=self.n_lipids,
            inputs=[
                self.grid.id,
                self.posed,
                self.lipid_id,
                float(min(STAT_CUTOFFS_A)),
                self.n_heavy,
                self.frozen,
                self.scalar,
            ],
            device=self.device,
        )
        out[f"pairs_lt_{min(STAT_CUTOFFS_A):g}A"] = self.scalar.numpy()[own]
        tilt = wp.zeros(self.n_lipids, dtype=wp.float64, device=self.device)
        wp.launch(
            kernels.lipid_stats_kernel,
            dim=self.n_lipids,
            inputs=[
                self.vol,
                self.grad,
                self.field_origin,
                self.spacing,
                self.field_offset,
                self.anchors_d,
                self.rotations_d,
                self.target,
                self.leaflet,
                self.axes,
                self.conformer,
                tilt,
                self.scalar,
            ],
            device=self.device,
        )
        out["tilt_deg"] = tilt.numpy()[own]
        out["deviation_A"] = self.scalar.numpy()[own]
        return out

    # --- the conformer swaps ------------------------------------------------
    def sweep(
        self, params: PackingParams, cutoff: float, scheme: str | None = None
    ) -> int:
        """Run one conformer-swap sweep on the device state.

        The sweep of ``packing.swap_sweep``; returns the swaps applied.

        The worst ``swap_frac`` of the lipids by overlap energy (ties by
        index, zero-energy lipids left out), each trying every conformer at
        ``swap_azimuths`` azimuths about its tail direction and keeping the
        first lowest-energy pose when it beats its current energy by more
        than 1e-9. ``scheme`` (:data:`SWAP_SCHEME` by default) batches the
        candidates; the grid is rebuilt before every
        batch, so a batch sees every swap applied before it. Ghosts are
        never candidates (``swap_frac`` counts the own lipids).
        """
        scheme = SWAP_SCHEME if scheme is None else scheme
        wp, kernels = self.wp, self.kernels
        dev = self.device
        n_lipids, n_heavy = self.n_lipids, self.n_heavy
        n_conformers, n_azimuths = self.n_conformers, int(params.swap_azimuths)
        n_poses = n_conformers * n_azimuths
        cutoff = float(cutoff)
        self.pose()
        self.grid.build(self.posed, cutoff)
        wp.launch(
            kernels.lipid_energy_kernel,
            dim=n_lipids,
            inputs=[
                self.grid.id,
                self.posed,
                self.lipid_id,
                cutoff,
                n_heavy,
                self.scalar,
            ],
            device=dev,
        )
        energies = self.scalar.numpy()
        energies[self.frozen_host] = 0.0
        n_candidates = int(params.swap_frac * self.n_own)
        order = np.lexsort((np.arange(n_lipids), -energies))[:n_candidates]
        order = order[energies[order] > 0.0]
        if order.size == 0:
            return 0
        if scheme == "batches":
            batch = int(params.swap_batch)
            groups = [
                order[start : start + batch]
                for start in range(0, len(order), batch)
            ]
        elif scheme == "colouring":
            groups = _colour_candidates(
                order, self.anchors_d.numpy(), 2.0 * self.reach + cutoff
            )
        else:
            raise ValueError(
                f"swap scheme must be one of {SWAP_SCHEMES}, got {scheme!r}"
            )
        largest = max(len(group) for group in groups)
        tails = wp.zeros(largest, dtype=wp.vec3d, device=dev)
        current = wp.zeros(largest, dtype=wp.float64, device=dev)
        scores = wp.zeros(largest * n_poses, dtype=wp.float64, device=dev)
        best = wp.zeros(largest, dtype=int, device=dev)
        best_energy = wp.zeros(largest, dtype=wp.float64, device=dev)
        accepted = wp.zeros(len(order), dtype=wp.float64, device=dev)
        offset = 0
        for group in groups:
            m = len(group)
            candidates = wp.array(
                np.ascontiguousarray(group, dtype=np.int32),
                dtype=int,
                device=dev,
            )
            if offset > 0:
                self.grid.build(self.posed, cutoff)
            wp.launch(
                kernels.candidate_tail_kernel,
                dim=m,
                inputs=[
                    self.grad,
                    self.field_origin,
                    self.spacing,
                    self.field_offset,
                    self.anchors_d,
                    self.leaflet,
                    candidates,
                    tails,
                ],
                device=dev,
            )
            wp.launch(
                kernels.current_energy_kernel,
                dim=m,
                inputs=[
                    self.grid.id,
                    self.posed,
                    self.lipid_id,
                    cutoff,
                    candidates,
                    n_heavy,
                    current,
                ],
                device=dev,
            )
            wp.launch(
                kernels.score_kernel,
                dim=m * n_poses,
                inputs=[
                    self.grid.id,
                    self.posed,
                    self.lipid_id,
                    cutoff,
                    candidates,
                    self.anchors_d,
                    self.origin,
                    tails,
                    self.local,
                    self.axes,
                    n_heavy,
                    n_conformers,
                    n_azimuths,
                    scores,
                ],
                device=dev,
            )
            wp.launch(
                kernels.argmin_kernel,
                dim=m,
                inputs=[scores, n_poses, best, best_energy],
                device=dev,
            )
            wp.launch(
                kernels.apply_swaps_kernel,
                dim=m,
                inputs=[
                    candidates,
                    best,
                    best_energy,
                    current,
                    tails,
                    self.local,
                    self.axes,
                    self.anchors_d,
                    self.origin,
                    n_heavy,
                    n_conformers,
                    n_azimuths,
                    offset,
                    self.conformer,
                    self.rotations_d,
                    self.posed,
                    accepted,
                ],
                device=dev,
            )
            offset += m
        return int(round(float(wp.utils.array_sum(accepted))))


# ======================================================================
# step 1 of the packing: the selection in context
# ======================================================================
#: Padding of the float32 hash-grid radii of the selection, in A. The grid
#: only proposes atoms (and sites) and the float64 distance test decides, so
#: a float32 rounding of a position near the radius can never drop a
#: neighbour the CPU's KD-tree keeps.
_GRID_PAD_A = 1.0e-2


class _SelectionEngine:
    """Device state and kernels of one leaflet's selection in context.

    The sequence of ``placement._place_leaflet_in_context`` --
    ``select_candidate`` site by site against ``PlacedContext`` -- as a
    wavefront over the **dependency levels** of the sites: level 0 holds
    the sites with no earlier site within the context radius, level ``l``
    the sites whose latest-placed earlier neighbour sits at level ``l -
    1``. Two sites of one level are never within the radius of each other
    (the later one would be a level higher), so scoring a whole level at
    once against the lipids placed so far gives every site the context the
    CPU's sequence gives it, as long as the earlier choices agree. The
    choices are the CPU's up to the rounding of the scores: candidates
    tied in energy, or apart by rounding alone, may be ordered differently
    (:func:`select_in_context_gpu` has the measurement). The sites' order
    is the sampler's (candidates drawn uniformly over the mesh, so
    spatially random): a few hundred levels for any count.

    Args:
        local (np.ndarray): ``(C, H, 3)`` heavy atoms per conformer about the
            phosphorus.
        axes (np.ndarray): ``(C, 3)`` head-tail axes per conformer.
        sites (np.ndarray): ``(N, 3)`` the leaflet's usable insertion points,
            in order.
        tails (np.ndarray): ``(N, 3)`` their tail directions.
        choices (np.ndarray): ``(N, K)`` candidate conformer per site and
            candidate.
        azimuths (np.ndarray): ``(N, K)`` candidate azimuth in radians.
        context_radius (float): ``PackingParams.context_radius_a``.
        cutoff (float): ``PackingParams.score_cutoff_a``.
        other_anchors (np.ndarray | None): ``(N', 3)`` the other leaflet's
            anchors, placed from the start, or ``None``.
        other_xyz (np.ndarray | None): ``(N', H, 3)`` its posed heavy atoms,
            or ``None``.
        device (str): Warp device name.
    """

    def __init__(
        self,
        local: np.ndarray,
        axes: np.ndarray,
        sites: np.ndarray,
        tails: np.ndarray,
        choices: np.ndarray,
        azimuths: np.ndarray,
        context_radius: float,
        cutoff: float,
        other_anchors: np.ndarray | None = None,
        other_xyz: np.ndarray | None = None,
        device: str = DEVICE,
    ) -> None:
        wp, kernels = _warp()
        if kernels.SCORE_NEIGHBOURS != _SCORE_NEIGHBOURS:
            raise RuntimeError(
                "the selection kernel scores a different neighbour count than "
                "overlap.overlap_energy"
            )
        self.wp, self.kernels = wp, kernels
        self.device = dev = wp.get_device(device)
        n_sites, n_candidates = int(choices.shape[0]), int(choices.shape[1])
        n_heavy = int(local.shape[1])
        n_other = 0 if other_anchors is None else int(len(other_anchors))
        self.n_sites, self.n_candidates, self.n_heavy, self.n_other = (
            n_sites,
            n_candidates,
            n_heavy,
            n_other,
        )
        n_total = n_sites + n_other
        self.level_iterations = 0
        self.n_levels = 0
        self.context_radius, self.cutoff = float(context_radius), float(cutoff)
        self.local = wp.array(
            np.ascontiguousarray(local, dtype=np.float64),
            dtype=wp.vec3d,
            device=dev,
        )
        self.axes = wp.array(
            np.ascontiguousarray(axes, dtype=np.float64),
            dtype=wp.vec3d,
            device=dev,
        )
        self.sites = wp.array(
            np.ascontiguousarray(sites, dtype=np.float64),
            dtype=wp.vec3d,
            device=dev,
        )
        self.sites32 = wp.array(
            np.ascontiguousarray(sites, dtype=np.float32),
            dtype=wp.vec3,
            device=dev,
        )
        self.tails = wp.array(
            np.ascontiguousarray(tails, dtype=np.float64),
            dtype=wp.vec3d,
            device=dev,
        )
        self.choices = wp.array(
            np.ascontiguousarray(choices, dtype=np.int32),
            dtype=int,
            device=dev,
        )
        self.azimuths = wp.array(
            np.ascontiguousarray(azimuths, dtype=np.float64),
            dtype=wp.float64,
            device=dev,
        )
        anchors = (
            sites if n_other == 0 else np.concatenate([sites, other_anchors])
        )
        self.anchors = wp.array(
            np.ascontiguousarray(anchors, dtype=np.float64),
            dtype=wp.vec3d,
            device=dev,
        )
        self.lipid_of_atom = wp.array(
            np.repeat(np.arange(n_total, dtype=np.int32), n_heavy),
            dtype=int,
            device=dev,
        )
        placed = np.zeros(n_total, dtype=np.int32)
        placed[n_sites:] = 1
        self.placed = wp.array(placed, dtype=int, device=dev)
        self.posed = wp.zeros(n_total * n_heavy, dtype=wp.vec3d, device=dev)
        self.posed32 = wp.zeros(n_total * n_heavy, dtype=wp.vec3, device=dev)
        if n_other:
            flat = np.ascontiguousarray(other_xyz, dtype=np.float64).reshape(
                -1, 3
            )
            self.posed[n_sites * n_heavy :].assign(flat)
            self.posed32[n_sites * n_heavy :].assign(flat.astype(np.float32))
        self.chosen = wp.zeros(n_sites, dtype=int, device=dev)
        self.level = wp.zeros(n_sites, dtype=int, device=dev)
        self.grid_dim = _grid_dims(n_total * n_heavy)
        self.grid = wp.HashGrid(
            self.grid_dim, self.grid_dim, self.grid_dim, device=dev
        )
        if n_sites:
            wp.launch(
                kernels.first_candidate_kernel,
                dim=n_sites,
                inputs=[
                    self.local,
                    self.axes,
                    self.sites,
                    self.tails,
                    self.choices,
                    self.azimuths,
                    n_heavy,
                    self.posed,
                    self.posed32,
                ],
                device=dev,
            )

    # --- the dependency levels ---------------------------------------------
    def levels(self) -> np.ndarray:
        """Return the ``(N,)`` dependency level per site, a host array.

        ``level_iterations`` holds the Jacobi steps it took.
        """
        wp, kernels = self.wp, self.kernels
        n = self.n_sites
        self.level_iterations = 0
        if n == 0:
            return np.zeros(0, dtype=np.int64)
        radius = self.context_radius
        dim = _grid_dims(n)
        grid = wp.HashGrid(dim, dim, dim, device=self.device)
        grid.build(self.sites32, float(radius + _GRID_PAD_A))
        changed = wp.zeros(n, dtype=wp.float64, device=self.device)
        while True:
            changed.zero_()
            wp.launch(
                kernels.level_kernel,
                dim=n,
                inputs=[
                    grid.id,
                    self.sites32,
                    self.sites,
                    float(radius + _GRID_PAD_A),
                    wp.float64(radius * radius),
                    self.level,
                    changed,
                ],
                device=self.device,
            )
            self.level_iterations += 1
            if float(wp.utils.array_sum(changed)) == 0.0:
                break
        return self.level.numpy().astype(np.int64)

    # --- the kernels over a set of sites -------------------------------------
    def _build(self) -> None:
        """Rebuild the hash grid over the posed atoms."""
        self.grid.build(self.posed32, float(self.cutoff + _GRID_PAD_A))

    def _score(self, site_ids: warp.array, scores: warp.array) -> None:
        """Score candidate ``c`` of ``site_ids[s]`` into ``scores[s * K + c]``.

        Scored against the placed lipids; the grid is built already.
        """
        wp, kernels = self.wp, self.kernels
        wp.launch(
            kernels.context_score_kernel,
            dim=len(site_ids) * self.n_candidates,
            inputs=[
                self.grid.id,
                self.posed,
                self.lipid_of_atom,
                self.placed,
                self.anchors,
                site_ids,
                self.sites,
                self.tails,
                self.choices,
                self.azimuths,
                self.local,
                self.axes,
                self.n_heavy,
                self.n_candidates,
                wp.float64(self.cutoff),
                float(self.cutoff + _GRID_PAD_A),
                wp.float64(self.context_radius * self.context_radius),
                scores,
            ],
            device=self.device,
        )

    def _apply(self, site_ids: warp.array, best: warp.array) -> None:
        """Place candidate ``best[s]`` at every ``site_ids[s]``."""
        wp, kernels = self.wp, self.kernels
        wp.launch(
            kernels.context_apply_kernel,
            dim=len(site_ids),
            inputs=[
                site_ids,
                best,
                self.sites,
                self.tails,
                self.choices,
                self.azimuths,
                self.local,
                self.axes,
                self.n_heavy,
                self.posed,
                self.posed32,
                self.placed,
                self.chosen,
            ],
            device=self.device,
        )

    def scores(self, site_indices: npt.ArrayLike) -> np.ndarray:
        """Return ``(m, K)`` overlap energies of the candidates of the sites.

        The sites are ``site_indices``; the score is against the lipids placed
        so far.
        """
        wp = self.wp
        site_ids = wp.array(
            np.ascontiguousarray(site_indices, dtype=np.int32),
            dtype=int,
            device=self.device,
        )
        scores = wp.zeros(
            len(site_ids) * self.n_candidates,
            dtype=wp.float64,
            device=self.device,
        )
        self._build()
        self._score(site_ids, scores)
        return scores.numpy().reshape(len(site_ids), self.n_candidates)

    # --- the wavefront -------------------------------------------------------
    def run(self) -> np.ndarray:
        """Score and place every site, level by level.

        Returns ``(N,)`` the chosen candidate per site.

        Each level: the hash grid rebuilt over the atoms as placed so far,
        every (site, candidate) of the level scored by one thread, the
        first minimum per site kept (``select_candidate``'s ``argmin``) and
        placed. No atomics, so a run is bit-reproducible.
        """
        wp, kernels = self.wp, self.kernels
        n, n_candidates = self.n_sites, self.n_candidates
        level = self.levels()
        if n == 0:
            return np.zeros(0, dtype=np.int64)
        order = np.argsort(level, kind="stable")
        counts = np.bincount(level)
        starts = np.concatenate([[0], np.cumsum(counts)])
        self.n_levels = int(len(counts))
        largest = int(counts.max())
        site_ids = wp.array(
            np.ascontiguousarray(order, dtype=np.int32),
            dtype=int,
            device=self.device,
        )
        scores = wp.zeros(
            largest * n_candidates, dtype=wp.float64, device=self.device
        )
        best = wp.zeros(largest, dtype=int, device=self.device)
        best_energy = wp.zeros(largest, dtype=wp.float64, device=self.device)
        for start, stop in zip(starts[:-1], starts[1:]):
            ids = site_ids[int(start) : int(stop)]
            self._build()
            self._score(ids, scores)
            wp.launch(
                kernels.argmin_kernel,
                dim=len(ids),
                inputs=[scores, n_candidates, best, best_energy],
                device=self.device,
            )
            self._apply(ids, best)
        return self.chosen.numpy().astype(np.int64)


class _RecordBuilder:
    """Builder of the rotation records of the chosen candidates.

    Each rotation is, bit for bit, what
    ``placement._place_leaflet_in_context`` records.

    ``orient_lipid`` and ``_placement_rotation`` each normalise the tail
    axis and compose ``pose_rotation(head_tail_axis(conformer), direction,
    azimuth)``. Here the per-conformer head-tail axes are computed once
    and the rotation once per lipid, with the same statements, so the
    record of a candidate is the one the CPU builds for that candidate;
    the leaflet (``LeafletPlacement``) keeps them as arrays and poses the
    atoms only when asked.
    """

    def __init__(self, ensemble: Sequence[Lipid]) -> None:
        self.ensemble = tuple(ensemble)
        self.axes = [head_tail_axis(lipid) for lipid in self.ensemble]

    def rotation(
        self, axis: np.ndarray, conformer_index: int, azimuth: float
    ) -> np.ndarray:
        """Return the record rotation of one candidate."""
        direction = np.asarray(axis, dtype=np.float64).reshape(3)
        direction = direction / np.linalg.norm(direction)
        return pose_rotation(self.axes[conformer_index], direction, azimuth)


def _context_arrays(
    context: LeafletPlacement | None, local: np.ndarray
) -> tuple[np.ndarray | None, np.ndarray | None]:
    """Return ``(anchors, heavy_xyz)`` of the other leaflet.

    In the form ``PlacedContext`` takes them, or ``(None, None)``.
    """
    if context is None or not len(context):
        return None, None
    return context.anchors, context.posed_heavy(local)


def _select_sequentially(
    builder: _RecordBuilder,
    local: np.ndarray,
    axes: np.ndarray,
    sites: np.ndarray,
    tails: np.ndarray,
    choices: np.ndarray,
    azimuths: np.ndarray,
    packing: PackingParams,
    other_anchors: np.ndarray | None,
    other_xyz: np.ndarray | None,
) -> np.ndarray:
    """Run the CPU's sequence on candidates drawn already.

    The sequence is ``select_candidate`` site by site against
    ``PlacedContext``.

    Returns ``(N,)`` the chosen candidate per site, as
    :meth:`_SelectionEngine.run` does.
    """
    placed_context = PlacedContext(
        sites,
        local.shape[1],
        packing.context_radius_a,
        other_anchors,
        other_xyz,
    )
    chosen = np.zeros(len(sites), dtype=np.int64)
    for index in range(len(sites)):
        best = select_candidate(
            local,
            axes,
            choices[index],
            azimuths[index],
            sites[index],
            tails[index],
            placed_context.neighbours(index, sites[index]),
            packing.score_cutoff_a,
        )
        chosen[index] = best
        conformer_index = int(choices[index, best])
        rotation = builder.rotation(
            tails[index], conformer_index, float(azimuths[index, best])
        )
        placed_context.add(
            index, sites[index] + local[conformer_index] @ rotation.T
        )
    return chosen


def select_in_context_gpu(
    ensemble: Sequence[Lipid],
    coordinates: np.ndarray,
    directions: np.ndarray,
    usable: np.ndarray,
    generator: np.random.Generator,
    packing: PackingParams,
    context: LeafletPlacement | None,
) -> LeafletPlacement:
    """Run the GPU twin of ``placement._place_leaflet_in_context``.

    The draws are the CPU branch's (the ``(N, K)`` conformer candidates off
    the spawned stream and the ``(N, K)`` azimuths off ``generator``), so
    the candidates of every site are the CPU's and the generator is left
    where the CPU leaves it. The sites are scored on the device
    (``_SelectionEngine``) and each keeps the first of its
    lowest-energy candidates, which is the CPU's choice **except at ties
    of the energy**: two candidates whose energies are equal on the CPU, or
    apart by rounding alone, can come out in the other order from the
    device's arithmetic. The site then keeps the other candidate, and so
    may the later sites that have it in their context, so the selection is
    not bit-identical to the CPU's. Measured on spheres with ``K = 100``:
    no site of 1987 and of 5717 differed with the POPC ensemble (two seeds
    each). Where the choices agree, ``_RecordBuilder`` makes the
    records the CPU's bit for bit.

    Should the device fail (memory, driver), the same candidates are scored
    by the CPU's sequence after a warning and the leaflet says
    ``selection_backend = "cpu"``: the run never aborts.

    Args:
        ensemble (Sequence[Lipid]): The conformers to draw from.
        coordinates (np.ndarray): ``(P, 3)`` insertion points, in A.
        directions (np.ndarray): ``(P, 3)`` tail axis at each point.
        usable (np.ndarray): ``(P,)`` bool, the points whose axis is a usable
            direction; the others are skipped.
        generator (np.random.Generator): The placement's random stream.
        packing (PackingParams): The knobs (``n_candidates``,
            ``context_radius_a``, ``score_cutoff_a``).
        context (LeafletPlacement | None): The other leaflet, already
            placed, whose lipids within the context radius take part in the
            scoring; ``None`` when there is none yet.

    Returns:
        LeafletPlacement: One lipid per usable point, in the order of the
        points, with ``selection_backend`` ``"gpu"``, or ``"cpu"`` after a
        device failure.
    """
    ensemble = tuple(ensemble)
    n_usable = int(usable.sum())
    n_candidates = int(packing.n_candidates)
    choices = _conformer_generator(generator).integers(
        0, len(ensemble), size=(n_usable, n_candidates)
    )
    # one call: it consumes the stream exactly as the CPU's N calls of K do
    azimuths = generator.uniform(
        0.0, 2.0 * np.pi, size=(n_usable, n_candidates)
    )
    local, axes = ensemble_arrays(ensemble)
    point_index = np.flatnonzero(usable)
    sites = np.ascontiguousarray(coordinates[point_index], dtype=np.float64)
    tails = np.ascontiguousarray(directions[point_index], dtype=np.float64)
    other_anchors, other_xyz = _context_arrays(context, local)
    builder = _RecordBuilder(ensemble)
    chosen, backend = np.zeros(n_usable, dtype=np.int64), "gpu"
    # one candidate per site, or no site, needs no scoring: the first draw
    # is kept, as ``select_candidate`` does
    if n_candidates > 1 and n_usable:
        try:
            engine = _SelectionEngine(
                local,
                axes,
                sites,
                tails,
                choices,
                azimuths,
                packing.context_radius_a,
                packing.score_cutoff_a,
                other_anchors,
                other_xyz,
            )
            chosen = engine.run()
            logger.info(
                "Lipid selection in context on %s: %d sites x %d candidates "
                "in %d dependency levels.",
                engine.device.name,
                n_usable,
                n_candidates,
                engine.n_levels,
            )
            del engine
        # pylint: disable-next=broad-exception-caught
        except Exception as exc:  # noqa: BLE001
            logger.warning(
                "Lipid selection in context: the GPU backend failed (%s: %s); "
                "using the CPU on the same candidates.",
                type(exc).__name__,
                exc,
            )
            chosen, backend = None, "cpu"
    if chosen is None:
        chosen = _select_sequentially(
            builder,
            local,
            axes,
            sites,
            tails,
            choices,
            azimuths,
            packing,
            other_anchors,
            other_xyz,
        )
    rows = np.arange(n_usable)
    conformer = (
        choices[rows, chosen] if n_usable else np.zeros(0, dtype=np.int64)
    )
    chosen_azimuths = (
        azimuths[rows, chosen] if n_usable else np.zeros(0, dtype=np.float64)
    )
    rotations = np.empty((n_usable, 3, 3), dtype=np.float64)
    for index in range(n_usable):
        rotations[index] = builder.rotation(
            tails[index], int(conformer[index]), float(chosen_azimuths[index])
        )
    return LeafletPlacement(
        anchors=sites,
        rotations=rotations,
        conformer=conformer,
        azimuths=chosen_azimuths,
        point_index=point_index,
        ensemble=ensemble,
        n_skipped=len(coordinates) - n_usable,
        selection_backend=backend,
    )


def relax_rigid_gpu(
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
    swap_scheme: str | None = None,
    frozen: np.ndarray | None = None,
    origin: np.ndarray | None = None,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, list]:
    """Run :func:`~polnet.sample.membranes.packing.relax_rigid` on the GPU.

    Every iteration and every swap sweep runs on the device
    (``_Engine``). The result is **not** bit-identical to the CPU
    relaxation's (float32 pair arithmetic): it meets the packing statistics
    that ``tests/unit/test_engine_packing.py`` bounds, which also pins the
    kernels' agreement with ``overlap.pair_forces`` and with the CPU
    pose update.

    Args:
        local (np.ndarray): ``(C, H, 3)`` heavy atoms per conformer about
            the phosphorus, in A.
        axes (np.ndarray): ``(C, 3)`` head-tail axis per conformer.
        conformer (np.ndarray): ``(N,)`` conformer index per lipid.
        rotations (np.ndarray): ``(N, 3, 3)`` rotation per lipid about
            its phosphorus.
        anchors (np.ndarray): ``(N, 3)`` phosphorus positions in A.
        leaflet (np.ndarray): ``(N,)`` leaflet id per lipid, ``0`` outer or
            ``1`` inner.
        geom (FieldGeometry): The leaflets' level sets and normals.
        params (PackingParams): The knobs.
        log_every (int): Iterations between two debug log lines; ``0``
            logs none.
        swap_scheme (str | None): How the sweeps batch their candidates, one
            of :data:`SWAP_SCHEMES`; :data:`SWAP_SCHEME` when ``None``.
        frozen (np.ndarray | None): ``(N,)`` bool, the ghost lipids of a
            block: they push the others and come back as they went in.
            ``None`` means no ghost.
        origin (np.ndarray | None): ``(3,)`` origin of the float32 frame of
            the pair kernels; the mean anchor when ``None``.

    Returns:
        tuple[np.ndarray, np.ndarray, np.ndarray, list]: ``(rotations,
        anchors, conformer, history)``, as ``relax_rigid`` returns them. With
        ghosts, the energy and the fractions of the history are the
        own lipids'.

    Raises:
        ValueError: If a sweep runs and ``swap_scheme`` is not one
            of :data:`SWAP_SCHEMES`.
    """
    rotations = np.array(rotations, dtype=np.float64, copy=True)
    anchors = np.array(anchors, dtype=np.float64, copy=True)
    conformer = np.array(conformer, dtype=np.int64, copy=True)
    engine = _Engine(
        local,
        axes,
        conformer,
        rotations,
        anchors,
        leaflet,
        geom,
        frozen=frozen,
        origin=origin,
    )
    logger.info(
        "Lipid packing on %s (Warp %s): %d lipids%s, hash grid %d^3.",
        engine.device.name,
        engine.wp.__version__,
        engine.n_lipids,
        (
            ""
            if engine.n_own == engine.n_lipids
            else f" ({engine.n_lipids - engine.n_own} frozen ghosts)"
        ),
        engine.grid_dim,
    )
    z_max = float(params.normal_freedom_a)
    history: list[dict] = []
    iteration = 0
    for cutoff, n_iterations in params.rc_schedule:
        for _ in range(n_iterations):
            n_swapped = 0
            swept = bool(
                params.swap_every
                and iteration >= params.swap_start
                and iteration % params.swap_every == 0
            )
            if swept:
                n_swapped = engine.sweep(params, cutoff, swap_scheme)
            engine.pose()
            energy, fractions = engine.forces(cutoff)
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
                    "lipid packing it %d r_c %.1f A: energy %.1f, heavy atoms "
                    "< 2 A %.4f, < 3 A %.4f, swapped %d",
                    iteration,
                    cutoff,
                    energy,
                    fractions[2.0],
                    fractions[3.0],
                    n_swapped,
                )
            engine.move(params)
            iteration += 1
    if z_max > 0.0 and iteration > 0:
        engine.recentre(params)
    conformer, rotations, anchors = engine.download()
    return rotations, anchors, conformer, history


def geometry_stats_gpu(
    local: np.ndarray,
    axes: np.ndarray,
    conformer: np.ndarray,
    rotations: np.ndarray,
    anchors: np.ndarray,
    leaflet: np.ndarray,
    geom: FieldGeometry,
    neighbours: int = PackingParams.neighbours,
    workers: int = -1,
    *,
    frozen: np.ndarray | None = None,
    origin: np.ndarray | None = None,
) -> dict:
    """Run the GPU twin of ``packing.geometry_stats``, with the same keys.

    Args:
        local (np.ndarray): ``(C, H, 3)`` heavy atoms per conformer about
            the phosphorus, in A.
        axes (np.ndarray): ``(C, 3)`` head-tail axis per conformer.
        conformer (np.ndarray): ``(N,)`` conformer index per lipid.
        rotations (np.ndarray): ``(N, 3, 3)`` rotation per lipid about
            its phosphorus.
        anchors (np.ndarray): ``(N, 3)`` phosphorus positions in A.
        leaflet (np.ndarray): ``(N,)`` leaflet id per lipid, ``0`` outer or
            ``1`` inner.
        geom (FieldGeometry): The leaflets' level sets and normals.
        neighbours (int): Ignored: a knob of the CPU search, accepted for
            the signature only.
        workers (int): Ignored, as ``neighbours``.
        frozen (np.ndarray | None): ``(N,)`` bool, the ghost lipids of a
            block; the statistics are then the own lipids'. ``None`` means
            no ghost.
        origin (np.ndarray | None): ``(3,)`` origin of the float32 frame of
            the pair kernels; the mean anchor when ``None``.

    Returns:
        dict: The statistics of
        :func:`~polnet.sample.membranes.packing.geometry_stats`. Only
        ``n_lipids`` when there is no lipid.
    """
    del neighbours, workers
    if len(anchors) == 0:
        return {
            "n_lipids": 0,
        }
    return _Engine(
        local,
        axes,
        conformer,
        rotations,
        anchors,
        leaflet,
        geom,
        frozen=frozen,
        origin=origin,
    ).stats()


__all__ = [
    "DEVICE",
    "SWAP_SCHEME",
    "SWAP_SCHEMES",
    "available",
    "geometry_stats_gpu",
    "relax_rigid_gpu",
    "select_in_context_gpu",
    "unavailable_reason",
]
