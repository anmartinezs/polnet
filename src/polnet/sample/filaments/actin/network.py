"""Network of branched helical fibers (actin filaments).

Defines :class:`NetHelixFiberB`, which places random branched
helical polymer chains inside a 3-D volume of interest (VOI) up to
a user-specified occupancy fraction, or one filament along each
imported path. The per-branch data record is
:class:`~polnet.sample.filaments.actin.branch.Branch`.
"""

import math
import random
from typing import Any

import numpy as np
import vtk

from .arp23.junction import assemble_junction, mother_frame
from .branch import Branch
from .ends.polarity import ACT_END_STR, END_INTERIOR
from .filament import HelixFiber, PathStepSkipped
from .params import HxParamGenBranched
from ...polymers import Monomer, Network, OverlapTolerance
from ...polymers.network import NET_TYPE_STR
from ....utils.poly import poly_diam
from ....utils.utils import points_distance


class NetHelixFiberB(Network):
    """Network of branched helical fiber polymers.

    Randomly distributes :class:`HelixFiber` chains throughout a 3-D
    VOI until a target occupancy percentage is reached; new fibers
    can optionally branch from existing ones based on a Bernoulli
    branching probability. Each branch stamps a rigid Arp2/3 complex
    at the junction (see :mod:`~polnet.sample.filaments.actin.arp23`),
    carried as the daughter polymer's mmer_id 1 monomer.

    Args:
        voi (np.ndarray): 3-D boolean/numeric VOI array.
        v_size (float): Voxel size in A.
        m_surf (vtk.vtkPolyData): Monomer reference surface.
        arp_surf (vtk.vtkPolyData): Arp2/3 complex reference
            surface, stamped once per branch junction.
        gen_hfib_params (HxParamGenBranched): Branching-aware
            stochastic parameter generator.
        occ (float): Target occupancy in [0, 100] percent.
        min_p_len (float): Persistence length in A, and its
            minimum when ``p_len_scale`` > 0; must be > 0.
        hp_len (float): Helix period length in A; must be > 0.
        mz_len (float): Monomer axial rise in A, also the
            worm-like-chain contour step; must be > 0.
        b_prop (float): Branching probability in [0, 1];
            checked each time a new polymer is placed.
        max_p_branch (int): Maximum branches per polymer;
            0 disables branching (default 0).
        over_tolerance (float | OverlapTolerance): Allowed
            surface overlap fraction (default 0). A plain float
            is coerced to a uniform :class:`OverlapTolerance`
            via :meth:`OverlapTolerance.coerce`.
        arp_tilt_std_deg (float): Standard deviation, in degrees,
            of the tilt applied to the Arp2/3 complex and its
            daughter together against the mother; <= 0 makes the
            assembly untilted (default 7.0). The branch
            angle itself is not configurable: it is the fitted
            ``BRANCH_ANGLE_DEG`` (``arp23/geom.py``).
        p_len_scale (float): Scale in A of the exponential
            spread of the per-filament persistence length
            above ``min_p_len``
            (:meth:`HxParamGenBranched.gen_persistence_length`);
            0 fixes it at ``min_p_len`` (default 0.0).
        paths (list[np.ndarray] | None): Imported
            centrelines, each ``(m, 3)`` in A in the VOI
            frame. When given, :meth:`build_network` places one
            filament along each, in order, with no random seed
            and no branching, and ``occ`` is not a target
            (default None, the random build).
        paths_file (str | None): Name of the file the paths
            came from, kept for the record summary only.
        trace_ids (list[int] | None): Index of each path in
            its source file, parallel to ``paths``; the ones of
            the placed filaments go to the record summary.
        max_tries (int): Placement attempts of the random build
            before it stops, whether or not ``occ`` is reached;
            each attempt places one filament or discards it
            (default 1000, at least 1).

    Raises:
        ValueError: If any parameter is out of range, or
            ``paths`` is combined with branching
            (``b_prop`` or ``max_p_branch`` > 0), or
            ``trace_ids`` is not parallel to ``paths``.
        TypeError: If m_surf, arp_surf, gen_hfib_params or
            over_tolerance is the wrong type.
    """

    def __init__(
        self,
        voi: np.ndarray,
        v_size: float,
        m_surf: vtk.vtkPolyData,
        arp_surf: vtk.vtkPolyData,
        gen_hfib_params: HxParamGenBranched,
        occ: float,
        min_p_len: float,
        hp_len: float,
        mz_len: float,
        b_prop: float,
        max_p_branch: int = 0,
        over_tolerance: float | OverlapTolerance = 0,
        arp_tilt_std_deg: float = 7.0,
        p_len_scale: float = 0.0,
        paths: list[np.ndarray] | None = None,
        paths_file: str | None = None,
        trace_ids: list[int] | None = None,
        max_tries: int = 1000,
    ) -> None:
        super().__init__(voi, v_size)

        if not isinstance(m_surf, vtk.vtkPolyData):
            raise TypeError("m_surf must be a vtkPolyData.")
        if not isinstance(arp_surf, vtk.vtkPolyData):
            raise TypeError("arp_surf must be a vtkPolyData.")
        if not isinstance(gen_hfib_params, HxParamGenBranched):
            raise TypeError(
                "gen_hfib_params must be a HxParamGenBranched instance."
            )
        if occ < 0 or occ > 100:
            raise ValueError("occ must be in [0, 100].")
        tolerance = OverlapTolerance.coerce(over_tolerance)
        if min_p_len <= 0 or hp_len <= 0 or mz_len <= 0:
            raise ValueError("min_p_len, hp_len, mz_len must be > 0.")
        if max_p_branch < 0:
            raise ValueError("max_p_branch must be >= 0.")
        if b_prop < 0 or b_prop > 1:
            raise ValueError("b_prop must be in [0, 1].")
        if p_len_scale < 0:
            raise ValueError("p_len_scale must be >= 0.")
        if int(max_tries) < 1:
            raise ValueError("max_tries must be >= 1.")

        self.__m_surf = m_surf
        self.__arp_surf = arp_surf
        self.__arp_diam = poly_diam(arp_surf)
        self.__gen_hfib_params = gen_hfib_params
        self.__occ = occ
        self._tolerance: OverlapTolerance = tolerance
        self.__min_p_len, self.__hp_len = min_p_len, hp_len
        self.__mz_len = mz_len
        self.__max_p_branch, self.__b_prop = max_p_branch, b_prop
        self.__p_branches: list[list[Branch]] = []
        self.__arp_tilt_std_deg = arp_tilt_std_deg
        self.__p_len_scale = p_len_scale
        self.__max_tries = int(max_tries)
        self.__tries_used: int = 0
        self.__paths: list[np.ndarray] | None = (
            None if paths is None else list(paths)
        )
        if self.__paths is not None and (b_prop > 0 or max_p_branch > 0):
            raise ValueError(
                "Imported paths carry no branch markers: b_prop and "
                "max_p_branch must be 0."
            )
        if trace_ids is not None and (
            self.__paths is None or len(trace_ids) != len(self.__paths)
        ):
            raise ValueError("trace_ids must be parallel to paths.")
        self.__paths_file = paths_file
        self.__trace_ids: list[int] | None = (
            None if trace_ids is None else list(trace_ids)
        )
        self.__placed_trace_ids: list[int] = []
        self.__path_counts = {
            "n_discarded_short": 0,
            "n_skipped_inter": 0,
            "n_skipped_voi": 0,
        }

    @property
    def tries_used(self) -> int:
        """int: Placement attempts the last random build made."""
        return self.__tries_used

    @property
    def path_summary(self) -> dict[str, Any] | None:
        """Summary of an imported-path build, for the sample record.

        None unless the network was given ``paths``. Otherwise a dict
        with ``paths_file``, ``n_paths``, ``n_placed``,
        ``n_discarded_short`` (paths that gave fewer units than the
        minimum, or were shorter than one rise), ``n_skipped_inter`` and
        ``n_skipped_voi`` (steps skipped over all the paths, discarded
        ones included), ``occupancy_percent``, and, when the paths
        carried them, ``trace_ids`` of the placed filaments, in polymer
        order. Values are plain Python types.
        """
        if self.__paths is None:
            return None
        summary = {
            "paths_file": self.__paths_file,
            "n_paths": len(self.__paths),
            "n_placed": int(self.num_pmers),
            "n_discarded_short": self.__path_counts["n_discarded_short"],
            "n_skipped_inter": self.__path_counts["n_skipped_inter"],
            "n_skipped_voi": self.__path_counts["n_skipped_voi"],
            "occupancy_percent": float(self.polymer_occupancy),
        }
        if self.__trace_ids is not None:
            summary["trace_ids"] = list(self.__placed_trace_ids)
        return summary

    def __build_from_paths(self) -> None:
        """Place one filament along each imported path, in order.

        A path shorter than one rise, or one that ends with fewer
        placed units than the network's minimum, is discarded and
        counted. Skipped steps (VOI, other polymers) are counted
        per path and summed; no occupancy target is applied.
        """
        for i, path in enumerate(self.__paths):
            try:
                fiber = HelixFiber(
                    self.__m_surf,
                    self.__min_p_len,
                    self.__hp_len,
                    self.__mz_len,
                    path=path,
                )
            except ValueError:
                self.__path_counts["n_discarded_short"] += 1
                continue
            fiber.reject_seed_if_blocked(
                self._tolerance,
                self._voi,
                self._v_size,
                net=self,
            )
            while True:
                data = fiber.gen_new_monomer(
                    self._tolerance,
                    self._voi,
                    self._v_size,
                    net=self,
                )
                if data is None:
                    break
                if isinstance(data, PathStepSkipped):
                    continue
                fiber.add_monomer(*data)
            self.__path_counts["n_skipped_inter"] += fiber.skipped_inter
            self.__path_counts["n_skipped_voi"] += fiber.skipped_voi
            if fiber.num_mmers >= self._min_nmmer:
                self.add_polymer(fiber)
                self.__p_branches.append([])
                if self.__trace_ids is not None:
                    self.__placed_trace_ids.append(int(self.__trace_ids[i]))
            else:
                self.__path_counts["n_discarded_short"] += 1

    def build_network(self) -> None:
        """Grow branched helix fibers until the occupancy target is met.

        On each iteration, randomly chooses to branch from an
        existing fiber or plant a fresh fiber at a random VOI
        location. Continues until the occupancy reaches ``occ`` or
        ``max_tries`` attempts are used.

        With imported ``paths`` the build is instead deterministic:
        one filament per path and the occupancy target is ignored.
        """

        if self.__paths is not None:
            self.__build_from_paths()
            return

        tries_count = 0

        while self._pl_occ < self.__occ and tries_count < self.__max_tries:
            tries_count += 1
            self.__tries_used = tries_count

            max_length = (
                math.sqrt(
                    self._voi.shape[0] ** 2
                    + self._voi.shape[1] ** 2
                    + self._voi.shape[2] ** 2
                )
                * self._v_size
            )
            p_len = self.__gen_hfib_params.gen_persistence_length(
                self.__min_p_len, self.__p_len_scale
            )
            branch = None
            if (self.__max_p_branch > 0) and self.__gen_hfib_params.gen_branch(
                self.__b_prop
            ):
                branch = self.__gen_random_branch()
            pre_mmer, pre_mmer_rtq, az0 = None, None, 0.0
            if branch is None:
                p0 = np.asarray(
                    (
                        self._voi.shape[0] * self._v_size * random.random(),
                        self._voi.shape[1] * self._v_size * random.random(),
                        self._voi.shape[2] * self._v_size * random.random(),
                    )
                )
                vz, rot_rand = (0.0, 0.0, 1.0), True
            else:
                p0, vz, az0, arp_r, arp_q = self.__gen_branch_seed(branch)
                rot_rand = False
                pre_mmer = Monomer(self.__arp_surf, self.__arp_diam)
                pre_mmer.rotate_q(arp_q)
                pre_mmer.translate(arp_r)
                # The complex takes part in collision: test it against
                # the VOI here, because it cannot be tested where the
                # rest of the chain is. HelixFiber places it through
                # add_monomer inside __init__, before the growth loop
                # reaches gen_new_monomer, and __init__ takes no voi
                # to test against. Inter-polymer tests stay exempt: a
                # daughter is in contact with its mother by
                # definition, which is what the branch= mechanism in
                # gen_new_monomer already handles.
                if pre_mmer.overlap_voi(
                    self._voi,
                    self._v_size,
                    over_tolerance=self._tolerance.boundary,
                ):
                    continue
                pre_mmer_rtq = (arp_r, vz, arp_q)
            hold_polymer = HelixFiber(
                self.__m_surf,
                p_len,
                self.__hp_len,
                self.__mz_len,
                p0,
                vz=vz,
                rot_rand=rot_rand,
                az0=az0,
                pre_mmer=pre_mmer,
                pre_mmer_rtq=pre_mmer_rtq,
            )

            not_finished = True
            while (hold_polymer.total_len < max_length) and not_finished:
                monomer_data = hold_polymer.gen_new_monomer(
                    self._tolerance,
                    self._voi,
                    self._v_size,
                    net=self,
                    branch=branch,
                )
                if monomer_data is None:
                    not_finished = False
                else:
                    new_len = points_distance(
                        monomer_data[0], hold_polymer.tail_point
                    )
                    if hold_polymer.total_len + new_len < max_length:
                        hold_polymer.add_monomer(
                            monomer_data[0],
                            monomer_data[1],
                            monomer_data[2],
                            monomer_data[3],
                        )
                    else:
                        not_finished = False

            # Updating polymer
            if hold_polymer.num_mmers >= self._min_nmmer:
                if branch is not None:
                    self.add_polymer(hold_polymer)
                    self.__p_branches.append([])
                    self.__add_branch(branch)
                else:
                    self.add_polymer(hold_polymer)
                    self.__p_branches.append([])

    @property
    def branch_list(self) -> list[Branch]:
        """All the branches of the network, flattened over the polymers."""
        hold_list = []
        for bl in self.__p_branches:
            for b in bl:
                hold_list.append(b)
        return hold_list

    def get_skel(
        self,
        add_verts: bool = True,
        add_lines: bool = True,
        verts_rad: float = 0,
    ) -> vtk.vtkPolyData:
        """Build a skeleton with polymer lines and branch points.

        Polymer lines are annotated with ``NET_TYPE_STR`` = 1 and
        branch vertices with ``NET_TYPE_STR`` = 2.

        The skeleton also carries a point-data int array named
        ``ACT_END_STR`` (``"act_end"``): 0 interior, 1 barbed
        terminus, 2 free pointed terminus, 3 pointed terminus
        occupied by an Arp2/3 complex (see
        :mod:`~polnet.sample.filaments.actin.ends.polarity`). The
        points of each polymer line run from the pointed to the
        barbed end, so the label at a line's first point is 2 or 3
        and at its last point is 1. The array holds one label per
        monomer when ``verts_rad <= 0``. A positive ``verts_rad``
        glyphs each vertex as a sphere, which changes the point
        count, so every point is labelled ``END_INTERIOR`` instead.
        The branch vertices get the same array, all ``END_INTERIOR``,
        because ``vtkAppendPolyData`` drops an array that is not on
        every input. The merge with non-actin skeletons at the
        sample level goes through
        :func:`~polnet.utils.poly.merge_polys`, which pads the points
        of the other components with ``MERGE_FILL_INT`` (-1), so -1
        marks a point that is not an actin point.

        Args:
            add_verts (bool): Include vertex glyphs (default True).
            add_lines (bool): Include connecting lines (default True).
            verts_rad (float): Sphere radius for vertex glyphs
                (default 0).

        Returns:
            vtk.vtkPolyData: Combined skeleton dataset; empty if the network
            has no polymer.
        """
        if len(self._pl) == 0:
            return vtk.vtkPolyData()

        app_flt_l, app_flt_v, app_flt = (
            vtk.vtkAppendPolyData(),
            vtk.vtkAppendPolyData(),
            vtk.vtkAppendPolyData(),
        )

        p_type_l = vtk.vtkIntArray()
        p_type_l.SetName(NET_TYPE_STR)
        p_type_l.SetNumberOfComponents(1)
        for pol in self._pl:
            app_flt_l.AddInputData(
                pol.get_skel(add_verts, add_lines, verts_rad)
            )
        app_flt_l.Update()
        out_vtp_l = app_flt_l.GetOutput()
        for _ in range(out_vtp_l.GetNumberOfCells()):
            p_type_l.InsertNextTuple((1,))
        out_vtp_l.GetCellData().AddArray(p_type_l)

        p_end_l = vtk.vtkIntArray()
        p_end_l.SetName(ACT_END_STR)
        p_end_l.SetNumberOfComponents(1)
        if verts_rad <= 0:
            end_labels = np.concatenate([pol.end_labels() for pol in self._pl])
            if len(end_labels) != out_vtp_l.GetNumberOfPoints():
                raise RuntimeError(
                    f"The skeleton has {out_vtp_l.GetNumberOfPoints()} "
                    f"points and the polymers give {len(end_labels)} "
                    "end labels."
                )
            for label in end_labels:
                p_end_l.InsertNextTuple((int(label),))
        else:
            for _ in range(out_vtp_l.GetNumberOfPoints()):
                p_end_l.InsertNextTuple((END_INTERIOR,))
        out_vtp_l.GetPointData().AddArray(p_end_l)

        p_type_v = vtk.vtkIntArray()
        p_type_v.SetName(NET_TYPE_STR)
        p_type_v.SetNumberOfComponents(1)
        for _, branch in enumerate(self.branch_list):
            app_flt_v.AddInputData(branch.get_vtp())
        app_flt_v.Update()
        out_vtp_v = app_flt_v.GetOutput()
        for _ in range(out_vtp_v.GetNumberOfCells()):
            p_type_v.InsertNextTuple((2,))
        out_vtp_v.GetCellData().AddArray(p_type_v)

        p_end_v = vtk.vtkIntArray()
        p_end_v.SetName(ACT_END_STR)
        p_end_v.SetNumberOfComponents(1)
        for _ in range(out_vtp_v.GetNumberOfPoints()):
            p_end_v.InsertNextTuple((END_INTERIOR,))
        out_vtp_v.GetPointData().AddArray(p_end_v)

        app_flt.AddInputData(out_vtp_l)
        app_flt.AddInputData(out_vtp_v)
        app_flt.Update()

        return app_flt.GetOutput()

    def get_branches_vtp(
        self, shape_vtp: vtk.vtkPolyData | None = None
    ) -> vtk.vtkPolyData:
        """Build a vtkPolyData with one glyph per branch.

        A public visualisation utility: the dataset holds one copy
        of ``shape_vtp``, or one vertex, at every branch point, to
        display where the network branches.

        Args:
            shape_vtp (vtk.vtkPolyData | None): Glyph shape to
                place at each branch; None (default) uses a single
                point vertex.

        Returns:
            vtk.vtkPolyData: Dataset with branch glyphs.
        """

        app_flt = vtk.vtkAppendPolyData()

        for branch in self.branch_list:
            app_flt.AddInputData(branch.get_vtp(shape_vtp))
        app_flt.Update()

        return app_flt.GetOutput()

    def __gen_random_branch(self) -> Branch | None:
        """Draw a random branch site from an existing polymer.

        Selects a polymer weighted by monomer count, picks a
        random actin subunit of it, and returns a new
        :class:`Branch` only if the site does not overlap an
        existing branch. Returns None if no valid site is found.

        On a daughter polymer row 0 is the Arp2/3 complex
        (:attr:`HelixFiber.first_actin` is 1), so the site is drawn
        from ``[first_actin, num_monomers - 1]``: a complex is not
        an actin subunit and cannot host a second junction.

        Returns:
            Branch | None: New branch object, or None.
        """

        count, branch = 0, None
        while (count < len(self._pl)) and (branch is None):
            hold_pid = random.choices(
                range(0, len(self._pl)),
                weights=self._pl_nmmers,
            )[0]
            if len(self.__p_branches[hold_pid]) < self.__max_p_branch:
                hold_pol = self._pl[hold_pid]
                hold_mid = random.randint(
                    hold_pol.first_actin, hold_pol.num_monomers - 1
                )
                hold_m = hold_pol.get_monomer(hold_mid)
                found = True
                # NOTE: this loop must not bind `branch`; doing so
                # would leave a stale, already-registered Branch as
                # the return value when `found` is False.
                for hold_b in self.__p_branches[hold_pid]:
                    if (
                        points_distance(hold_m.center_mass, hold_b.point)
                        <= 2 * hold_m.diameter
                    ):
                        found = False
                        break
                if found:
                    # anchor/frame: the on-axis point and world
                    # matrix of the mother subunit's own canonical
                    # frame S. anchor must be the on-axis
                    # get_mmer_center, NOT hold_m.center_mass
                    # (Branch.point) -- that is the surface centroid,
                    # ~15.8 A off the helical axis.
                    anchor = hold_pol.get_mmer_center(hold_mid)
                    frame = mother_frame(hold_pol.get_mmer_rotation(hold_mid))
                    branch = Branch(
                        hold_m.center_mass,
                        hold_pid,
                        hold_mid,
                        anchor=anchor,
                        frame=frame,
                    )
            count += 1

        return branch

    def __gen_branch_seed(
        self, branch: Branch
    ) -> tuple[np.ndarray, np.ndarray, float, np.ndarray, np.ndarray]:
        """Draw the assembly tilt and assemble the Arp2/3 junction.

        The two random draws, the tilt magnitude and its axis
        azimuth within the mother subunit's equatorial plane, are
        made here, in that order. The placement of the Arp2/3
        complex and of the daughter's third-subunit seed from the
        7TPT-fitted pose is :func:`assemble_junction` in
        :mod:`.arp23.junction`.

        Args:
            branch (Branch): Branch site to seed from; carries the
                on-axis anchor and world frame set by
                __gen_random_branch.

        Returns:
            tuple[np.ndarray, np.ndarray, float, np.ndarray, np.ndarray]:
            ``(p_seed, v_seed, az0, arp_r, arp_q)`` -- the daughter's seed
            coordinate and growth direction, the fiber's initial azimuthal
            state, and the Arp2/3 complex's world translation and rotation
            quaternion.
        """
        delta = self.__gen_hfib_params.gen_arp_tilt_angle(
            self.__arp_tilt_std_deg
        )
        phi = random.uniform(0.0, 2.0 * math.pi)

        pose = assemble_junction(branch.anchor, branch.frame, delta, phi)

        return pose.seed_p, pose.seed_v, pose.az0, pose.arp_r, pose.arp_q

    def __add_branch(self, branch: Branch) -> None:
        """Register a branch into the per-polymer branch registry.

        The polymer that grows from the branch is the last one added
        to the network.

        Args:
            branch (Branch): Branch object recording the source
                polymer and monomer indices.
        """
        branch.set_t_pmer(len(self._pl) - 1)
        self.__p_branches[branch.s_pmer_id].append(branch)
