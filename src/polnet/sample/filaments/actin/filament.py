"""Helical flexible fiber polymer model.

Defines :class:`HelixFiber`, a
:class:`~polnet.sample.polymers.Polymer` subclass that models a
random worm-like chain (WLC) with a helical placement recurrence, or
a filament along an imported path. It composes :mod:`.centreline`
(the tangent walk) and :mod:`.frames` (the placement recurrence); it
owns only the steric acceptance and the
:class:`~polnet.sample.polymers.Polymer` bookkeeping. The module also
defines :data:`PathStepSkipped`, the outcome of a skipped path step.

The reference of the seed and of every later step is
parallel-transported (:func:`.frames.transport_quat`), not
re-derived from the world frame at each step, so the helical spin
about the tangent does not pick up a spin from the walk itself.
"""

from collections import namedtuple
from collections.abc import Sequence
from typing import TYPE_CHECKING

import numpy as np

from . import frames
from .centreline import (
    PathTangent,
    WLCParams,
    WLCTangent,
    resample_polyline,
)
from .ends.polarity import end_labels, end_sites
from ...polymers import (
    Monomer,
    OverlapTolerance,
    Polymer,
)
from ....utils.affine import (
    angle_axis_to_quat,
    quat_mult,
    quat_two_vectors,
    rot_to_quat,
    rot_vect_quat,
    vect_to_zmat,
    wrap_angle,
)
from ....utils.utils import (
    gen_uni_s2_sample,
    points_distance,
)

if TYPE_CHECKING:  # annotations only
    import numpy.typing as npt
    import vtk

    from .branch import Branch
    from .ends.polarity import EndSite
    from ...polymers import Network

_Z = np.asarray((0.0, 0.0, 1.0))

#: Outcome of a path-mode step that was skipped (``reason`` is
#: ``"voi"`` or ``"inter"``); returned by
#: :meth:`HelixFiber.gen_new_monomer` instead of ``None``, which in
#: path mode means the end of the path.
PathStepSkipped = namedtuple("PathStepSkipped", ["reason"])


class HelixFiber(Polymer):
    """Random flexible helical fiber polymer.

    Models a worm-like chain (WLC): the tangent turns by a random
    angle about a uniformly random axis perpendicular to itself at
    every step (:mod:`.centreline`), and each unit's orientation is
    obtained by spinning a parallel-transported reference by the
    helical azimuthal step (:mod:`.frames`). With an imported path
    the tangents are read off the path instead.

    Attributes:
        skipped_inter (int): Path steps skipped because the unit
            overlapped another polymer or this one.
        skipped_voi (int): Path steps skipped because the unit left
            the VOI.

    Args:
        m_surf (vtk.vtkPolyData): Monomer reference surface.
        p_length (float): Persistence length (bending
            stiffness) in A; must be > 0.
        hp_length (float): Helix period length in A: distance
            along the chain axis for one full 360 deg azimuthal
            rotation; must be > 0.
        mz_length (float): Axial rise per monomer in A, also the
            worm-like-chain contour step; must be > 0.
        p0 (npt.ArrayLike): Seed 3-D coordinate in A
            (default origin).
        vz (Sequence[float] | np.ndarray): Reference z-axis direction
            (default (0, 0, 1)).
        rot_rand (bool): If True (default), the seed
            orientation is drawn randomly; otherwise aligned
            to vz.
        az0 (float): Initial value of the internal azimuthal
            state (default 0.0); a branch daughter gets it from
            the Arp2/3 junction, so that the seed monomer's
            radial direction matches the fitted junction
            geometry (see ``NetHelixFiberB``).
        pre_mmer (Monomer | None): An already placed monomer
            to prepend before the fiber's own seed monomer
            (default None); it carries the daughter's Arp2/3
            complex, with ``mmer_id`` 1, and the actin seed
            that follows has ``mmer_id`` 0.
        pre_mmer_rtq (tuple, optional): ``(r, t, q)`` placement
            data for pre_mmer, required when pre_mmer is given.
        path (npt.ArrayLike | None): Imported centreline,
            shape ``(m, 3)``, in A. When given, the
            polyline is resampled at ``mz_length``, the seed is
            its first resampled point and tangent (``p0``, ``vz``
            and ``rot_rand`` are ignored), the walk is a
            :class:`~.centreline.PathTangent`, and
            :meth:`gen_new_monomer` places each unit on the
            path (default None, the worm-like chain).

    Raises:
        ValueError: If any length parameter is out of range,
            ``vz`` or ``p0`` does not have exactly 3 elements,
            ``path`` is not an ``(m, 3)`` array with ``m >= 2``
            or is shorter than one axial rise, or ``m_surf`` has
            no extent.
        TypeError: If ``pre_mmer`` is given without
            ``pre_mmer_rtq``.
    """

    def __init__(
        self,
        m_surf: "vtk.vtkPolyData",
        p_length: float,
        hp_length: float,
        mz_length: float,
        p0: "npt.ArrayLike" = (0, 0, 0),
        vz: Sequence[float] | np.ndarray = (0, 0, 1),
        rot_rand: bool = True,
        az0: float = 0.0,
        pre_mmer: Monomer | None = None,
        pre_mmer_rtq: (
            tuple["npt.ArrayLike", "npt.ArrayLike", "npt.ArrayLike"] | None
        ) = None,
        path: "npt.ArrayLike | None" = None,
    ) -> None:
        super().__init__(m_surf)
        if p_length <= 0 or hp_length <= 0 or mz_length <= 0:
            raise ValueError("p_length, hp_length, mz_length must be > 0.")
        self.__hp, self.__mz_length = hp_length, mz_length
        self.__hp_astep = frames.spin_step_deg(self.__mz_length, self.__hp)
        self.__wlc_params = WLCParams(step=mz_length, p_len=p_length)
        self.__path_pts: np.ndarray | None = None
        self.skipped_inter: int = 0
        self.skipped_voi: int = 0
        if path is not None:
            self.__path_pts = resample_polyline(path, mz_length)
            p0 = self.__path_pts[0]
            vz = self.__path_pts[1] - self.__path_pts[0]
            rot_rand = False
        if not hasattr(vz, "__len__") or len(vz) != 3:
            raise ValueError("vz must have exactly 3 elements.")
        self.__vz = np.asarray(vz, dtype=float)
        # Curve state member variables
        self.__za: float = az0
        self.__walk: WLCTangent | PathTangent | None = None
        # first_actin: row index of this fiber's first actin subunit.
        # pre_mmer lands at row 0 (mmer_id 1, the Arp2/3 complex),
        # pushing the actin seed to row 1; without it the seed itself
        # is row 0.
        self.__first_actin: int = 1 if pre_mmer is not None else 0
        if pre_mmer is not None:
            # Must run before set_reference: it lands at index 0 so
            # the actin seed set_reference places next lands at
            # index 1, and gen_new_monomer's self._r[-1] keeps
            # reading the actin chain's own tail, not the complex.
            r, t, q = pre_mmer_rtq
            self.add_monomer(
                np.asarray(r),
                np.asarray(t),
                np.asarray(q),
                pre_mmer,
                mmer_id=1,
                code="arp23",
            )
        self.set_reference(np.asarray(p0), self.__vz, rot_rand=rot_rand)

    @property
    def first_actin(self) -> int:
        """Row index of this fiber's first actin subunit.

        0 for a seeded filament; 1 for a branch daughter, whose row
        0 is the Arp2/3 complex prepended via ``pre_mmer``.
        """
        return self.__first_actin

    @property
    def barbed_site(self) -> "EndSite":
        """This fiber's barbed end site (growth head).

        The last row's placed frame; never occupied.
        """
        barbed, _ = end_sites(
            np.asarray(self._r), np.asarray(self._q), self.__first_actin
        )
        return barbed

    @property
    def pointed_site(self) -> "EndSite":
        """This fiber's pointed end site (seed).

        Row ``first_actin``'s placed frame; occupied when this fiber is
        a branch daughter (its pointed end is the Arp2/3 complex's
        dock).
        """
        _, pointed = end_sites(
            np.asarray(self._r), np.asarray(self._q), self.__first_actin
        )
        return pointed

    def end_labels(self) -> np.ndarray:
        """Per-row polarity labels for this fiber's monomers.

        Returns:
            np.ndarray: int32 array, one label per row in placement order; see
            :func:`~.ends.polarity.end_labels`.
        """
        return end_labels(self.num_mmers, self.__first_actin)

    def set_reference(
        self,
        p0: Sequence[float] | np.ndarray = (0.0, 0.0, 0.0),
        vz: "npt.ArrayLike" = (0.0, 0.0, 1.0),
        rot_rand: bool = True,
    ) -> None:
        """Start a new walk at a seed position and place the seed.

        The seed reference quaternion is random (a uniform direction
        with a uniform roll about it) when ``rot_rand`` is True, or
        aligned onto ``vz`` when False. A new walk starts from the
        image of local +z under it (a
        :class:`~.centreline.PathTangent` in path mode), and the seed
        monomer is placed by spinning the reference
        (:func:`.frames.spin_frame`). Monomers already placed are
        kept.

        Args:
            p0 (Sequence[float] | np.ndarray): Seed 3-D coordinate
                (default origin).
            vz (npt.ArrayLike): Growth direction for the seed monomer
                (default (0, 0, 1)); used only when rot_rand is
                False.
            rot_rand (bool): If True (default), seed orientation
                is random; otherwise the fiber grows along vz.

        Raises:
            ValueError: If ``p0`` does not have exactly 3 elements.
        """
        if not hasattr(p0, "__len__") or len(p0) != 3:
            raise ValueError("p0 must have exactly 3 elements.")
        self._p = np.asarray(p0)
        if rot_rand:
            t0 = gen_uni_s2_sample(np.asarray((0.0, 0.0, 0.0)), 1.0)
            q_ref0 = quat_two_vectors(_Z, t0)
            psi = np.random.uniform(0.0, 360.0)
            q_ref0 = quat_mult(
                q_ref0, angle_axis_to_quat(psi, t0[0], t0[1], t0[2])
            )
        else:
            q_ref0 = rot_to_quat(
                vect_to_zmat(np.asarray(vz, dtype=float), mode="passive")
            )
        t0 = rot_vect_quat(_Z, q_ref0)
        if self.__path_pts is not None:
            self.__walk = PathTangent(self.__path_pts, q_ref0)
        else:
            self.__walk = WLCTangent(self.__wlc_params, t0, q_ref0)
        t = t0 * self.__mz_length
        hold_q = frames.spin_frame(q_ref0, t0, self.__za)
        hold_monomer = Monomer(self._m_surf, self._m_diam)
        hold_monomer.rotate_q(hold_q)
        hold_monomer.translate(p0)
        self.add_monomer(p0, t, hold_q, hold_monomer)

    def gen_new_monomer(  # type: ignore[override]
        self,
        over_tolerance: float | OverlapTolerance = 0,
        voi: np.ndarray | None = None,
        v_size: float = 1,
        net: "Network | None" = None,
        branch: "Branch | None" = None,
        max_dist: float | None = None,
    ) -> (
        tuple[np.ndarray, np.ndarray, np.ndarray, Monomer]
        | PathStepSkipped
        | None
    ):
        """Advance the fiber by one monomer step.

        Draws the next worm-like-chain tangent
        (:meth:`~.centreline.WLCTangent.advance`), transports the
        reference frame onto it, and spins that reference by the
        helical azimuthal step to place the candidate monomer. The
        attempt fails if the candidate would overlap an existing
        monomer, leave the VOI, or collide with other polymers in
        ``net``. With an imported path (``path`` given to the
        constructor) the walk advances along the path instead and
        the candidate sits at the next resampled point.

        Args:
            over_tolerance (float | OverlapTolerance): Allowed
                overlap fraction (default 0). A plain float is
                coerced to a uniform :class:`OverlapTolerance` via
                :meth:`OverlapTolerance.coerce`; ``.boundary``,
                ``.intra`` and ``.inter`` are routed to the VOI,
                same-polymer and other-polymer tests respectively.
            voi (np.ndarray | None): Boolean VOI mask.
            v_size (float): VOI voxel size in A
                (default 1).
            net (Network | None): Polymer network to avoid;
                None disables inter-polymer collision checking.
            branch (Branch | None): Branch the fiber grows from;
                a candidate within one monomer diameter of its point
                skips the same-polymer and network collision tests.
            max_dist (float | None): Maximum inter-centre
                distance for network collision; None (default)
                takes 1.2 times the monomer diameter.

        Returns:
            tuple[np.ndarray, np.ndarray, np.ndarray, Monomer] |
            PathStepSkipped | None: A 4-tuple (r, t, q, monomer) on success; in
            random-walk mode ``None`` if placement failed; in path mode
            ``None`` at the end of the path and a :class:`PathStepSkipped` for
            a skipped step.
        """

        tolerance = OverlapTolerance.coerce(over_tolerance)

        hold_m = Monomer(self._m_surf, self._m_diam)

        if self.__path_pts is not None:
            return self.__gen_path_monomer(
                hold_m, tolerance, voi, v_size, net, max_dist
            )

        t_unit = self.__walk.advance()
        t = t_unit * self.__mz_length
        self.__za = wrap_angle(self.__za + self.__hp_astep)
        hold_q = frames.spin_frame(self.__walk.q_ref, t_unit, self.__za)
        hold_m.rotate_q(hold_q)

        hold_r = self._r[-1]
        r = hold_r + t
        hold_m.translate(r)

        if voi is not None:
            if hold_m.overlap_voi(
                voi, v_size, over_tolerance=tolerance.boundary
            ):
                return None
        if branch is None:
            if self.overlap_polymer(hold_m, over_tolerance=tolerance.intra):
                return None
            if net is not None:
                if hold_m.overlap_net(
                    net, over_tolerance=tolerance.inter, max_dist=max_dist
                ):
                    return None
        else:
            branch_dst = points_distance(branch.point, hold_m.center_mass)
            if branch_dst > hold_m.diameter:
                if self.overlap_polymer(
                    hold_m, over_tolerance=tolerance.intra
                ):
                    return None
                if net is not None:
                    if hold_m.overlap_net(
                        net, over_tolerance=tolerance.inter, max_dist=max_dist
                    ):
                        return None

        return r, t, hold_q, hold_m

    def reject_seed_if_blocked(
        self,
        over_tolerance: float | OverlapTolerance = 0,
        voi: np.ndarray | None = None,
        v_size: float = 1,
        net: "Network | None" = None,
        max_dist: float | None = None,
    ) -> bool:
        """Drop the seed of a path fiber if it collides or leaves the VOI.

        The constructor places the seed without testing it. A path
        that starts on or beyond the VOI face needs the same test as
        every later step, so the network calls this right after
        construction. A blocked seed is removed and counted as a
        skipped step.

        Args:
            over_tolerance (float | OverlapTolerance): As in
                :meth:`gen_new_monomer`.
            voi (np.ndarray | None): Boolean VOI mask.
            v_size (float): VOI voxel size in A.
            net (Network | None): Polymer network to avoid.
            max_dist (float | None): Maximum inter-centre
                distance for network collision.

        Returns:
            bool: True if the seed was kept, False if it was removed.

        Raises:
            ValueError: If the fiber is not in path mode.
        """
        if self.__path_pts is None:
            raise ValueError("reject_seed_if_blocked needs a path fiber.")
        tolerance = OverlapTolerance.coerce(over_tolerance)
        seed = self._m[-1]
        reason = self.__collision(
            seed, tolerance, voi, v_size, net, max_dist, intra=False
        )
        if reason is None:
            return True
        self._m.pop()
        self._r.pop()
        self._t.pop()
        self._q.pop()
        self._ids.pop()
        self._codes.pop()
        self._t_length = 0
        self.__count_skip(reason)
        return False

    def __count_skip(self, reason: str) -> None:
        """Increment the counter of a skipped path step."""
        if reason == "voi":
            self.skipped_voi += 1
        else:
            self.skipped_inter += 1

    def __collision(
        self,
        hold_m: Monomer,
        tolerance: OverlapTolerance,
        voi: np.ndarray | None,
        v_size: float,
        net: "Network | None",
        max_dist: float | None,
        intra: bool = True,
    ) -> str | None:
        """Path-mode acceptance test of a candidate unit.

        Returns:
            str | None: ``"voi"`` if it leaves the VOI, ``"inter"`` if it
            overlaps another polymer or, past the interdigitation floor, this
            one; None if accepted.
        """
        if voi is not None:
            if hold_m.overlap_voi(
                voi, v_size, over_tolerance=tolerance.boundary
            ):
                return "voi"
        if intra:
            if self.overlap_polymer(hold_m, over_tolerance=tolerance.intra):
                return "inter"
        if net is not None:
            if hold_m.overlap_net(
                net, over_tolerance=tolerance.inter, max_dist=max_dist
            ):
                return "inter"
        return None

    def __gen_path_monomer(
        self,
        hold_m: Monomer,
        tolerance: OverlapTolerance,
        voi: np.ndarray | None,
        v_size: float,
        net: "Network | None",
        max_dist: float | None,
    ) -> (
        tuple[np.ndarray, np.ndarray, np.ndarray, Monomer]
        | PathStepSkipped
        | None
    ):
        """Path-mode step: the candidate sits on the next path point.

        The walk and the helical azimuth advance whether or not the
        candidate is accepted, so a skipped step does not shift the
        rest of the filament.

        Returns:
            tuple[np.ndarray, np.ndarray, np.ndarray, Monomer] |
            PathStepSkipped | None: ``(r, t, q, monomer)`` on success, ``None``
            after the last path point, a :class:`PathStepSkipped` (``reason``
            ``"voi"`` or ``"inter"``) if the candidate was rejected; the
            matching counter, ``skipped_voi`` or ``skipped_inter``, is
            incremented.
        """
        try:
            t_unit = self.__walk.advance()
        except StopIteration:
            return None
        t = t_unit * self.__mz_length
        self.__za = wrap_angle(self.__za + self.__hp_astep)
        hold_q = frames.spin_frame(self.__walk.q_ref, t_unit, self.__za)
        hold_m.rotate_q(hold_q)
        r = np.array(self.__walk.point, dtype=float)
        hold_m.translate(r)
        reason = self.__collision(
            hold_m, tolerance, voi, v_size, net, max_dist
        )
        if reason is not None:
            self.__count_skip(reason)
            return PathStepSkipped(reason)
        return r, t, hold_q, hold_m
