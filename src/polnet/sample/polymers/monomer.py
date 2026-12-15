"""Single polymer repeat unit with VTK surface geometry.

Defines :class:`Monomer`, which wraps a vtkPolyData surface,
applies and records rigid transforms (rotation, translation), tests
overlap against the VOI, another monomer or a network, and stamps
its sub-volume into a tomogram; and ``MB_DOMAIN_FIELD_STR``, the name
of the point array that marks membrane-domain vertices.
"""

from collections.abc import Sequence
from typing import TYPE_CHECKING

import numpy as np
import vtk

from ...utils.affine import (
    poly_rotate_wxyz,
    poly_translate,
    quat_to_angle_axis,
    rot_vect_quat,
    tomo_rotate,
    vect_rotate,
)
from ...utils.poly import (
    poly_center_mass,
    poly_diam,
    poly_volume,
)
from ...utils.utils import (
    insert_svol_tomo,
    points_distance,
    poly_recorded_volume,
    VTK_RAY_TOLERANCE,
)

if TYPE_CHECKING:  # annotations only: network imports this module
    from .network import Network

MB_DOMAIN_FIELD_STR = "mb_domain"


class Monomer:
    """One repeat unit of a polymer: a surface and the moves applied to it.

    Holds a deep copy of the reference surface, moves it rigidly
    (:meth:`rotate_q`, :meth:`translate`) and queues every move in
    :attr:`trans_list`, so that the same pose can be replayed on the
    unit's sub-volume (:meth:`insert_density_svol`). A move replaces
    :attr:`vtp` by a new object, and :attr:`center_mass` too except in a
    rotation by a quaternion whose imaginary part is zero, which leaves
    the centre the same object with its value unchanged; so one kept by
    a caller stays as it was when read. The centre is the mean of the
    surface vertices at construction and is moved with the surface.

    :attr:`vol` is fixed at construction and is the same in every pose.
    It is ``vol`` when given; otherwise the value recorded on ``m_surf``
    as the field data ``enclosed_volume``
    (:func:`~polnet.utils.utils.poly_recorded_volume`). That record is
    made by :func:`~polnet.utils.poly.poly_decimate`, which measures the
    closed surface it is given before decimating it, and is rescaled by
    :func:`~polnet.utils.affine.poly_scale`: it is not the volume of
    :attr:`vtp`, the decimated surface the overlap tests use. A surface
    with no record, such as one that did not go through
    ``poly_decimate`` or that entered it open and unrecorded, leaves the
    monomer without a fixed value: every read of :attr:`vol` then
    measures :attr:`vtp` as it stands
    (:func:`~polnet.utils.poly.poly_volume`), which is the enclosed
    volume only if that surface is closed and, on an open one, changes
    with the pose. The monomer never checks that its surface is closed
    and raises nothing for an open one.

    :attr:`area` is ``pi * d**2 / 4`` with ``d`` the ``poly_diam`` of the
    surface, measured at each read; it does not use ``diam``.

    Args:
        m_surf (vtk.vtkPolyData): Reference surface. It is copied: the
            monomer's moves do not reach it.
        diam (float): Monomer diameter in A, above 0. It is not measured
            on ``m_surf``; the overlap tests use it as the distance
            between centres within which they look.
        vol (float | None): Volume the monomer encloses, 0 or more, in
            the cubed length unit of ``m_surf``. ``None`` (the default)
            takes the volume recorded on ``m_surf``.

    Raises:
        TypeError: If ``m_surf`` is not a ``vtkPolyData``.
        ValueError: If ``diam`` is 0 or negative, or if ``vol`` is given
            and negative.
    """

    def __init__(
        self, m_surf: vtk.vtkPolyData, diam: float, vol: float | None = None
    ) -> None:
        if not isinstance(m_surf, vtk.vtkPolyData):
            raise TypeError("m_surf must be a vtkPolyData instance.")
        if diam <= 0:
            raise ValueError("diam must be greater than 0.")
        if vol is None:
            vol = poly_recorded_volume(m_surf)
        elif vol < 0:
            raise ValueError("vol must be greater than or equal to 0.")
        self.__vol = None if vol is None else float(vol)
        self.__m_surf = vtk.vtkPolyData()
        self.__m_surf.DeepCopy(m_surf)
        self.__diam = diam
        # Bounding box as (xmin, xmax, ymin, ymax, zmin, zmax).
        self.__bounds = np.zeros(shape=6)
        self.compute_bounds()
        # Centroid cached and maintained analytically under rigid
        # transforms to avoid repeated vtkCenterOfMass recomputation.
        self.__center_mass = np.asarray(
            poly_center_mass(self.__m_surf), dtype=float
        )
        # Ordered transformation queue, each entry is a 2-tuple
        # (str in ['t', 'r'], transform value in [vector, quaternion])
        self.__trans: list[tuple] = []

    @property
    def vtp(self) -> vtk.vtkPolyData:
        """The surface as it stands now; the object itself, not a copy."""
        return self.__m_surf

    @property
    def center_mass(self) -> np.ndarray:
        """Centre of the surface, ``(3,)``; to be read, not written to."""
        return self.__center_mass

    @property
    def diameter(self) -> float:
        """The diameter given at construction, in A."""
        return self.__diam

    @property
    def trans_list(self) -> list[tuple[str, np.ndarray]]:
        """The queue of moves, ``("r", q)`` or ``("t", t_v)``, in order."""
        return self.__trans

    def compute_bounds(self) -> None:
        """Recompute the axis-aligned bounding box from the surface."""
        arr = self.__m_surf.GetPoints().GetData()
        self.__bounds[0], self.__bounds[1] = arr.GetRange(0)
        self.__bounds[2], self.__bounds[3] = arr.GetRange(1)
        self.__bounds[4], self.__bounds[5] = arr.GetRange(2)

    def rotate_q(self, q: np.ndarray) -> None:
        """Rotate the monomer about the origin by a quaternion.

        The surface is replaced by its rotated copy, the bounding box and
        the centre follow, and ``("r", q)`` joins :attr:`trans_list`.

        Args:
            q (np.ndarray): ``(4,)`` rotation quaternion ``(w, x, y, z)``.
                It is queued as given, not copied, and the replay of
                :meth:`insert_density_svol` normalises it in place,
                which takes a float array.
        """
        w, v_axis = quat_to_angle_axis(q[0], q[1], q[2], q[3])
        self.__m_surf = poly_rotate_wxyz(
            self.__m_surf, w, v_axis[0], v_axis[1], v_axis[2]
        )
        self.compute_bounds()
        self.__center_mass = np.asarray(
            rot_vect_quat(self.__center_mass, q), dtype=float
        )
        self.__trans.append(("r", q))

    def translate(self, t_v: np.ndarray) -> None:
        """Translate the monomer.

        The surface is replaced by its translated copy, the bounding box
        and the centre follow, and ``("t", t_v)`` joins :attr:`trans_list`.

        Args:
            t_v (np.ndarray): ``(3,)`` translation, in the length unit of
                the surface (A). It is queued as given, not copied; the
                replay of :meth:`insert_density_svol` takes an array
                there, not a tuple or a list.

        Raises:
            ValueError: If ``t_v`` does not have 3 elements.
        """
        self.__m_surf = poly_translate(self.__m_surf, t_v)
        self.compute_bounds()
        self.__center_mass = self.__center_mass + np.asarray(t_v, dtype=float)
        self.__trans.append(("t", t_v))

    def point_in_bounds(self, point: Sequence[float]) -> bool:
        """Return whether a point lies in the monomer's bounding box.

        Args:
            point (Sequence[float]): The ``(3,)`` point to test.

        Returns:
            bool: True if the point is inside the box or on its faces.
        """
        x_over, y_over, z_over = True, True, True
        if (self.__bounds[0] > point[0]) or (self.__bounds[1] < point[0]):
            x_over = False
        if (self.__bounds[2] > point[1]) or (self.__bounds[3] < point[1]):
            y_over = False
        if (self.__bounds[4] > point[2]) or (self.__bounds[5] < point[2]):
            z_over = False
        return x_over and y_over and z_over

    def overlap_voi(
        self, voi: np.ndarray, v_size: float = 1, over_tolerance: float = 0
    ) -> bool:
        """Return whether too much of the monomer lies outside the VOI.

        A surface vertex is outside when its voxel, ``round(coordinate /
        v_size)`` on each axis, is beyond the array or False in ``voi``.
        On a surface with the point array ``MB_DOMAIN_FIELD_STR`` only
        the vertices labelled 0 there are tested. The count is divided by
        the number of all the vertices of the surface, tested or not.

        Args:
            voi (np.ndarray): ``(X, Y, Z)`` bool VOI, True inside.
            v_size (float): Voxel size in A.
            over_tolerance (float): Largest fraction of the vertices
                allowed outside, in [0, 1] (not checked here). The test
                is off at 1, which the fraction never exceeds.

        Returns:
            bool: True as soon as the fraction outside exceeds
            ``over_tolerance`` (strictly), False otherwise.

        Raises:
            ValueError: If ``v_size`` is 0 or negative, or if ``voi`` is a
                bool array that is not 3-D.
            TypeError: If ``voi`` is not a bool ndarray.
        """

        if v_size <= 0:
            raise ValueError("v_size must be greater than 0.")
        if not isinstance(voi, np.ndarray) or voi.dtype != "bool":
            raise TypeError("voi must be a boolean numpy array.")
        nx, ny, nz = voi.shape
        v_size_i = 1.0 / v_size
        mbd_prop = self.__m_surf.GetPointData().GetArray(MB_DOMAIN_FIELD_STR)

        count, n_points = 0.0, self.__m_surf.GetNumberOfPoints()
        n_points_if = 1.0 / float(n_points)
        if mbd_prop is None:
            for i in range(self.__m_surf.GetNumberOfPoints()):
                pt = np.asarray(self.__m_surf.GetPoint(i)) * v_size_i
                x, y, z = np.round(pt).astype(int)
                if 0 <= x < nx and 0 <= y < ny and 0 <= z < nz:
                    if not voi[x, y, z]:
                        count += 1
                        over = count * n_points_if
                        if over > over_tolerance:
                            return True
                else:
                    count += 1
                    over = count * n_points_if
                    if over > over_tolerance:
                        return True
        else:
            for i in range(self.__m_surf.GetNumberOfPoints()):
                if mbd_prop.GetValue(i) == 0:
                    pt = np.asarray(self.__m_surf.GetPoint(i)) * v_size_i
                    x, y, z = np.round(pt).astype(int)
                    if 0 <= x < nx and 0 <= y < ny and 0 <= z < nz:
                        if not voi[x, y, z]:
                            count += 1
                            over = count * n_points_if
                            if over > over_tolerance:
                                return True
                    else:
                        count += 1
                        over = count * n_points_if
                        if over > over_tolerance:
                            return True

        return False

    @property
    def vol(self) -> float:
        """Volume the monomer encloses.

        The value fixed at construction when there is one; otherwise
        :attr:`vtp` is measured at each read, as the class explains.
        """
        if self.__vol is not None:
            return self.__vol
        return poly_volume(self.__m_surf)

    @property
    def area(self) -> float:
        """Area of the disc of diameter ``poly_diam`` of the surface."""
        diam = poly_diam(self.__m_surf)
        return np.pi * diam * diam * 0.25

    def get_copy(self) -> "Monomer":
        """Return a new monomer on a copy of the current surface.

        Returns:
            Monomer: A monomer on a deep copy of the surface as it stands,
            with the same diameter and fixed volume and an empty queue.
        """
        return Monomer(self.__m_surf, self.__diam, vol=self.__vol)

    def insert_density_svol(
        self,
        m_svol: np.ndarray,
        tomo: np.ndarray,
        v_size: float = 1,
        merge: str = "max",
        off_svol: np.ndarray | None = None,
    ) -> None:
        """Stamp the monomer's sub-volume into a tomogram at its pose.

        Replays :attr:`trans_list` on the reference sub-volume. Each
        rotation turns it about its own centre (``tomo_rotate``: nearest
        neighbour for a bool array, cubic spline otherwise; the padding is
        its maximum for ``merge="min"`` and its minimum otherwise). The
        translations are added up, and the result is stamped with its
        centre at that sum divided by ``v_size``
        (:func:`~polnet.utils.utils.insert_svol_tomo`). A rotation queued
        after a translation turns the sub-volume but not that
        translation, unlike :meth:`rotate_q`, which turns the surface
        about the origin.

        Args:
            m_svol (np.ndarray): 3-D reference sub-volume of the monomer;
                not modified.
            tomo (np.ndarray): 3-D tomogram, modified in place.
            v_size (float): Voxel size in A.
            merge (str): How the stamp combines with ``tomo``: ``"max"``,
                ``"min"``, ``"sum"``, ``"insert"`` or ``"and"``. It is not
                checked here: any other value leaves ``tomo`` unchanged.
            off_svol (np.ndarray | None): ``(3,)`` offset of the stamp's
                centre, in voxels; it is turned by every queued rotation
                and then added to the centre.

        Raises:
            AttributeError: If ``m_svol`` is a list rather than an
                ndarray.
            TypeError: With a rotation in the queue, if ``m_svol`` is an
                ndarray that is not 3-D, or if ``off_svol`` is given and
                is not an ndarray of 3 elements.
        """
        v_size_i = 1.0 / v_size
        tot_v = np.asarray((0.0, 0.0, 0.0))
        hold_svol = m_svol
        for trans in self.__trans:
            if trans[0] == "t":
                tot_v += trans[1] * v_size_i
            elif trans[0] == "r":
                if merge == "min":
                    if hold_svol.dtype == bool:
                        hold_svol = tomo_rotate(
                            hold_svol,
                            trans[1],
                            order=0,
                            mode="constant",
                            cval=hold_svol.max(),
                        )
                    else:
                        hold_svol = tomo_rotate(
                            hold_svol,
                            trans[1],
                            mode="constant",
                            cval=hold_svol.max(),
                        )
                else:
                    if hold_svol.dtype == bool:
                        hold_svol = tomo_rotate(
                            hold_svol,
                            trans[1],
                            order=0,
                            mode="constant",
                            cval=hold_svol.min(),
                        )
                    else:
                        hold_svol = tomo_rotate(
                            hold_svol,
                            trans[1],
                            mode="constant",
                            cval=hold_svol.min(),
                        )
                if off_svol is not None:
                    off_svol = vect_rotate(off_svol, trans[1])
        if off_svol is not None:
            tot_v += off_svol
        insert_svol_tomo(hold_svol, tomo, tot_v, merge=merge)

    def overlap_mmer(self, mmer: "Monomer", over_tolerance: float = 0) -> bool:
        """Return whether another monomer overlaps this one beyond a tolerance.

        The overlap is the fraction of the surface vertices of ``mmer``
        that lie inside this monomer's surface (:meth:`overlap_fraction`).
        It is measured only when the two centres are at most
        :attr:`diameter` apart; farther apart, the result is False.

        Args:
            mmer (Monomer): The other monomer.
            over_tolerance (float): Largest fraction allowed, in [0, 1]
                (not checked here). The test is off at 1, which the
                fraction never exceeds.

        Returns:
            bool: True if the fraction is strictly above ``over_tolerance``.
        """
        selector = vtk.vtkSelectEnclosedPoints()
        selector.SetTolerance(VTK_RAY_TOLERANCE)
        selector.Initialize(self.vtp)

        dist = points_distance(self.center_mass, mmer.center_mass)
        if dist <= self.diameter:
            poly_b = mmer.vtp
            count, n_points = 0.0, poly_b.GetNumberOfPoints()
            n_points_if = 1.0 / float(n_points)
            for i in range(n_points):
                if selector.IsInsideSurface(poly_b.GetPoint(i)) > 0:
                    count += 1
                    over = count * n_points_if
                    if over > over_tolerance:
                        return True

        return False

    def overlap_fraction(self, mmer: "Monomer") -> float:
        """Fraction of another monomer's vertices inside this monomer.

        The inside test is ``vtkSelectEnclosedPoints`` on :attr:`vtp`
        with the tolerance ``VTK_RAY_TOLERANCE``; the filter's check that
        the surface is closed is left off. Every vertex is tested and
        there is no guard on the distance. :meth:`overlap_mmer` and
        :meth:`overlap_net` compare this fraction with their tolerance
        for the monomers within their distance guard, and so does
        ``Polymer.overlap_polymer`` with its candidate in the place of
        this monomer.

        Args:
            mmer (Monomer): The monomer whose surface vertices are tested.

        Returns:
            float: The fraction, in [0, 1]; 0.0 if ``mmer`` has no vertices.
        """
        selector = vtk.vtkSelectEnclosedPoints()
        selector.SetTolerance(VTK_RAY_TOLERANCE)
        selector.Initialize(self.vtp)

        poly_b = mmer.vtp
        n_points = poly_b.GetNumberOfPoints()
        if n_points == 0:
            return 0.0
        count = 0.0
        for i in range(n_points):
            if selector.IsInsideSurface(poly_b.GetPoint(i)) > 0:
                count += 1
        return count / float(n_points)

    def overlap_net(
        self,
        net: "Network",
        over_tolerance: float = 0,
        max_dist: float | None = None,
        exclude_pmer: int | None = None,
    ) -> bool:
        """Return whether this monomer overlaps a placed monomer of a network.

        The placed monomers whose centre is within ``max_dist`` of this
        monomer's are tested one by one. The overlap with each is the
        fraction of its surface vertices that lie inside this monomer's
        surface (:meth:`overlap_fraction`).

        Args:
            net (Network): The network, of which the collision cache
                ``placed_monomer_geom`` is read.
            over_tolerance (float): Largest fraction allowed, in [0, 1]
                (not checked here). The test is off at 1, which the
                fraction never exceeds.
            max_dist (float | None): Largest distance between centres, in
                A, at which a placed monomer is tested (inclusive);
                ``None`` takes 1.2 times :attr:`diameter`.
            exclude_pmer (int | None): Index in ``net.pmers_list`` of a
                polymer whose monomers are skipped
                (``placed_monomer_owner``), as a decoration skips its own
                host; ``None`` skips none.

        Returns:
            bool: True at the first placed monomer whose fraction exceeds
            ``over_tolerance`` (strictly); False if there is none, or if
            the network has no placed monomer.
        """
        centers, _diams, mmers = net.placed_monomer_geom
        if centers.shape[0] == 0:
            return False

        # One vectorised pass over the cached centres rejects the far
        # monomers; only the few within the radius reach the VTK
        # point-in-surface test.
        delta = centers - self.__center_mass
        dist_sq = np.einsum("ij,ij->i", delta, delta)
        if max_dist is None:
            thresh_sq = (self.__diam * 1.2) ** 2
        else:
            thresh_sq = float(max_dist) * float(max_dist)
        candidate_idx = np.flatnonzero(dist_sq <= thresh_sq)
        if exclude_pmer is not None:
            owners = net.placed_monomer_owner
            candidate_idx = candidate_idx[
                owners[candidate_idx] != exclude_pmer
            ]
        if candidate_idx.size == 0:
            return False

        selector = vtk.vtkSelectEnclosedPoints()
        selector.SetTolerance(VTK_RAY_TOLERANCE)
        selector.Initialize(self.vtp)
        for idx in candidate_idx:
            poly_b = mmers[idx].vtp
            count, n_points = 0.0, poly_b.GetNumberOfPoints()
            n_points_if = 1.0 / float(n_points)
            for i in range(n_points):
                if selector.IsInsideSurface(poly_b.GetPoint(i)) > 0:
                    count += 1
                    over = count * n_points_if
                    if over > over_tolerance:
                        return True

        return False
