"""SAWLC polymer network for protein placement.

Defines :class:`NetSAWLC`, which grows self-avoiding worm-like
chain (SAWLC) polymers inside a 3-D VOI, or on a surface mesh when
one is given, up to a target occupancy percentage.
"""

import random

import numpy as np
import vtk

from .swalc import (
    SAWLC,
    SAWLCPoly,
)
from ..polymers import Network
from ...utils.poly import poly_surface_area
from ...utils.utils import points_distance


class NetSAWLC(Network):
    """Network of self-avoiding worm-like chain (SAWLC) polymers.

    Grows chains in the free voxels of a 3-D VOI, or on the vertices of a
    surface mesh (``poly``), up to a target occupancy
    (:meth:`build_network`). Every placed monomer is carved out of the VOI;
    the VOI check against those voxels is the only test between chains.

    The occupancy is a percentage. Without ``poly`` it is 100 times the
    summed volume of the monomers over the volume of the VOI's free voxels
    at construction. With ``poly`` it is 100 times the summed area of the
    monomers, each counted as a disc of the diameter of its surface, over
    the area of ``poly``.

    Args:
        voi (np.ndarray): ``(X, Y, Z)`` VOI, ``True`` (or positive) where
            free. A bool array is carved in place by
            :meth:`build_network`; an array of another dtype is binarised
            into a copy, which is the one carved (:attr:`voi`).
        v_size (float): Voxel size in A. It is not checked here.
        l_length (float): Shortest link in A: every monomer attempt draws
            its link length uniformly in ``[l_length, 2 * l_length]``.
        m_surf (vtk.vtkPolyData): Monomer reference surface, in A; a
            monomer is a copy of it rotated about the origin and
            translated to its position.
        max_p_length (float): Upper end, in A, of the range the maximum
            length of each polymer is drawn from.
        occ (float): Target occupancy, a percentage in ``[0, 100]``, both
            ends accepted.
        over_tolerance (float): Overlap tolerance, a fraction in ``[0, 1]``
            (both ends accepted) of a monomer's surface vertices. A
            candidate is rejected when more than this fraction of its
            vertices lie outside the VOI array or on voxels that are not
            free, or when more than this fraction of the vertices of a
            monomer of its own chain lie inside it. At 0, the default, one
            such vertex rejects it; at 1 no candidate is rejected.
        poly (vtk.vtkPolyData | None): Surface mesh with point normals.
            When given, this class grows its chains as
            :class:`~polnet.sample.pns.swalc.SAWLCPoly`, with the monomers
            on the vertices of the mesh.
        svol (np.ndarray | None): Bool sub-volume of the monomer in VOI
            voxels, ``False`` inside the monomer, carved out of the VOI at
            every placed monomer. :meth:`build_network` requires it.
        tries_mmer (int): Attempt budget of one polymer: a failed monomer
            attempt ends the polymer once the polymer has made this many
            attempts or more, the seed included.
        tries_pmer (int): The network stops after ``tries_pmer + 1``
            consecutive seeds rejected by the VOI check; the count restarts
            each time a polymer is added.
        rots (np.ndarray | None): ``(N, 4)`` rotation quaternions
            ``(w, x, y, z)``, given to the monomers in placement order and
            cyclically; ``None`` leaves the rotations to the chains.
        rot_id (int): Index in ``rots`` of the first rotation used.

    Raises:
        ValueError: If ``l_length`` is not positive, ``max_p_length`` is
            negative, ``occ`` is outside ``[0, 100]``, ``over_tolerance``
            is outside ``[0, 1]``, ``tries_mmer`` or ``tries_pmer`` is
            below 1, or ``rots`` is empty or its first entry does not have
            4 elements.
        TypeError: If ``m_surf`` or a given ``poly`` is not a
            ``vtk.vtkPolyData``, or ``svol`` is neither ``None`` nor an
            object with a length.
    """

    def __init__(
        self,
        voi: np.ndarray,
        v_size: float,
        l_length: float,
        m_surf: vtk.vtkPolyData,
        max_p_length: float,
        occ: float,
        over_tolerance: float = 0,
        poly: vtk.vtkPolyData | None = None,
        svol: np.ndarray | None = None,
        tries_mmer: int = 50,
        tries_pmer: int = 10,
        rots: np.ndarray | None = None,
        rot_id: int = 0,
    ) -> None:

        super().__init__(voi, v_size, svol=svol)

        if l_length <= 0:
            raise ValueError("l_length must be > 0.")
        if not isinstance(m_surf, vtk.vtkPolyData):
            raise TypeError("m_surf must be a vtkPolyData.")
        if max_p_length < 0:
            raise ValueError("max_p_length must be >= 0.")
        if occ < 0 or occ > 100:
            raise ValueError("occ must be in [0, 100].")
        if over_tolerance < 0 or over_tolerance > 1:
            raise ValueError(
                f"over_tolerance must be in [0, 1], got {over_tolerance}."
            )
        if poly is not None:
            if not isinstance(poly, vtk.vtkPolyData):
                raise TypeError("poly must be a vtkPolyData.")
        if tries_mmer < 1:
            raise ValueError("tries_mmer must be >= 1.")
        if tries_pmer < 1:
            raise ValueError("tries_pmer must be >= 1.")
        self.__rots, self.__rot_id = None, 0
        if rots is not None:
            if len(rots) == 0 or len(rots[0]) != 4:
                raise ValueError(
                    "rots must be a non-empty array "
                    "of 4-element quaternions."
                )
            self.__rots = rots
            self.__rot_id = int(rot_id)

        self.__l_length, self.__m_surf = l_length, m_surf
        self.__max_p_length = max_p_length
        self.__occ, self.__over_tolerance = occ, over_tolerance
        self.__poly = poly
        self.__tries_mmer = int(tries_mmer)
        self.__tries_pmer = int(tries_pmer)
        if self.__poly is not None:
            self._poly_area = poly_surface_area(self.__poly)

    def _new_polymer(
        self,
        poly: vtk.vtkPolyData | None,
        l_length: float,
        m_surf: vtk.vtkPolyData,
        p0: np.ndarray,
        rot: np.ndarray | None,
    ) -> SAWLC | SAWLCPoly:
        """Start a chain at ``p0``: free in the VOI, or on ``poly``.

        The one place :meth:`build_network` picks the polymer class, so
        a subclass can start its chains as another one (the membrane
        proteins' field path, ``sample/pms/pm_field.py``).

        Args:
            poly (vtk.vtkPolyData | None): Membrane surface, or None.
            l_length (float): Link length in A.
            m_surf (vtk.vtkPolyData): Monomer reference surface.
            p0 (np.ndarray): Seed point.
            rot (np.ndarray | None): Seed rotation quaternion.

        Returns:
            SAWLC | SAWLCPoly: :class:`SAWLC` without ``poly``,
            :class:`SAWLCPoly` with it.
        """
        if poly is None:
            return SAWLC(l_length, m_surf, p0, rot=rot)
        return SAWLCPoly(poly, l_length, m_surf, p0, rot=rot)

    def build_network(self) -> None:
        """Grow SAWLC chains until the occupancy target is met.

        Polymers are placed one at a time. A seed is a random vertex of
        ``poly`` or, without it, a uniform point of the VOI's box; a seed
        that fails the VOI check is counted in :attr:`pmer_fails` and
        another one is drawn. The polymer then grows by monomer attempts,
        each with a link length uniform in ``[l_length, 2 * l_length]``,
        until the next monomer would take its length to a maximum drawn
        uniformly in ``[0, max_p_length]``, the occupancy target is met,
        or an attempt fails once the polymer has made ``tries_mmer``
        attempts or more (seed included). It is then added to the network,
        even with its seed alone. The loop ends when the occupancy target
        is met or after ``tries_pmer + 1`` consecutive rejected seeds;
        with ``occ`` 0 it does not start.

        A polymer that is growing counts towards the target by volume in
        both routes (100 times its volume over the VOI volume); with
        ``poly`` it counts by area only once it is added.

        Raises:
            TypeError: At the first seed that passes the VOI check, if
                ``svol`` is not a bool ``np.ndarray`` (``None`` included);
                at the first seed, if ``rots`` is given and its entries
                are not ``np.ndarray``.
            ValueError: At the first seed, if ``v_size`` is not positive
                or the diameter of ``m_surf`` is 0 (an empty surface).
            IndexError: At the first seed, if ``rot_id`` is past the end
                of ``rots``.
            AttributeError: At the first seed, if ``poly`` is given and
                has no point normals.
        """

        c_try = 0
        self._pmer_fails = 0
        if self.__rots is not None:
            rot_id = self.__rot_id

        while (c_try <= self.__tries_pmer) and (self._pl_occ < self.__occ):

            c_try += 1
            if self.__poly:
                p0 = np.asarray(
                    self.__poly.GetPoint(
                        random.randint(0, self.__poly.GetNumberOfPoints() - 1)
                    )
                )
            else:
                p0 = np.asarray(
                    (
                        self._voi.shape[0] * self._v_size * random.random(),
                        self._voi.shape[1] * self._v_size * random.random(),
                        self._voi.shape[2] * self._v_size * random.random(),
                    )
                )
            max_length = random.uniform(0, self.__max_p_length)
            hold_rot = None
            if self.__rots is not None:
                hold_rot = self.__rots[rot_id]
            hold_polymer = self._new_polymer(
                self.__poly, self.__l_length, self.__m_surf, p0, hold_rot
            )
            if hold_polymer.get_monomer(-1).overlap_voi(
                self._voi,
                self._v_size,
                over_tolerance=self.__over_tolerance,
            ):
                self._pmer_fails += 1
                continue
            self.add_monomer_to_voi(hold_polymer.get_monomer(-1), self._svol)
            if self.__rots is not None:
                if rot_id >= len(self.__rots) - 1:
                    rot_id = 0
                else:
                    rot_id += 1

            cont_pol = 1
            not_finished = True
            while (hold_polymer.total_len < max_length) and not_finished:
                hold_rot = None
                if self.__rots is not None:
                    hold_rot = self.__rots[rot_id]
                monomer_data = hold_polymer.gen_new_monomer(
                    self.__over_tolerance,
                    self._voi,
                    self._v_size,
                    fix_dst=random.uniform(
                        self.__l_length, 2 * self.__l_length
                    ),
                    rot=hold_rot,
                )

                cont_pol += 1

                if monomer_data is None:
                    if cont_pol >= self.__tries_mmer:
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
                        self.add_monomer_to_voi(
                            hold_polymer.get_monomer(-1), self._svol
                        )
                        # The growing polymer counts by volume in both routes;
                        # add_polymer() below counts it by area with poly.
                        hold_occ = self._pl_occ + 100.0 * (
                            hold_polymer.vol / self._vol
                        )
                        if self.__rots is not None:
                            if rot_id >= len(self.__rots) - 1:
                                rot_id = 0
                            else:
                                rot_id += 1
                        if hold_occ >= self.__occ:
                            not_finished = False
                    else:
                        not_finished = False

            # Updating polymer
            if self.__poly is None:
                self.add_polymer(hold_polymer, occ_mode="volume")
                c_try = 0
            else:
                self.add_polymer(hold_polymer, occ_mode="area")
                c_try = 0
