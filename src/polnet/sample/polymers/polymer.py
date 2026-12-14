"""Abstract polymer chain composed of ordered monomers.

Defines :class:`Polymer`, the abstract base class for all linear
chain models (helical fibers, SAWLC chains).  Subclasses implement
:meth:`set_reference` and :meth:`gen_new_monomer` to drive chain growth.
"""

from abc import (
    ABC,
    abstractmethod,
)
from collections.abc import Sequence

import numpy as np
import vtk

from .monomer import Monomer
from ...utils.poly import (
    GTRUTH_VTP_LBLS,
    add_label_to_poly,
    merge_polys,
    points_to_poly_spheres,
    poly_diam,
)
from ...utils.utils import (
    VTK_RAY_TOLERANCE,
    points_distance,
)


class Polymer(ABC):
    """Abstract chain of monomers placed one after another.

    A subclass implements :meth:`set_reference` and
    :meth:`gen_new_monomer`, with the parameters its model needs, and
    appends each placed monomer with :meth:`add_monomer`.

    :attr:`vol` sums ``Monomer.vol`` over the chain; ``MTPolymer`` overrides
    it with a volume of its own. Reading
    :attr:`vtp` builds a new merged surface each time and labels every
    monomer's own surface in place, with the cell array
    ``GTRUTH_VTP_LBLS`` holding the monomer's ID. :attr:`tail_point` and
    :meth:`get_skel` raise ``IndexError`` on an empty chain.

    Args:
        m_surf (vtk.vtkPolyData): Reference surface of the monomer, held
            as given (not copied).
        id0 (int): Not used by this constructor.
        code0 (str): Not used by this constructor.

    Raises:
        ValueError: If the diameter of ``m_surf`` (``poly_diam``) is 0,
            as for a surface with fewer than two points.

    Attributes:
        _m_surf (vtk.vtkPolyData): The reference surface, ``m_surf``.
        _m_diam (float): Its diameter, ``poly_diam(m_surf)``: twice the
            largest distance from a vertex to the vertices' centre.
        _m (list[Monomer]): The placed monomers, in insertion order.
        _p (np.ndarray | None): Starting point of the chain; ``None``
            until the ``set_reference`` of a subclass sets it.
        _t (list[np.ndarray]): One tangent per monomer.
        _r (list[np.ndarray]): One centre per monomer.
        _q (list[np.ndarray]): One rotation quaternion ``(w, x, y, z)``
            per monomer.
        _t_length (float): Chain length, as :meth:`add_monomer`
            accumulates it.
        _ids (list[int]): One ID per monomer.
        _codes (list[str]): One code per monomer.
    """

    def __init__(
        self, m_surf: vtk.vtkPolyData, id0: int = 0, code0: str = ""
    ) -> None:
        h_diam = poly_diam(m_surf)
        if h_diam <= 0:
            raise ValueError("Monomer diameter must be > 0.")
        self._m_surf = m_surf
        self._m_diam = h_diam
        self._m: list[Monomer] = []
        self._p = None
        self._t: list[np.ndarray] = []
        self._r: list[np.ndarray] = []
        self._q: list[np.ndarray] = []
        self._t_length = 0
        self._ids: list[int] = []
        self._codes: list[str] = []

    @property
    def num_monomers(self) -> int:
        """Number of monomers in the chain."""
        return len(self._m)

    @property
    def num_mmers(self) -> int:
        """Alias of :attr:`num_monomers`."""
        return self.num_monomers

    @property
    def mmer_ids(self) -> list[int]:
        """The monomers' IDs in insertion order; the list, not a copy."""
        return self._ids

    def get_mmer_id(self, m_id: int) -> int:
        """Return the ID of the monomer at a position of the chain.

        Args:
            m_id (int): Position in the chain, from 0; a negative value
                counts from the end.

        Returns:
            int: The ``mmer_id`` given to :meth:`add_monomer` for it.

        Raises:
            IndexError: If ``m_id`` is out of range.
        """
        return self._ids[m_id]

    def get_mmer_code(self, m_id: int) -> str:
        """Return the code of the monomer at a position of the chain.

        Args:
            m_id (int): Position in the chain, from 0; a negative value
                counts from the end.

        Returns:
            str: The ``code`` given to :meth:`add_monomer` for it.

        Raises:
            IndexError: If ``m_id`` is out of range.
        """
        return self._codes[m_id]

    @property
    def vol(self) -> float:
        """Sum of the monomers' ``Monomer.vol``; 0 for an empty chain."""
        vol = 0
        if len(self._m) == 0:
            return vol
        for m in self._m:
            vol += m.vol
        return vol

    def get_area(self) -> float:
        """Sum of the monomers' projected areas.

        Returns:
            float: Sum of ``Monomer.area`` over the chain, in the squared
            length unit of the surfaces; 0 for an empty chain.
        """
        area = 0
        if len(self._m) == 0:
            return area
        for m in self._m:
            area += m.area
        return area

    @property
    def total_len(self) -> float:
        """Sum of the distances between consecutive centres, in A."""
        return self._t_length

    def get_monomer(self, m_id: int) -> Monomer:
        """Return the monomer at a position of the chain.

        Args:
            m_id (int): Position in the chain, from 0; a negative value
                counts from the end.

        Returns:
            Monomer: The monomer itself, not a copy.

        Raises:
            IndexError: If ``m_id`` is out of range.
        """
        return self._m[m_id]

    @property
    def mmers_list(self) -> list[Monomer]:
        """The monomers in insertion order; the list, not a copy."""
        return self._m

    def get_mmer_center(self, m_id: int) -> np.ndarray:
        """Return the centre of the monomer at a position of the chain.

        Args:
            m_id (int): Position in the chain, from 0; a negative value
                counts from the end.

        Returns:
            np.ndarray: The ``(3,)`` array given to :meth:`add_monomer` as
            ``r``; the array itself, not a copy.

        Raises:
            IndexError: If ``m_id`` is out of range.
        """
        return self._r[m_id]

    def get_mmer_tangent(self, m_id: int) -> np.ndarray:
        """Return the stored tangent of the monomer at a position of the chain.

        Args:
            m_id (int): Position in the chain, from 0; a negative value
                counts from the end.

        Returns:
            np.ndarray: The ``(3,)`` array given to :meth:`add_monomer` as
            ``t`` and not normalised there; the array itself, not a copy.

        Raises:
            IndexError: If ``m_id`` is out of range.
        """
        return self._t[m_id]

    def get_mmer_rotation(self, m_id: int) -> np.ndarray:
        """Return the rotation of the monomer at a position of the chain.

        Args:
            m_id (int): Position in the chain, from 0; a negative value
                counts from the end.

        Returns:
            np.ndarray: The ``(4,)`` quaternion ``(w, x, y, z)`` given to
            :meth:`add_monomer` as ``q``; the array itself, not a copy.

        Raises:
            IndexError: If ``m_id`` is out of range.
        """
        return self._q[m_id]

    @property
    def tail_point(self) -> np.ndarray:
        """Centre of the last monomer added."""
        return self._r[-1]

    @property
    def vtp(self) -> vtk.vtkPolyData:
        """The monomers' surfaces merged, their cells labelled by ID."""

        app_flt = vtk.vtkAppendPolyData()

        for mmer, mmer_id in zip(self._m, self._ids):
            m_poly = mmer.vtp
            add_label_to_poly(m_poly, mmer_id, GTRUTH_VTP_LBLS)
            app_flt.AddInputData(m_poly)
        app_flt.Update()

        return app_flt.GetOutput()

    def get_skel(
        self,
        add_verts: bool = True,
        add_lines: bool = True,
        verts_rad: float = 0,
    ) -> vtk.vtkPolyData:
        """Build the skeleton of the chain: its centres and the lines between.

        Args:
            add_verts (bool): Adds a vertex cell at every monomer centre
                or, with ``verts_rad`` above 0, a sphere in its place.
            add_lines (bool): Adds a line between consecutive centres.
            verts_rad (float): Radius of the spheres, in the unit of the
                centres; 0 or less keeps the vertex cells.

        Returns:
            vtk.vtkPolyData: The skeleton. Its points are the monomer
            centres in chain order, after the points of the spheres when
            there are spheres (``merge_polys``).

        Raises:
            IndexError: If the chain has no monomer.
        """

        poly, points = vtk.vtkPolyData(), vtk.vtkPoints()
        verts, lines = vtk.vtkCellArray(), vtk.vtkCellArray()
        sph_points = []

        if len(self._r) == 1:
            sph_points.append(self._r[0])
            id_p0 = points.InsertNextPoint(self._r[0])
            if add_verts and (verts_rad <= 0):
                verts.InsertNextCell(1)
                verts.InsertCellPoint(id_p0)
        else:
            # Insert first point for sphere glyphs and lines
            sph_points.append(self._r[0])
            prev_id = points.InsertNextPoint(self._r[0])
            if add_verts and (verts_rad <= 0):
                verts.InsertNextCell(1)
                verts.InsertCellPoint(prev_id)
            # Connect subsequent points
            for i in range(1, len(self._r)):
                sph_points.append(self._r[i])
                curr_id = points.InsertNextPoint(self._r[i])
                if add_verts and (verts_rad <= 0):
                    verts.InsertNextCell(1)
                    verts.InsertCellPoint(curr_id)
                if add_lines:
                    lines.InsertNextCell(2)
                    lines.InsertCellPoint(prev_id)
                    lines.InsertCellPoint(curr_id)
                prev_id = curr_id

        # Construct poly
        poly.SetPoints(points)
        if add_verts and (verts_rad <= 0):
            poly.SetVerts(verts)
        if add_lines:
            poly.SetLines(lines)

        # Spheres case
        if add_verts and (verts_rad > 0):
            sph_vtp = points_to_poly_spheres(sph_points, verts_rad)
            poly = merge_polys(sph_vtp, poly)

        return poly

    def add_monomer(
        self,
        r: np.ndarray,
        t: np.ndarray,
        q: np.ndarray,
        m: Monomer,
        mmer_id: int = 0,
        code: str = "",
    ) -> None:
        """Append a monomer that is already at its pose to the chain.

        The centre, tangent, quaternion, monomer, ID and code are held as
        given (not copied). The chain length grows by the distance from
        the previous centre to ``r``; it is 0 with a single monomer.

        Args:
            r (np.ndarray): ``(3,)`` centre of the monomer.
            t (np.ndarray): ``(3,)`` tangent of the chain at the monomer.
            q (np.ndarray): ``(4,)`` rotation quaternion ``(w, x, y, z)``
                of the monomer.
            m (Monomer): The monomer, already moved to that pose: this
                method does not move it.
            mmer_id (int): ID of the monomer's type; it is the index of
                its sub-volume in :meth:`insert_density_svol`.
            code (str): Code of the monomer's type.

        Raises:
            TypeError: If ``r``, ``t`` or ``q`` is not an ndarray, or if
                ``m`` is not a :class:`Monomer`.
            ValueError: If ``r`` or ``t`` does not have length 3, or ``q``
                length 4.
        """
        if not (
            isinstance(r, np.ndarray)
            and isinstance(t, np.ndarray)
            and isinstance(q, np.ndarray)
            and isinstance(m, Monomer)
        ):
            raise TypeError(
                "r, t, q must be numpy arrays and m must be a Monomer."
            )
        if len(r) != 3 or len(t) != 3 or len(q) != 4:
            raise ValueError("r and t must have 3 elements, q must have 4.")
        self._r.append(r)
        self._t.append(t)
        self._q.append(q)
        self._m.append(m)
        self._ids.append(mmer_id)
        self._codes.append(code)
        if self.num_monomers <= 1:
            self._t_length = 0
        else:
            self._t_length += points_distance(self._r[-1], self._r[-2])

    def insert_density_svol(
        self,
        m_svol: np.ndarray | Sequence[np.ndarray],
        tomo: np.ndarray,
        v_size: float = 1,
        merge: str = "max",
        off_svol: np.ndarray | None = None,
    ) -> None:
        """Stamp every monomer of the chain into a tomogram.

        Each monomer stamps the sub-volume that ``m_svol`` holds for its
        ID, at its own pose (``Monomer.insert_density_svol``).

        Args:
            m_svol (np.ndarray | Sequence[np.ndarray]): The reference
                sub-volumes, indexed by monomer ID. A single array stands
                for a list of one, the sub-volume of ID 0.
            tomo (np.ndarray): 3-D tomogram, modified in place.
            v_size (float): Voxel size in A.
            merge (str): How a stamp combines with ``tomo``: ``"max"``,
                ``"min"``, ``"sum"``, ``"insert"`` or ``"and"``. It is not
                checked here: any other value leaves ``tomo`` unchanged.
            off_svol (np.ndarray | None): ``(3,)`` offset of every stamp's
                centre, in voxels; each monomer turns it by its own
                queued rotations.

        Raises:
            IndexError: If ``m_svol`` has no entry at the ID of a monomer.
            TypeError: For a monomer with a rotation in its queue, if its
                sub-volume is not a 3-D ndarray, or if ``off_svol`` is
                given and is not an ndarray of 3 elements.
        """
        if isinstance(m_svol, np.ndarray):
            m_svol = [
                m_svol,
            ]
        for mmer, mmer_id in zip(self._m, self._ids):
            mmer.insert_density_svol(
                m_svol[mmer_id], tomo, v_size, merge=merge, off_svol=off_svol
            )

    @abstractmethod
    def set_reference(self) -> None:
        """Place the first monomer of the chain; left to the subclasses.

        Raises:
            NotImplementedError: In this base class.
        """
        raise NotImplementedError

    @abstractmethod
    def gen_new_monomer(
        self,
    ) -> tuple[np.ndarray, np.ndarray, np.ndarray, Monomer] | None:
        """Propose the next monomer of the chain; left to the subclasses.

        Raises:
            NotImplementedError: In this base class.
        """
        raise NotImplementedError

    def overlap_polymer(
        self, monomer: Monomer, over_tolerance: float = 0
    ) -> bool:
        """Return whether a candidate monomer overlaps a monomer of the chain.

        The chain is walked from its last monomer to its first. The
        overlap with a chain monomer is the fraction of that monomer's
        surface vertices that lie inside the candidate's surface
        (``monomer.overlap_fraction`` of the chain monomer). It is
        measured only when the two centres are at most the candidate's
        ``diameter`` apart.

        Args:
            monomer (Monomer): The candidate.
            over_tolerance (float): Largest fraction allowed, in [0, 1]
                (not checked here). The test is off at 1, which the
                fraction never exceeds.

        Returns:
            bool: True at the first chain monomer whose fraction is
            strictly above ``over_tolerance``; False if there is none.
        """

        selector = vtk.vtkSelectEnclosedPoints()
        selector.SetTolerance(VTK_RAY_TOLERANCE)
        selector.Initialize(monomer.vtp)

        # Polymer loop, no need to process monomer beyond diameter distance
        diam, center = monomer.diameter, monomer.center_mass
        for i in range(len(self._m) - 1, -1, -1):
            hold_monomer = self._m[i]
            dist = points_distance(center, hold_monomer.center_mass)
            if dist <= diam:
                poly_b = hold_monomer.vtp
                count, n_points = 0.0, poly_b.GetNumberOfPoints()
                n_points_if = 1.0 / float(n_points)
                for j in range(n_points):
                    if selector.IsInsideSurface(poly_b.GetPoint(j)) > 0:
                        count += 1
                        over = count * n_points_if
                        if over > over_tolerance:
                            return True

        return False
