"""Self-Avoiding Worm-Like Chain (SAWLC) polymer models.

Defines :class:`SAWLC` (chain in free 3-D space) and
:class:`SAWLCPoly` (chain constrained to a VTK PolyData surface),
the core stochastic polymer models for placing cytosolic and
membrane-bound protein complexes.
"""

from collections.abc import Sequence
from typing import TYPE_CHECKING

import numpy as np
import vtk

from ..polymers import (
    Monomer,
    Polymer,
)
from ...utils.affine import gen_rand_unit_quaternion
from ...utils.poly import (
    find_point_on_poly,
    gen_rand_quaternion_on_vector,
    gen_uni_s2_sample_on_poly,
)
from ...utils.utils import gen_uni_s2_sample

if TYPE_CHECKING:  # annotations only
    import numpy.typing as npt


class SAWLC(Polymer):
    """Self-avoiding worm-like chain polymer in free 3-D space.

    The constructor places the seed monomer. Each further monomer is tried
    at the link length from the last one, in a direction uniform on the
    sphere and with a random rotation, and fails if it overlaps the chain
    or, when a VOI is given, the VOI (:meth:`gen_new_monomer`). Directions
    are drawn from ``np.random`` and rotations from ``random``.

    Args:
        l_length (float): Link length in A.
        m_surf (vtk.vtkPolyData): Monomer reference surface; a monomer is
            a copy of it, rotated about the origin and then translated.
        p0 (npt.ArrayLike): ``(3,)`` position of the seed monomer in A. It
            is converted to a float array; a float64 array is held as given.
        id0 (int): Type id of the seed monomer.
        code0 (str): Code of the seed monomer.
        rot (np.ndarray | None): ``(4,)`` quaternion ``(w, x, y, z)`` of
            the seed monomer, used as given; ``None`` draws a random one.

    Raises:
        ValueError: If the diameter of ``m_surf`` is 0 (an empty surface),
            ``l_length`` is not positive, ``p0`` does not have 3 elements,
            or a given ``rot`` does not have 4.
        TypeError: If a given ``rot`` is not an ``np.ndarray``.
    """

    def __init__(
        self,
        l_length: float,
        m_surf: vtk.vtkPolyData,
        p0: "npt.ArrayLike" = (0, 0, 0),
        id0: int = 0,
        code0: str = "",
        rot: np.ndarray | None = None,
    ) -> None:
        super().__init__(m_surf)
        if l_length <= 0:
            raise ValueError("l_length must be > 0.")
        self.__l = l_length
        self.set_reference(p0, id0=id0, code0=code0, rot=rot)

    def set_reference(
        self,
        p0: "npt.ArrayLike" = (0.0, 0.0, 0),
        id0: int = 0,
        code0: str = "",
        rot: np.ndarray | None = None,
    ) -> None:
        """Place the seed monomer at ``p0``.

        Called by the constructor on an empty chain. The monomer is
        appended (:meth:`Polymer.add_monomer`): monomers already in the
        chain are kept, and the chain length grows by the distance from
        the previous last monomer.

        Args:
            p0 (npt.ArrayLike): ``(3,)`` position of the monomer in A. It
                is converted to a float array; a float64 array is held as
                given.
            id0 (int): Type id of the monomer.
            code0 (str): Code of the monomer.
            rot (np.ndarray | None): ``(4,)`` quaternion ``(w, x, y, z)``,
                used as given; ``None`` draws one.

        Raises:
            ValueError: If ``p0`` does not have 3 elements, or a given
                ``rot`` does not have 4.
            TypeError: If a given ``rot`` is not an ``np.ndarray``.
        """
        if not hasattr(p0, "__len__") or len(p0) != 3:
            raise ValueError("p0 must have exactly 3 elements.")
        p0 = np.asarray(p0, dtype=float)
        self._p = p0
        hold_monomer = Monomer(self._m_surf, self._m_diam)
        if rot is None:
            hold_q = gen_rand_unit_quaternion()
        else:
            if not hasattr(rot, "__len__") or len(rot) != 4:
                raise ValueError("rot must have exactly 4 elements.")
            hold_q = rot
        hold_monomer.rotate_q(hold_q)
        hold_monomer.translate(p0)
        self.add_monomer(
            p0,
            np.asarray((0.0, 0.0, 0.0)),
            hold_q,
            hold_monomer,
            mmer_id=id0,
            code=code0,
        )

    def gen_new_monomer(
        self,
        over_tolerance: float = 0,
        voi: np.ndarray | None = None,
        v_size: float = 1,
        fix_dst: float | None = None,
        ext_surf: vtk.vtkPolyData | None = None,
        rot: np.ndarray | None = None,
    ) -> tuple[np.ndarray, np.ndarray, np.ndarray, Monomer] | None:
        """Try one position for the next monomer; the chain is unchanged.

        The candidate sits at the link length from the tail (the last
        monomer), in a direction drawn uniformly on the sphere. It fails
        the chain test when more than ``over_tolerance`` of the vertices
        of a chain monomer lie inside it, and the VOI test, run only when
        ``voi`` is given and the chain test passed, when more than
        ``over_tolerance`` of its vertices lie outside the ``voi`` array
        or on voxels that are not free.

        Args:
            over_tolerance (float): Overlap tolerance of both tests, a
                fraction of a monomer's surface vertices. It is not
                range-checked here.
            voi (np.ndarray | None): ``(X, Y, Z)`` bool VOI, ``True`` where
                free; ``None`` skips the VOI test.
            v_size (float): Voxel size of ``voi`` in A.
            fix_dst (float | None): Link length of this attempt in A;
                ``None`` takes the ``l_length`` of the chain.
            ext_surf (vtk.vtkPolyData | None): Surface of this monomer in
                place of the reference one; the monomer keeps the diameter
                of the reference surface.
            rot (np.ndarray | None): ``(4,)`` quaternion ``(w, x, y, z)``
                of the monomer, used as given; ``None`` draws one.

        Returns:
            tuple[np.ndarray, np.ndarray, np.ndarray, Monomer] | None:
            ``(r, t, q, monomer)``, the arguments of
            :meth:`Polymer.add_monomer`: the ``(3,)`` position, the
            ``(3,)`` step from the tail, the quaternion and the placed
            :class:`Monomer`. ``None`` if the candidate failed a test.

        Raises:
            TypeError: If ``ext_surf`` is given and is not a
                ``vtk.vtkPolyData``; or, for a candidate that passed the
                chain test, if ``voi`` is given and is not an
                ``np.ndarray`` of bool.
            ValueError: For a candidate that passed the chain test, if
                ``voi`` is given and ``v_size`` is not positive.
        """

        if fix_dst is None:
            hold_l = self.__l
        else:
            hold_l = fix_dst
        t = gen_uni_s2_sample(np.asarray((0.0, 0.0, 0.0)), hold_l)
        r = self._r[-1] + t

        if rot is None:
            q = gen_rand_unit_quaternion()
        else:
            q = rot

        if ext_surf is None:
            hold_m = Monomer(self._m_surf, self._m_diam)
        else:
            hold_m = Monomer(ext_surf, self._m_diam)
        hold_m.rotate_q(q)
        hold_m.translate(r)

        if self.overlap_polymer(hold_m, over_tolerance=over_tolerance):
            return None
        if voi is not None:
            if hold_m.overlap_voi(voi, v_size, over_tolerance=over_tolerance):
                return None

        return r, t, q, hold_m


class SAWLCPoly(Polymer):
    """SAWLC polymer whose monomers sit on the vertices of a surface mesh.

    The constructor places the seed monomer on the mesh vertex nearest to
    ``p0``. Each further monomer is tried on a vertex drawn at random in
    the spherical shell around the last one (mean radius the link length,
    thickness 2 in coordinate units). Unless a rotation is given, the
    ``+z`` axis of a monomer points along the normal of its vertex, with a
    random spin about it. The draws come from ``np.random``.

    Args:
        poly (vtk.vtkPolyData): The surface mesh, with point normals.
        l_length (float): Link length in A.
        m_surf (vtk.vtkPolyData): Monomer reference surface; a monomer is
            a copy of it, rotated about the origin and then translated.
        p0 (Sequence[float]): ``(3,)`` requested position of the seed
            monomer, which goes on the nearest vertex of ``poly``.
        id0 (int): Type id of the seed monomer.
        code (str): Code of the seed monomer.
        rot (np.ndarray | None): ``(4,)`` quaternion ``(w, x, y, z)`` of
            the seed monomer, used as given; ``None`` orients the monomer
            by the normal.

    Raises:
        ValueError: If the diameter of ``m_surf`` is 0 (an empty surface),
            ``l_length`` is not positive, ``p0`` does not have 3 elements,
            or a given ``rot`` does not have 4.
        TypeError: If ``poly`` is not a ``vtk.vtkPolyData``, or a given
            ``rot`` is not an ``np.ndarray``.
        AttributeError: If ``poly`` has no point normals.
    """

    def __init__(
        self,
        poly: vtk.vtkPolyData,
        l_length: float,
        m_surf: vtk.vtkPolyData,
        p0: Sequence[float] = (0, 0, 0),
        id0: int = 0,
        code: str = "",
        rot: np.ndarray | None = None,
    ) -> None:
        super().__init__(m_surf)
        if not isinstance(poly, vtk.vtkPolyData):
            raise TypeError("poly must be a vtkPolyData.")
        if l_length <= 0:
            raise ValueError("l_length must be > 0.")
        self.__l = l_length
        self.__poly = poly
        self.set_reference(p0, id0=id0, code0=code, rot=rot)

    def set_reference(
        self,
        p0: Sequence[float] = (0.0, 0.0, 0),
        id0: int = 0,
        code0: str = "",
        rot: np.ndarray | None = None,
    ) -> None:
        """Place the seed monomer on the mesh vertex nearest to ``p0``.

        Unless ``rot`` is given, the ``+z`` axis of the monomer points
        along the normal of that vertex, with a random spin about it.
        Called by the constructor on an empty chain; the monomer is
        appended, so monomers already in the chain are kept.

        Args:
            p0 (Sequence[float]): ``(3,)`` requested position.
            id0 (int): Type id of the monomer.
            code0 (str): Code of the monomer.
            rot (np.ndarray | None): ``(4,)`` quaternion ``(w, x, y, z)``,
                used as given; ``None`` orients the monomer by the normal.

        Raises:
            ValueError: If ``p0`` does not have 3 elements, or a given
                ``rot`` does not have 4.
            TypeError: If a given ``rot`` is not an ``np.ndarray``.
            AttributeError: If the mesh has no point normals.
        """
        if not hasattr(p0, "__len__") or len(p0) != 3:
            raise ValueError("p0 must have exactly 3 elements.")
        self._p, hold_n = find_point_on_poly(np.asarray(p0), self.__poly)
        hold_monomer = Monomer(self._m_surf, self._m_diam)
        if rot is None:
            hold_q = gen_rand_quaternion_on_vector(hold_n)
        else:
            if not hasattr(rot, "__len__") or len(rot) != 4:
                raise ValueError("rot must have exactly 4 elements.")
            hold_q = rot
        hold_monomer.rotate_q(hold_q)
        hold_monomer.translate(self._p)
        self.add_monomer(
            self._p,
            np.asarray((0.0, 0.0, 0.0)),
            hold_q,
            hold_monomer,
            mmer_id=id0,
            code=code0,
        )

    def gen_new_monomer(
        self,
        over_tolerance: float = 0,
        voi: np.ndarray | None = None,
        v_size: float = 1,
        fix_dst: float | None = None,
        ext_surf: vtk.vtkPolyData | None = None,
        rot: np.ndarray | None = None,
    ) -> tuple[np.ndarray, np.ndarray, np.ndarray, Monomer] | None:
        """Try one mesh vertex for the next monomer; the chain is unchanged.

        The mesh vertices within the link length plus 1 of the tail (the
        last monomer) are drawn with replacement, as many times as there
        are, and the first one farther than the link length minus 1 is the
        candidate; its ``+z`` axis points along the normal of the vertex,
        with a random spin, unless ``rot`` is given. It fails the chain
        test when more than ``over_tolerance`` of the vertices of a chain
        monomer lie inside it, and the VOI test, run only when ``voi`` is
        given and the chain test passed, when more than ``over_tolerance``
        of its vertices lie outside the ``voi`` array or on voxels that
        are not free.

        Args:
            over_tolerance (float): Overlap tolerance of both tests, a
                fraction of a monomer's surface vertices. It is not
                range-checked here.
            voi (np.ndarray | None): ``(X, Y, Z)`` bool VOI, ``True`` where
                free; ``None`` skips the VOI test.
            v_size (float): Voxel size of ``voi`` in A.
            fix_dst (float | None): Link length of this attempt in A;
                ``None`` takes the ``l_length`` of the chain.
            ext_surf (vtk.vtkPolyData | None): Surface of this monomer in
                place of the reference one; the monomer keeps the diameter
                of the reference surface.
            rot (np.ndarray | None): ``(4,)`` quaternion ``(w, x, y, z)``
                of the monomer, used as given; ``None`` orients the
                monomer by the normal.

        Returns:
            tuple[np.ndarray, np.ndarray, np.ndarray, Monomer] | None:
            ``(r, t, q, monomer)``, the arguments of
            :meth:`Polymer.add_monomer`: the ``(3,)`` position, the
            ``(3,)`` step from the tail, the quaternion and the placed
            :class:`Monomer`. ``None`` if no draw fell in the shell or the
            candidate failed a test.

        Raises:
            ValueError: If ``fix_dst`` is given and is not positive; or,
                for a candidate that passed the chain test, if ``voi`` is
                given and ``v_size`` is not positive.
            TypeError: For a drawn vertex, if ``ext_surf`` is given and is
                not a ``vtk.vtkPolyData``; or, for a candidate that passed
                the chain test, if ``voi`` is given and is not an
                ``np.ndarray`` of bool.
        """

        if fix_dst is None:
            hold_l = self.__l
        else:
            hold_l = fix_dst
        r = gen_uni_s2_sample_on_poly(self._r[-1], hold_l, 2, self.__poly)
        if r is None:
            return None
        r = np.asarray(r)
        t = r - self._r[-1]

        if rot is None:
            hold_n = find_point_on_poly(r, self.__poly)[1]
            q = gen_rand_quaternion_on_vector(hold_n)
        else:
            q = rot

        if ext_surf is None:
            hold_m = Monomer(self._m_surf, self._m_diam)
        else:
            hold_m = Monomer(ext_surf, self._m_diam)
        hold_m.rotate_q(q)
        hold_m.translate(r)

        if self.overlap_polymer(hold_m, over_tolerance=over_tolerance):
            return None
        if voi is not None:
            if hold_m.overlap_voi(voi, v_size, over_tolerance=over_tolerance):
                return None

        return r, t, q, hold_m
