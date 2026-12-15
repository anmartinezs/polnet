"""Membrane proteins placed on an atomistic lipid membrane.

The membrane's signed distance field frames every monomer
(``sample/membranes/protein_frame.py``): the anchor is on the level set
``d = s * depth``, the template's ``+z`` goes to ``s * grad d``, and the
monomer's membrane domain, which :meth:`Monomer.overlap_voi` skips, is the
membrane's band ``|d| <= d_max`` plus everything beyond it on the
template's ``-z`` side. The candidate points are vertices of the
membrane's mid-surface mesh (seed: a random vertex; next monomer: a vertex
in the shell around the tail).

Contains:

- :class:`SAWLCPolyField`: a SAWLC chain whose monomers are framed by
  the field.
- :class:`NetSAWLCPolyField`: the network of such chains that places one
  ``.pms`` on one lipid membrane.
"""

from __future__ import annotations

from collections.abc import Sequence
from typing import TYPE_CHECKING

import numpy as np
from vtk.util import numpy_support

from ..membranes.field import ScalarField
from ..membranes.lipids import field_values_at
from ..membranes.protein_frame import (
    membrane_domain_mask,
    protein_pose,
    side_sign,
    surface_frame,
)
from ..pns.swalc import SAWLCPoly
from ..polymers import Monomer
from ..polymers.monomer import MB_DOMAIN_FIELD_STR
from ...utils.poly import gen_uni_s2_sample_on_poly
from .pm_network import NetSAWLCPoly

if TYPE_CHECKING:
    import vtk


class SAWLCPolyField(SAWLCPoly):
    """SAWLC chain on a lipid membrane, framed by its distance field.

    A monomer's anchor is its candidate point moved onto the level set
    ``d = s * depth_a`` (``s`` is ``+1`` for ``"outer"``, ``-1`` for
    ``"inner"``) and its ``+z`` goes along ``s * grad d``, spun by a random
    azimuth. Its ``mb_domain`` point array is rewritten from the field: a
    vertex is in the membrane domain when its nearest voxel centre lies in
    the band ``|d| <= d_max`` or beyond it on the template's ``-z`` side.
    The constructor places the seed (:meth:`set_reference`).

    Args:
        poly (vtk.vtkPolyData): The membrane's mid-surface mesh; supplies
            the candidate points only, no normal of it is read.
        l_length (float): Link length in A.
        m_surf (vtk.vtkPolyData): Monomer collision surface, template
            local frame (transmembrane axis ``+z``).
        field (ScalarField): The membrane's signed distance field, on the
            VOI grid.
        d_max (float): The membrane's band half-width in A.
        side (str): ``"outer"`` or ``"inner"``, in upper or lower case.
        depth_a (float): Anchor height along the template's ``+z`` above
            the mid-surface, in A.
        p0 (Sequence[float]): ``(3,)`` seed point in A.
        id0 (int): Type id of the seed monomer.
        code (str): Code of the seed monomer.
        rot (np.ndarray | None): ``(4,)`` quaternion ``(w, x, y, z)`` of the
            seed, used as given; ``None`` takes the pose from the field.

    Raises:
        ValueError: If ``side`` is neither ``"outer"`` nor ``"inner"``, if
            ``l_length`` or the diameter of ``m_surf`` is not positive, or
            as :meth:`set_reference` raises for the seed.
        TypeError: If ``poly`` is not a ``vtkPolyData``, or as
            :meth:`set_reference` raises for the seed.
    """

    def __init__(
        self,
        poly: "vtk.vtkPolyData",
        l_length: float,
        m_surf: "vtk.vtkPolyData",
        field: ScalarField,
        d_max: float,
        side: str = "outer",
        depth_a: float = 0.0,
        p0: Sequence[float] = (0, 0, 0),
        id0: int = 0,
        code: str = "",
        rot: np.ndarray | None = None,
    ) -> None:
        # set before SAWLCPoly.__init__, which places the seed through
        # the overridden set_reference
        self._field = field
        self._d_max = float(d_max)
        self._side = side
        self._sign = side_sign(side)
        self._depth_a = float(depth_a)
        self._poly = poly
        self._l = l_length
        super().__init__(
            poly, l_length, m_surf, p0=p0, id0=id0, code=code, rot=rot
        )

    def _frame(self, point: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """Anchor and outward normal for one candidate point."""
        anchors, normals = surface_frame(
            self._field, point, self._side, self._depth_a
        )
        return anchors[0], normals[0]

    def _place(
        self,
        anchor: np.ndarray,
        normal: np.ndarray,
        rot: np.ndarray | None,
        m_surf: "vtk.vtkPolyData",
    ) -> tuple[np.ndarray, Monomer]:
        """Pose a monomer on ``anchor`` and mark its membrane domain.

        The azimuth is drawn from the global ``np.random`` stream, as
        ``gen_rand_quaternion_on_vector`` does for :class:`SAWLCPoly`:
        reproducible from ``global.seed``, not a per-entity stream like
        the lipids'.
        """
        if rot is None:
            q = protein_pose(
                normal, 2.0 * np.pi * np.random.random() - np.pi, self._side
            )
        else:
            q = rot
        monomer = Monomer(m_surf, self._m_diam)
        monomer.rotate_q(q)
        monomer.translate(anchor)
        self._mark_membrane_domain(monomer)
        return q, monomer

    def _mark_membrane_domain(self, monomer: Monomer) -> None:
        """Overwrite the monomer's ``mb_domain`` array from the field.

        The domain ``PmGen`` marks on the template (``z_local <= h``,
        the template's half-thickness in whole voxels) does not match
        the band the membrane carved out of the VOI, so vertices between
        the two would read as overlap.

        A vertex is in the membrane domain, hence skipped by
        :meth:`Monomer.overlap_voi`, when the voxel that check reads for it
        (its nearest voxel centre) is in the band ``|d| <= d_max``
        (:func:`membrane_domain_mask`): the exclusion matches the carved
        band voxel for voxel. Evaluated at the vertex itself, a vertex just
        outside the band whose nearest voxel was carved by it would still
        read as overlap.

        The domain also covers everything beyond the band on the
        template's ``-z`` side (``s * d < -d_max``), which is therefore
        never checked against the VOI.
        """
        poly = monomer.vtp
        xyz = numpy_support.vtk_to_numpy(poly.GetPoints().GetData())
        v_size = float(self._field.spacing)
        # the same rounding overlap_voi applies (voxel centres = field nodes)
        centres = np.round(xyz.astype(np.float64) * (1.0 / v_size)) * v_size
        domain = membrane_domain_mask(self._field, centres, self._d_max)
        domain |= (
            self._sign * field_values_at(self._field, centres) < -self._d_max
        )
        array = numpy_support.numpy_to_vtk(
            domain.astype(np.float32), deep=True
        )
        array.SetName(MB_DOMAIN_FIELD_STR)
        poly.GetPointData().AddArray(array)

    def set_reference(
        self,
        p0: Sequence[float] = (0.0, 0.0, 0),
        id0: int = 0,
        code0: str = "",
        rot: np.ndarray | None = None,
    ) -> None:
        """Append the seed monomer, framed by the field.

        ``p0`` is moved onto the level set ``d = s * depth_a``
        (:func:`~polnet.sample.membranes.protein_frame.surface_frame`); it
        is not snapped to a vertex of the mesh. The constructor calls this
        on the empty chain.

        Args:
            p0 (Sequence[float]): ``(3,)`` seed point in A.
            id0 (int): Type id of the seed monomer.
            code0 (str): Code of the seed monomer.
            rot (np.ndarray | None): ``(4,)`` quaternion ``(w, x, y, z)``,
                used as given; ``None`` takes the pose from the field, its
                azimuth drawn from ``np.random``.

        Raises:
            ValueError: If ``p0`` does not have 3 elements, if ``rot`` is
                given and does not have 4, or if the field gives no finite
                normal for the seed (its gradient vanishes there).
            TypeError: If ``rot`` is given and is not an ``np.ndarray``.
        """
        if not hasattr(p0, "__len__") or len(p0) != 3:
            raise ValueError("p0 must have exactly 3 elements.")
        if rot is not None and (not hasattr(rot, "__len__") or len(rot) != 4):
            raise ValueError("rot must have exactly 4 elements.")
        anchor, normal = self._frame(np.asarray(p0, dtype=np.float64))
        if not np.all(np.isfinite(normal)):
            raise ValueError(
                f"no membrane normal at the seed {tuple(p0)}: the distance "
                "field's gradient vanishes there."
            )
        q, monomer = self._place(anchor, normal, rot, self._m_surf)
        self._p = anchor
        self.add_monomer(
            anchor,
            np.asarray((0.0, 0.0, 0.0)),
            q,
            monomer,
            mmer_id=id0,
            code=code0,
        )

    def gen_new_monomer(
        self,
        over_tolerance: float = 0,
        voi: np.ndarray | None = None,
        v_size: float = 1,
        fix_dst: float | None = None,
        ext_surf: "vtk.vtkPolyData | None" = None,
        rot: np.ndarray | None = None,
    ) -> tuple[np.ndarray, np.ndarray, np.ndarray, Monomer] | None:
        """Try the next monomer on a mesh vertex in the shell about the tail.

        The candidate is a vertex of ``poly`` drawn in the shell of mean
        radius the link length (``fix_dst`` when given) and thickness 2 A,
        then moved onto the level set and posed like the seed.

        Args:
            over_tolerance (float): Allowed overlap, a fraction of the
                monomer's surface vertices.
            voi (np.ndarray | None): Bool VOI the monomer must stay in;
                ``None`` skips that check.
            v_size (float): Voxel size of ``voi`` in A.
            fix_dst (float | None): Mean radius of the shell in A, in place
                of the link length.
            ext_surf (vtk.vtkPolyData | None): Monomer surface to pose in
                place of the chain's.
            rot (np.ndarray | None): ``(4,)`` quaternion ``(w, x, y, z)``,
                used as given; ``None`` takes the pose from the field.

        Returns:
            tuple[np.ndarray, np.ndarray, np.ndarray, Monomer] | None:
            ``(anchor, t, q, monomer)``, the anchor, its offset
            from the tail, the quaternion and the posed :class:`Monomer`,
            which is not appended to the chain. ``None`` for a failed try: no
            vertex drawn in the shell, no finite normal at the candidate, or
            an overlap with the chain or the VOI beyond the tolerance.

        Raises:
            ValueError: If the mean radius of the shell is not positive, or
                if the VOI check is reached and ``v_size`` is not positive.
            TypeError: If the VOI check is reached and ``voi`` is not a
                bool ``np.ndarray``.
        """
        hold_l = self._l if fix_dst is None else fix_dst
        r = gen_uni_s2_sample_on_poly(self._r[-1], hold_l, 2, self._poly)
        if r is None:
            return None
        anchor, normal = self._frame(np.asarray(r, dtype=np.float64))
        if not np.all(np.isfinite(normal)):
            return None
        t = anchor - self._r[-1]
        q, hold_m = self._place(
            anchor, normal, rot, self._m_surf if ext_surf is None else ext_surf
        )

        if self.overlap_polymer(hold_m, over_tolerance=over_tolerance):
            return None
        if voi is not None:
            if hold_m.overlap_voi(voi, v_size, over_tolerance=over_tolerance):
                return None

        return anchor, t, q, hold_m


class NetSAWLCPolyField(NetSAWLCPoly):
    """:class:`NetSAWLCPoly` whose chains are :class:`SAWLCPolyField`.

    One network places one ``.pms`` on one lipid membrane: ``poly`` is that
    membrane's mid-surface mesh and ``field`` / ``d_max`` its distance field
    and band. The chains read no mesh normal, so the normals of ``poly``
    are left as they are.

    Args:
        voi (np.ndarray): ``(X, Y, Z)`` VOI, as in :class:`NetSAWLCPoly`.
        v_size (float): Voxel size in A.
        l_length (float): Link length in A.
        m_surf (vtk.vtkPolyData): Monomer collision surface in A, template
            local frame (transmembrane axis ``+z``).
        max_p_length (float): Maximum polymer length in A.
        occ (float): Target occupancy, a percentage in ``[0, 100]`` of the
            area of ``poly``.
        poly (vtk.vtkPolyData): The membrane's mid-surface mesh in A, whose
            vertices are the candidate points.
        field (ScalarField): The membrane's signed distance field, whose
            spacing must be ``v_size``.
        d_max (float): The membrane's band half-width in A.
        side (str): ``"outer"`` or ``"inner"``, in upper or lower case.
        depth_a (float): Anchor height along the template's ``+z`` above
            the mid-surface, in A.
        over_tolerance (float): Allowed overlap, a fraction in ``[0, 1]`` of
            a monomer's surface vertices.
        svol (np.ndarray | None): Bool sub-volume of one monomer, needed
            by :meth:`build_network` as in :class:`NetSAWLCPoly`.
        tries_mmer (int): Attempt budget of one polymer, the seed included.
        tries_pmer (int): The network stops after ``tries_pmer + 1``
            consecutive seeds rejected by the VOI check.

    Raises:
        ValueError: If ``side`` is neither ``"outer"`` nor ``"inner"``, if
            the spacing of ``field`` is not ``v_size`` (``np.isclose``), or
            as :class:`NetSAWLCPoly` raises.
        TypeError: If ``poly`` or ``m_surf`` is not a ``vtkPolyData``.
    """

    def __init__(
        self,
        voi: np.ndarray,
        v_size: float,
        l_length: float,
        m_surf: "vtk.vtkPolyData",
        max_p_length: float,
        occ: float,
        poly: "vtk.vtkPolyData",
        field: ScalarField,
        d_max: float,
        side: str = "outer",
        depth_a: float = 0.0,
        over_tolerance: float = 0,
        svol: np.ndarray | None = None,
        tries_mmer: int = 50,
        tries_pmer: int = 10,
    ) -> None:
        side_sign(side)
        if not np.isclose(float(field.spacing), float(v_size)):
            raise ValueError(
                f"membrane field spacing {field.spacing} A is not the VOI "
                f"voxel size {v_size} A."
            )
        self._field = field
        self._d_max = float(d_max)
        self._side = side
        self._depth_a = float(depth_a)
        # the field path reads no mesh normal, so nothing to reverse
        super().__init__(
            voi=voi,
            v_size=v_size,
            l_length=l_length,
            m_surf=m_surf,
            max_p_length=max_p_length,
            occ=occ,
            poly=poly,
            reverse_normals=False,
            over_tolerance=over_tolerance,
            svol=svol,
            tries_mmer=tries_mmer,
            tries_pmer=tries_pmer,
        )

    def _new_polymer(
        self,
        poly: "vtk.vtkPolyData",
        l_length: float,
        m_surf: "vtk.vtkPolyData",
        p0: np.ndarray,
        rot: np.ndarray | None,
    ) -> SAWLCPolyField:
        """Start a :class:`SAWLCPolyField` chain at ``p0``."""
        return SAWLCPolyField(
            poly,
            l_length,
            m_surf,
            self._field,
            self._d_max,
            side=self._side,
            depth_a=self._depth_a,
            p0=p0,
            rot=rot,
        )
