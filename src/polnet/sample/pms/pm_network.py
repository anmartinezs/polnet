"""SAWLC polymer network constrained to a membrane surface.

Defines :class:`NetSAWLCPoly`, the membrane-bound counterpart
of :class:`~polnet.sample.pns.pn_network.NetSAWLC`.  Monomers
are placed by sampling insertion points directly on the VTK
PolyData surface that represents the lipid bilayer.
"""

from typing import TYPE_CHECKING

from ..pns.pn_network import NetSAWLC
from ...utils.poly import poly_reverse_normals

if TYPE_CHECKING:
    import numpy as np
    import vtk


class NetSAWLCPoly(NetSAWLC):
    """SAWLC network whose monomers sit on the vertices of a surface mesh.

    The membrane-bound counterpart of :class:`NetSAWLC`, which does the
    work: here ``poly`` is required and, with ``reverse_normals``, replaced
    by a copy with its normals reversed. With a mesh, the occupancy is
    counted by area: the monomers' cross-sections, ``pi * (d / 2) ** 2``
    each for a monomer surface of diameter ``d``, over the area of ``poly``.

    Args:
        voi (np.ndarray): ``(X, Y, Z)`` VOI. A bool array is held as given,
            not copied, and the placed monomers are carved out of it; any
            other dtype is binarised as ``voi > 0`` into a new array.
        v_size (float): Voxel size in A.
        l_length (float): Link length in A.
        m_surf (vtk.vtkPolyData): Monomer collision surface, in A.
        max_p_length (float): Maximum polymer length in A.
        occ (float): Target occupancy, a percentage in ``[0, 100]``.
        poly (vtk.vtkPolyData): The membrane surface, with point normals,
            its points in A.
        reverse_normals (bool): Whether the normals of ``poly`` are reversed
            before the monomers are oriented along them.
        over_tolerance (float): Allowed overlap, a fraction in ``[0, 1]`` of
            a monomer's surface vertices.
        svol (np.ndarray | None): Bool sub-volume of one monomer, ``True``
            outside it, which :meth:`build_network` carves out of the VOI.
            Needed by then: with ``None`` it raises ``TypeError`` at the
            first seed that passes the VOI check.
        tries_mmer (int): Attempt budget of one polymer, the seed included.
        tries_pmer (int): The network stops after ``tries_pmer + 1``
            consecutive seeds rejected by the VOI check.

    Raises:
        ValueError: If ``poly`` is ``None``, if ``l_length`` is not positive,
            if ``max_p_length`` is negative, if ``occ`` is outside
            ``[0, 100]`` or ``over_tolerance`` outside ``[0, 1]``, or if
            ``tries_mmer`` or ``tries_pmer`` is below 1.
        TypeError: If ``poly`` or ``m_surf`` is not a ``vtkPolyData``.
    """

    def __init__(
        self,
        voi: "np.ndarray",
        v_size: float,
        l_length: float,
        m_surf: "vtk.vtkPolyData",
        max_p_length: float,
        occ: float,
        poly: "vtk.vtkPolyData",
        reverse_normals: bool = True,
        over_tolerance: float = 0,
        svol: "np.ndarray | None" = None,
        tries_mmer: int = 50,
        tries_pmer: int = 10,
    ) -> None:
        if poly is None:
            raise ValueError("NetSAWLCPoly requires a membrane poly surface.")
        if reverse_normals:
            poly = poly_reverse_normals(poly)
        super().__init__(
            voi=voi,
            v_size=v_size,
            l_length=l_length,
            m_surf=m_surf,
            max_p_length=max_p_length,
            occ=occ,
            over_tolerance=over_tolerance,
            poly=poly,
            svol=svol,
            tries_mmer=tries_mmer,
            tries_pmer=tries_pmer,
        )
