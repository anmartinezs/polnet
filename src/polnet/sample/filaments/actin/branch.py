"""Branch-site data record for the actin filament network.

Defines :class:`Branch`, the plain record
:class:`~polnet.sample.filaments.actin.network.NetHelixFiberB`
creates when it selects a branching site on an existing mother
polymer.
"""

from dataclasses import (
    dataclass,
    field,
)
from typing import TYPE_CHECKING

import numpy as np

from ....utils.affine import poly_translate
from ....utils.utils import point_to_poly

if TYPE_CHECKING:  # annotations only
    import vtk


@dataclass
class Branch:
    """Data record for a branching site in a fiber network.

    Attributes:
        point (np.ndarray): Branch point, 3 elements: the surface
            centroid of the mother subunit (default the origin).
        s_pmer_id (int): Index of the source (mother) polymer; must
            be >= 0.
        s_mmer_id (int): Index of the mother subunit in that
            polymer; must be >= 0.
        t_pmer_id (int | None): Index of the target (daughter)
            polymer, None until it is set; must be >= 0.
        anchor (np.ndarray | None): On-axis point of the mother
            subunit, which is not ``point``.
        frame (np.ndarray | None): World matrix of the mother
            subunit's canonical frame S.

    Raises:
        ValueError: If ``point`` does not have 3 elements, or an id
            is negative.
    """

    point: np.ndarray = field(default_factory=lambda: np.zeros(3))
    s_pmer_id: int = 0
    s_mmer_id: int = 0
    t_pmer_id: int | None = None
    #: On-axis anchor, ``get_mmer_center(s_mmer_id)`` of the mother
    #: subunit, NOT ``point`` above (the surface centroid, ~15.8 A
    #: off-axis). Set by ``NetHelixFiberB.__gen_random_branch``.
    anchor: np.ndarray | None = None
    #: World matrix of the mother subunit's canonical frame S,
    #: ``R(q_m) . Rz(ACT_LOCAL_AZIMUTH)``. Set by
    #: ``NetHelixFiberB.__gen_random_branch``.
    frame: np.ndarray | None = None

    def __post_init__(self) -> None:
        if not hasattr(self.point, "__len__") or len(self.point) != 3:
            raise ValueError("point must have exactly 3 elements.")
        self.point = np.asarray(self.point, dtype=float)
        if self.s_pmer_id < 0 or self.s_mmer_id < 0:
            raise ValueError("s_pmer_id and s_mmer_id must be >= 0.")
        if self.t_pmer_id is not None and self.t_pmer_id < 0:
            raise ValueError("t_pmer_id must be >= 0.")

    def set_t_pmer(self, t_pmer_id: int) -> None:
        """Set the target (child) polymer ID.

        Args:
            t_pmer_id (int): Non-negative polymer index.

        Raises:
            ValueError: If t_pmer_id < 0.
        """
        if t_pmer_id < 0:
            raise ValueError("t_pmer_id must be >= 0.")
        self.t_pmer_id = t_pmer_id

    def get_vtp(
        self, shape_vtp: "vtk.vtkPolyData | None" = None
    ) -> "vtk.vtkPolyData":
        """Return a vtkPolyData glyph for this branch.

        Args:
            shape_vtp (vtk.vtkPolyData | None): Glyph shape
                translated to the branch point. None (default)
                returns a single-vertex poly at the branch point.

        Returns:
            vtk.vtkPolyData: Glyph polygon dataset.
        """
        if shape_vtp is None:
            return point_to_poly(self.point)
        return poly_translate(shape_vtp, self.point)
