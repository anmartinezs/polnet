"""Derived quantities of the actin model.

Contains the functions that derive a model constant from others:

- :func:`azimuth_step_deg` and :func:`period_from_twist` give the
  azimuthal step and the helix period from the twist per subunit.
- :func:`intra_overlap_floor` gives the lowest intra-filament
  overlap tolerance that admits more than one subunit per filament,
  because consecutive subunits interdigitate.

:func:`intra_overlap_floor` is the one function here that touches a
``vtkPolyData``, because the floor is a property of the subunit
surface. The factory calls it once per build, not inside the growth
loop.
"""

from typing import TYPE_CHECKING

import numpy as np

from . import frames
from ...polymers import Monomer
from ....utils.poly import poly_diam

if TYPE_CHECKING:  # annotations only
    import vtk


def azimuth_step_deg(twist_deg: float) -> float:
    """Azimuthal advance per subunit, from the signed twist.

    The placement recurrence needs a positive helix period, so a
    left-handed twist (F-actin: -166.62 deg) is taken as the same
    rotation in the positive sense, ``twist_deg mod 360``. A twist
    that is 0 mod 360 gives no azimuthal advance, i.e. no helix, and
    is rejected.

    Args:
        twist_deg (float): Signed helical twist per subunit, in
            degrees (``ACT_TWIST_DEG``).

    Returns:
        float: The azimuthal step ``Delta zeta`` in degrees,
        ``twist_deg mod 360``.

    Raises:
        ValueError: If ``twist_deg`` is 0 modulo 360.
    """
    step = twist_deg % 360.0
    if step == 0.0:
        raise ValueError(
            "twist_deg must not be 0 modulo 360: a zero azimuthal "
            "advance produces no helix."
        )
    return step


def period_from_twist(mz_len: float, twist_deg: float) -> float:
    """Axial period of one full turn, from the twist.

    ``H = 360 * Delta z / Delta zeta``, with ``Delta zeta`` from
    :func:`azimuth_step_deg`.

    Args:
        mz_len (float): Axial rise per subunit.
        twist_deg (float): Signed helical twist per subunit, in
            degrees.

    Returns:
        float: The helix period ``H``, in the same units as ``mz_len``.

    Raises:
        ValueError: If ``twist_deg`` is 0 modulo 360.
    """
    return 360.0 * mz_len / azimuth_step_deg(twist_deg)


def intra_overlap_floor(
    m_surf: "vtk.vtkPolyData",
    mz_len: float,
    hp_len: float,
    margin_vertices: int = 1,
) -> float:
    """Intra-filament overlap floor forced by interdigitation.

    Consecutive subunits overlap because the subunit is longer than
    its axial rise, so a tolerance of 0 would admit one unit per
    filament. This function measures the lowest tolerance that does
    not: the largest fraction of the vertices of an earlier unit
    that lie inside the newest unit, plus a margin, for a straight
    filament.

    Args:
        m_surf (vtk.vtkPolyData): Monomer reference surface.
        mz_len (float): Axial rise per subunit.
        hp_len (float): Helix period length (rise for one full 360
            deg turn).
        margin_vertices (int): Extra vertex-count margin added to
            the measured worst-case overlap fraction (default 1).

    Returns:
        float: The overlap-fraction floor, at most 1.0; 0.0 if no neighbour
        falls within the candidate's diameter.
    """
    # Reproduces what Polymer.overlap_polymer tests during growth of
    # a straight filament: the candidate is built at the origin,
    # aligned by place_frame(z, 0.0) with z = (0, 0, 1); earlier
    # units k = 1, 2, ... are built at (0, 0, -k * mz_len), rotated
    # by place_frame(z, -k * spin_step_deg(mz_len, hp_len)), for as
    # long as k * mz_len <= candidate.diameter. The guard of
    # overlap_polymer compares the diameter with the centre-of-mass
    # distance, which for an off-axis subunit is not exactly
    # k * mz_len; using k * mz_len admits a neighbour that the real
    # template would place a little closer or farther, and
    # margin_vertices covers the curvature of a real filament that
    # this straight-line reconstruction cannot.
    z = np.asarray((0.0, 0.0, 1.0))
    astep = frames.spin_step_deg(mz_len, hp_len)

    diam = poly_diam(m_surf)
    candidate = Monomer(m_surf, diam)
    candidate.rotate_q(frames.place_frame(z, 0.0))

    n_vertices = m_surf.GetNumberOfPoints()
    fractions = []
    k = 1
    while k * mz_len <= candidate.diameter:
        earlier = Monomer(m_surf, diam)
        earlier.rotate_q(frames.place_frame(z, -k * astep))
        earlier.translate((0.0, 0.0, -k * mz_len))
        fractions.append(candidate.overlap_fraction(earlier))
        k += 1

    if not fractions:
        return 0.0
    return min(1.0, max(fractions) + margin_vertices / n_vertices)
