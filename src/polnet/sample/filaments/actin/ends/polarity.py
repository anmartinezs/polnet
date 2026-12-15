"""Filament end sites and polarity labels, pure.

Contains :class:`EndSite`, the barbed and pointed end sites of one
filament (:func:`end_sites`), and the per-row polarity labels
(:func:`end_labels`) with their constants.

Local +z of the placed subunit frame points to the barbed end: in the
8F8P template, subdomains 2 and 4 face the pointed end. The
worm-like-chain walk advances along +z, so the growth head, the last
monomer placed, is the barbed end, and the seed, the first monomer
placed, is the pointed end. A branch daughter's row 0 is the Arp2/3
complex (``mmer_id`` 1, prepended by ``HelixFiber.__init__`` through
``pre_mmer``), so its first actin subunit is row ``first_actin`` = 1
and its pointed end is occupied by the complex rather than free.

A site's own frame is the terminal subunit's placed frame, so the
barbed direction of any subunit is ``R(q) e_z``.

Pure module: only ``numpy``, ``dataclasses`` and
``polnet.utils.affine`` are imported. No VTK, no
:class:`~polnet.sample.polymers.Polymer`, and no
:mod:`~polnet.sample.filaments.actin.network` or ``.filament``.
"""

from dataclasses import dataclass
from typing import TYPE_CHECKING

import numpy as np

from .....utils.affine import rot_vect_quat

if TYPE_CHECKING:  # annotations only
    import numpy.typing as npt

#: Name of the point-data array ``network.get_skel`` adds to the
#: line skeleton (mirrors ``polymers.network.NET_TYPE_STR``).
ACT_END_STR = "act_end"

#: Interior monomer, not a filament end.
END_INTERIOR = 0
#: Barbed terminus (growth head, the last monomer placed).
END_BARBED = 1
#: Free pointed terminus (seed monomer, no Arp2/3 complex).
END_POINTED = 2
#: Pointed terminus occupied by the branch's own Arp2/3 complex.
END_POINTED_ARP = 3

_Z = np.asarray((0.0, 0.0, 1.0))


@dataclass(frozen=True)
class EndSite:
    """A filament end, with the terminal subunit's own placed frame.

    Attributes:
        point (np.ndarray): On-axis centre of the terminal
            subunit (3 elements).
        quat (np.ndarray): Unit quaternion (w, x, y, z) of the
            terminal subunit's placed frame.
        kind (str): ``"barbed"`` or ``"pointed"``.
        occupied (bool): True when the site is not free, e.g. a
            branch daughter's pointed end, which is occupied by the
            Arp2/3 complex.
    """

    point: np.ndarray
    quat: np.ndarray
    kind: str
    occupied: bool

    @property
    def axis(self) -> np.ndarray:
        """Unit barbed direction of this site, ``R(quat) e_z``.

        A unit vector (3 elements) that points towards the barbed end
        whether the site is the barbed or the pointed terminus.
        """
        return rot_vect_quat(_Z, self.quat)


def end_sites(
    centres: "npt.ArrayLike", quats: "npt.ArrayLike", first_actin: int = 0
) -> tuple[EndSite, EndSite]:
    """Return the (barbed, pointed) end sites of one filament.

    Args:
        centres (npt.ArrayLike): Monomer on-axis centres, shape
            (N, 3), in placement order (row 0 is the seed, or the
            Arp2/3 complex for a branch daughter).
        quats (npt.ArrayLike): Monomer placed-frame quaternions,
            shape (N, 4), same order as centres.
        first_actin (int): Row index of the filament's first actin
            subunit: 0 for a seeded filament, 1 for a branch
            daughter whose row 0 is the Arp2/3 complex
            (default 0).

    Returns:
        tuple[EndSite, EndSite]: ``(barbed, pointed)``. ``barbed`` is the last
        row and is never occupied. ``pointed`` is row ``first_actin``; it is
        occupied when ``first_actin > 0``, i.e. when the Arp2/3 complex sits at
        row 0 of that filament.

    Raises:
        ValueError: If ``centres`` is not (N, 3), ``quats`` is not
            (N, 4) or does not have N rows, or ``first_actin`` is
            outside [0, N).
    """
    centres = np.asarray(centres)
    quats = np.asarray(quats)
    if centres.ndim != 2 or centres.shape[1] != 3:
        raise ValueError("centres must have shape (N, 3).")
    if quats.ndim != 2 or quats.shape[1] != 4:
        raise ValueError("quats must have shape (N, 4).")
    n = centres.shape[0]
    if quats.shape[0] != n:
        raise ValueError("centres and quats must have the same length.")
    if first_actin < 0 or n <= first_actin:
        raise ValueError("first_actin must be in [0, N).")

    barbed = EndSite(
        point=np.array(centres[-1]),
        quat=np.array(quats[-1]),
        kind="barbed",
        occupied=False,
    )
    pointed = EndSite(
        point=np.array(centres[first_actin]),
        quat=np.array(quats[first_actin]),
        kind="pointed",
        occupied=first_actin > 0,
    )
    return barbed, pointed


def end_labels(n_rows: int, first_actin: int = 0) -> np.ndarray:
    """Per-row polarity label for a filament's monomer rows.

    Row order runs pointed to barbed (placement order), matching the
    skeleton's line point order.

    Args:
        n_rows (int): Total number of rows (monomers, including the
            Arp2/3 complex row for a branch daughter).
        first_actin (int): Row index of the filament's first actin
            subunit (default 0; see :func:`end_sites`).

    Returns:
        np.ndarray: int32 array of length ``n_rows``: ``END_INTERIOR``
        everywhere except row ``n_rows - 1`` (``END_BARBED``) and row
        ``first_actin`` (``END_POINTED`` when ``first_actin`` is 0,
        ``END_POINTED_ARP`` when it is > 0; the Arp2/3 rows before it stay
        ``END_INTERIOR``). When ``n_rows == first_actin + 1`` (a single actin
        unit) that row is labelled ``END_BARBED``, not pointed.

    Raises:
        ValueError: If ``first_actin`` is outside [0, ``n_rows``).
    """
    if first_actin < 0 or n_rows <= first_actin:
        raise ValueError("first_actin must be in [0, n_rows).")
    labels = np.zeros(n_rows, dtype=np.int32)
    labels[-1] = END_BARBED
    if n_rows > first_actin + 1:
        labels[first_actin] = (
            END_POINTED_ARP if first_actin > 0 else END_POINTED
        )
    return labels
