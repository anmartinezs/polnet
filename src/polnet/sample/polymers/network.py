"""Abstract network of polymer chains inside a 3-D VOI.

Defines :class:`Network`, the abstract base class for all polymer
network types.  Subclasses implement :meth:`build_network` to
distribute chains within a volumetric occupancy limit.
"""

from abc import (
    ABC,
    abstractmethod,
)
from collections.abc import Iterable, Sequence
from typing import TYPE_CHECKING

import numpy as np
import vtk

from .monomer import Monomer
from ...utils.affine import tomo_rotate
from ...utils.utils import insert_svol_tomo

if TYPE_CHECKING:  # annotations only: no run-time use of Polymer here
    from .polymer import Polymer

NET_TYPE_STR = "net_type"


class Network(ABC):
    """Abstract network of polymers placed in a VOI.

    A subclass implements :meth:`build_network` and registers each
    polymer with :meth:`add_polymer`. The network keeps the occupancy
    reached (:attr:`polymer_occupancy`) and a cache of the centre, the
    diameter and the owner polymer of every registered monomer
    (:attr:`placed_monomer_geom`, :attr:`placed_monomer_owner`), which
    ``Monomer.overlap_net`` reads.

    Args:
        voi (np.ndarray): ``(X, Y, Z)`` VOI, True (or above 0) where the
            polymers may be; :meth:`set_voi` says what is held of it.
        v_size (float): Voxel size in A.
        svol (np.ndarray | Sequence[np.ndarray] | None): Reference
            sub-volume(s) of the monomer, held as given in ``_svol``.

    Raises:
        TypeError: If ``svol`` is given and has no ``__len__``, as a
            number does not.

    Attributes:
        _voi (np.ndarray): The bool VOI (:meth:`set_voi`).
        _vol (float): VOI volume in A^3, its True voxels times
            ``v_size ** 3``. It is counted once, at construction:
            neither :meth:`set_voi` nor :meth:`add_monomer_to_voi`
            updates it.
        _v_size (float): Voxel size in A.
        _pl_occ (float): Occupancy reached, in percent.
        _pl (list[Polymer]): The registered polymers.
        _pl_nmmers (list[int]): Monomer count of each polymer when it
            was registered, plus those of :meth:`append_monomers`.
        _svol (np.ndarray | Sequence[np.ndarray] | None): The monomer
            sub-volume(s), ``svol`` as given.
        _min_nmmer (int): Fewest monomers of a polymer that is kept
            (:meth:`set_min_nmmer`); 1 at construction.
        _poly_area (float): Total area for the occupancy by area; 0
            here, for a subclass to set.
        _pmer_fails (int): Failed polymer attempts; 0 here, for a
            subclass to count.
    """

    def __init__(
        self,
        voi: np.ndarray,
        v_size: float,
        svol: np.ndarray | Sequence[np.ndarray] | None = None,
    ) -> None:
        self.set_voi(voi)
        # float cast avoids overflow warning on Windows for large VOIs
        self._vol = float((self._voi > 0).sum()) * v_size * v_size * v_size
        self._v_size = v_size
        self._pl_occ = 0
        self._pl: "list[Polymer]" = []
        self._pl_nmmers: list[int] = []
        self._svol = svol
        if self._svol is not None:
            if not hasattr(svol, "__len__"):
                if not isinstance(self._svol, np.ndarray):
                    raise TypeError("svol must be a numpy array.")
        self._min_nmmer = 1
        self._poly_area = 0
        self._pmer_fails = 0
        # Collision-check cache: flat arrays of centroids and
        # diameters of every placed monomer, plus a parallel list of
        # the Monomer objects themselves (for the rare mesh-test
        # fallback).  Grown incrementally by add_polymer() and, for
        # monomers appended to an already-registered polymer (e.g.
        # decorations), by append_monomers().
        self._cached_centers = np.empty((0, 3), dtype=float)
        self._cached_diams = np.empty((0,), dtype=float)
        self._cached_mmers: list[Monomer] = []
        # Owning polymer index for every cached monomer, parallel to
        # the arrays above.
        self._cached_owner = np.empty(0, dtype=int)

    def set_min_nmmer(self, min_nmmer: int) -> None:
        """Set the fewest monomers a polymer needs to be kept.

        This class only stores the value. Of the networks, the actin one
        reads it, registering only the polymers that reach it;
        :class:`~polnet.sample.pns.pn_network.NetSAWLC` does not.

        Args:
            min_nmmer (int): The count, stored as ``int(min_nmmer)``.
        """
        self._min_nmmer = int(min_nmmer)

    def set_voi(self, voi: np.ndarray) -> None:
        """Replace the VOI of the network.

        The VOI volume counted at construction is not updated.

        Args:
            voi (np.ndarray): The new VOI. A bool array is held as given,
                not copied, so :meth:`add_monomer_to_voi` carves the
                caller's array; an array of any other dtype is binarised
                into a new one, ``voi > 0``.
        """
        if voi.dtype != bool:
            self._voi = voi > 0
        else:
            self._voi = voi

    @property
    def pmer_fails(self) -> int:
        """Failed polymer attempts, as the subclass counts them."""
        return self._pmer_fails

    @property
    def pmers_list(self) -> "list[Polymer]":
        """The registered polymers in order; the list, not a copy."""
        return self._pl

    @property
    def placed_monomer_geom(
        self,
    ) -> tuple[np.ndarray, np.ndarray, list[Monomer]]:
        """Cached centres ``(M, 3)``, diameters ``(M,)`` and M monomers."""
        return self._cached_centers, self._cached_diams, self._cached_mmers

    @property
    def placed_monomer_owner(self) -> np.ndarray:
        """Index in :attr:`pmers_list` of each cached monomer's polymer."""
        return self._cached_owner

    @property
    def num_pmers(self) -> int:
        """Number of registered polymers."""
        return len(self._pl)

    @property
    def num_mmers(self) -> int:
        """Sum of the registered polymers' current monomer counts."""
        count_mmers = 0
        for pl in self._pl:
            count_mmers += pl.num_mmers
        return count_mmers

    @property
    def polymer_occupancy(self) -> float:
        """Occupancy reached, in percent (see :meth:`add_polymer`)."""
        return self._pl_occ

    @property
    def voi(self) -> np.ndarray:
        """The bool VOI as the network holds it, not a copy."""
        return self._voi

    def add_polymer(
        self, polymer: "Polymer", occ_mode: str = "volume"
    ) -> None:
        """Register a polymer and add its share to the occupancy.

        The occupancy grows by ``100 * polymer.vol / V`` in ``"volume"``
        mode, with ``V`` the VOI volume counted at construction, and by
        ``100 * polymer.get_area() / _poly_area`` in ``"area"`` mode. The
        monomers of the polymer join the collision cache with their
        centres as they are now: a monomer moved afterwards is not
        followed, and :meth:`append_monomers` is needed for those added
        to the polymer later.

        Args:
            polymer (Polymer): The polymer, with its monomers placed.
            occ_mode (str): ``"volume"``, or ``"area"`` for polymers bound
                to a membrane.

        Raises:
            ValueError: If ``occ_mode`` is neither of the two.
            ZeroDivisionError: In ``"volume"`` mode if the VOI had no True
                voxel at construction; in ``"area"`` mode if
                ``_poly_area`` is 0, as this class leaves it. The polymer
                is in :attr:`pmers_list` by then.
        """
        if occ_mode not in ("volume", "area"):
            raise ValueError("occ_mode must be 'volume' or 'area'.")
        self._pl.append(polymer)
        pmer_index = len(self._pl) - 1
        self._pl_nmmers.append(polymer.num_mmers)
        if occ_mode == "volume":
            self._pl_occ += 100.0 * (polymer.vol / self._vol)
        else:
            # get_area() is a method; vol is a property.
            self._pl_occ += 100.0 * (polymer.get_area() / self._poly_area)

        # Update collision-check cache.  Registered monomers do not
        # move, so centroids captured here stay valid; monomers added
        # to a registered polymer afterwards go through
        # append_monomers().
        new_centers = []
        new_diams = []
        new_owners = []
        for m in polymer.mmers_list:
            new_centers.append(m.center_mass)
            new_diams.append(m.diameter)
            new_owners.append(pmer_index)
            self._cached_mmers.append(m)
        if new_centers:
            self._cached_centers = np.vstack(
                (self._cached_centers, np.asarray(new_centers, dtype=float))
            )
            self._cached_diams = np.concatenate(
                (self._cached_diams, np.asarray(new_diams, dtype=float))
            )
            self._cached_owner = np.concatenate(
                (self._cached_owner, np.asarray(new_owners, dtype=int))
            )

    def append_monomers(
        self, pmer_index: int, mmers: Iterable[Monomer]
    ) -> None:
        """Extend the collision cache with a polymer's late monomers.

        For the monomers that join a polymer after :meth:`add_polymer`,
        such as the decorations of a microtubule: without this call
        ``Monomer.overlap_net`` does not see them. The caller appends them
        to the polymer itself first (``Polymer.add_monomer`` or the
        equivalent of a subclass). This method extends the cache, the
        monomer count of the polymer and the occupancy, the last always by
        volume: ``100 * sum(Monomer.vol) / V``, whatever the mode the
        polymer was registered in.

        Args:
            pmer_index (int): Index in :attr:`pmers_list` of the polymer
                they were appended to.
            mmers (Iterable[Monomer]): The appended monomers; with none,
                nothing changes.

        Raises:
            IndexError: If ``pmer_index`` is not in ``[0, num_pmers)``; a
                negative index is refused too.
            TypeError: If an element of ``mmers`` is not a ``Monomer``;
                nothing has changed by then.
        """
        if not (0 <= pmer_index < len(self._pl)):
            raise IndexError(
                f"pmer_index {pmer_index} is out of range for "
                f"{len(self._pl)} registered polymers."
            )
        mmers = list(mmers)
        if not mmers:
            return
        for m in mmers:
            if not isinstance(m, Monomer):
                raise TypeError("Every element of mmers must be a Monomer.")

        new_centers = []
        new_diams = []
        new_owners = []
        new_vol = 0.0
        for m in mmers:
            new_centers.append(m.center_mass)
            new_diams.append(m.diameter)
            new_owners.append(pmer_index)
            new_vol += m.vol
            self._cached_mmers.append(m)
        self._cached_centers = np.vstack(
            (self._cached_centers, np.asarray(new_centers, dtype=float))
        )
        self._cached_diams = np.concatenate(
            (self._cached_diams, np.asarray(new_diams, dtype=float))
        )
        self._cached_owner = np.concatenate(
            (self._cached_owner, np.asarray(new_owners, dtype=int))
        )
        self._pl_nmmers[pmer_index] += len(mmers)
        self._pl_occ += 100.0 * (new_vol / self._vol)

    @abstractmethod
    def build_network(self) -> None:
        """Fill the network with polymers; left to the subclasses.

        Raises:
            NotImplementedError: In this base class.
        """
        raise NotImplementedError(
            "Subclasses must implement build_network method."
        )

    @property
    def vtp(self) -> vtk.vtkPolyData:
        """The ``vtp`` of every polymer in one surface; empty with none."""
        if len(self._pl) == 0:
            return vtk.vtkPolyData()
        app_flt = vtk.vtkAppendPolyData()
        for pol in self._pl:
            app_flt.AddInputData(pol.vtp)
        app_flt.Update()
        return app_flt.GetOutput()

    def get_skel(
        self,
        add_verts: bool = True,
        add_lines: bool = True,
        verts_rad: float = 0,
    ) -> vtk.vtkPolyData:
        """Build the skeletons of every polymer, appended into one surface.

        The three arguments go to the ``get_skel`` of every polymer; they
        are described here as ``Polymer.get_skel`` uses them.

        Args:
            add_verts (bool): Adds a vertex cell at every monomer centre
                or, with ``verts_rad`` above 0, a sphere in its place.
            add_lines (bool): Adds a line between consecutive centres.
            verts_rad (float): Radius of the spheres, in the unit of the
                centres; 0 or less keeps the vertex cells.

        Returns:
            vtk.vtkPolyData: The ``get_skel`` of every polymer, appended
            in order; empty with no polymer.

        Raises:
            IndexError: As ``Polymer.get_skel`` raises it, if a registered
                polymer has no monomer.
        """
        if len(self._pl) == 0:
            return vtk.vtkPolyData()
        app_flt = vtk.vtkAppendPolyData()
        for pol in self._pl:
            app_flt.AddInputData(pol.get_skel(add_verts, add_lines, verts_rad))
        app_flt.Update()
        return app_flt.GetOutput()

    def insert_density_svol(
        self,
        m_svol: np.ndarray | Sequence[np.ndarray],
        tomo: np.ndarray,
        v_size: float = 1,
        merge: str = "max",
        off_svol: np.ndarray | None = None,
    ) -> None:
        """Stamp every polymer of the network into a tomogram.

        Args:
            m_svol (np.ndarray | Sequence[np.ndarray]): The reference
                sub-volumes, indexed by monomer ID. A single array stands
                for a list of one, the sub-volume of ID 0.
            tomo (np.ndarray): 3-D tomogram, modified in place.
            v_size (float): Voxel size in A.
            merge (str): How a stamp combines with ``tomo``: ``"max"``,
                ``"min"``, ``"sum"`` or ``"insert"``.
            off_svol (np.ndarray | None): ``(3,)`` offset of every stamp's
                centre, in voxels; each monomer turns it by its own
                queued rotations.

        Raises:
            TypeError: If ``m_svol`` is an ndarray that is not 3-D or is
                neither an ndarray nor an object with ``__len__``, if
                ``tomo`` is not a 3-D ndarray, or if ``off_svol`` is given
                and is not an ndarray of length 3. The sub-volumes of a
                sequence are not checked here: one that is not a 3-D
                ndarray raises it at the stamp of a monomer with a
                rotation in its queue.
            ValueError: If ``merge`` is not one of the four, or ``v_size``
                is 0 or negative.
            IndexError: If ``m_svol`` has no entry at the ID of a monomer.
        """
        if isinstance(m_svol, np.ndarray):
            if m_svol.ndim != 3:
                raise TypeError("m_svol must be a 3-D numpy array.")
        elif not hasattr(m_svol, "__len__"):
            raise TypeError(
                "m_svol must be a 3-D numpy array or a sequence of them."
            )
        if not isinstance(tomo, np.ndarray) or tomo.ndim != 3:
            raise TypeError("tomo must be a 3-D numpy array.")
        if merge not in ("max", "min", "sum", "insert"):
            raise ValueError("merge must be 'max', 'min', 'sum' or 'insert'.")
        if v_size <= 0:
            raise ValueError("v_size must be > 0.")
        if off_svol is not None:
            if not isinstance(off_svol, np.ndarray) or len(off_svol) != 3:
                raise TypeError(
                    "off_svol must be a numpy array with 3 elements."
                )

        for pl in self._pl:
            pl.insert_density_svol(
                m_svol, tomo, v_size, merge=merge, off_svol=off_svol
            )

    def add_monomer_to_voi(
        self, mmer: Monomer, mmer_svol: np.ndarray | None = None
    ) -> None:
        """Carve the footprint of a placed monomer out of the VOI, in place.

        The moves of the monomer are replayed on the footprint: each
        rotation turns it about its own centre by nearest neighbour,
        padded with its maximum, and it is stamped with its centre at the
        sum of the translations divided by the voxel size. The stamp is a
        minimum with the VOI, which becomes False where the placed
        footprint is False.

        Args:
            mmer (Monomer): The placed monomer; its ``trans_list`` is replayed.
            mmer_svol (np.ndarray | None): 3-D bool footprint of the
                monomer in its reference pose, False where the monomer
                is; not modified. The default ``None`` is refused.

        Raises:
            TypeError: If ``mmer_svol`` is not a bool ndarray, or if it is
                not 3-D and ``mmer`` has a rotation in its queue.
        """
        if not isinstance(mmer_svol, np.ndarray) or mmer_svol.dtype != bool:
            raise TypeError("mmer_svol must be a boolean numpy array.")
        v_size_i = 1.0 / self._v_size
        tot_v = np.asarray((0.0, 0.0, 0.0))
        hold_svol = mmer_svol > 0
        for trans in mmer.trans_list:
            if trans[0] == "t":
                tot_v += trans[1] * v_size_i
            elif trans[0] == "r":
                hold_svol = tomo_rotate(
                    hold_svol,
                    trans[1],
                    order=0,
                    mode="constant",
                    cval=hold_svol.max(),
                    prefilter=False,
                )
        insert_svol_tomo(hold_svol, self._voi, tot_v, merge="min")
