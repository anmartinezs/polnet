"""Microtubule polymer: the full lattice of tubulin dimers as a Polymer.

Defines :class:`MTPolymer`, which builds a complete microtubule in one pass
from an :class:`MTDimer` reference and an :class:`MTLatticeParams`
description of the surface lattice. Each dimer is a :class:`Monomer` whose
``trans_list`` is ``[('r', q), ('t', r)]``, so the density stamping, VTK
merge and motif code of :class:`Polymer` work on it unchanged.

A protofilament may curl outward at its end (:class:`PFCurl`). The whole MT
may be bent (:class:`MTBend`). An optional per-dimer :class:`Jitter`
perturbs every lattice site by a small rigid translation and rotation after
the bend and before the rigid ``(p0, base_q)`` placement. The plus end
(high arc length, local +z) may be ragged, because ``n_dimers`` may give one
length per protofilament; the minus end always stays flush at ``s = 0``.
Interior holes are given by a boolean per-site mask.

The placement unit is a whole dimer anchored at its centroid, in the local
frame ``+x`` radial outward, ``+y`` tangential, ``+z`` alpha-to-beta long
axis. The radius is not a parameter: it follows from ``mon_width`` and
``n_pf``. The MT is built whole, so :meth:`MTPolymer.set_reference` and
:meth:`MTPolymer.gen_new_monomer` are not supported.
"""

from collections.abc import Sequence
from typing import TYPE_CHECKING, Any

import numpy as np
import vtk

from .dimer import MTDimer
from .disorder import Jitter, apply_jitter, draw_jitter
from .lattice import (
    MTBend,
    MTLatticeParams,
    _normalize_n_dimers,
    _normalize_site_mask,
    apply_mt_bend,
    mt_transforms,
)
from ...polymers import (
    Monomer,
    Polymer,
)
from ....utils.affine import (
    quat_to_mat,
    rot_to_quat,
)
from ....utils.poly import (
    merge_polys,
    points_to_poly_spheres,
    poly_volume,
)
from ....utils.utils import poly_recorded_volume

if TYPE_CHECKING:  # annotations only
    import numpy.typing as npt

    from .lattice import PFCurl


class MTPolymer(Polymer):
    """Microtubule built as a Polymer of tubulin dimers.

    The full lattice is built at instantiation; growing it per dimer
    (:meth:`gen_new_monomer`) and re-rooting it (:meth:`set_reference`)
    are not supported. After the build, :meth:`add_decoration` and
    :meth:`add_lumen` can append further monomers, which are not part of
    the lattice.

    Args:
        dimer (MTDimer): Reference dimer; ``dimer.vtp`` is the shared
            monomer surface in A.
        lattice_params (MTLatticeParams): Surface-lattice geometry.
        n_dimers (int | Sequence[int] | np.ndarray): Dimers per
            protofilament. An int gives every protofilament that many
            sites (above 0). A sequence of ``lattice_params.n_pf`` ints,
            each at least 1, gives one length per protofilament (a
            ragged plus end).
        p0 (Sequence[float] | np.ndarray): Translation applied to every
            lattice position (3 elements, in A).
        base_q (npt.ArrayLike | None): Quaternion
            ``(w, x, y, z)`` that rotates the whole lattice, normalised
            internally. ``None`` means the identity.
        curl_per_pf (list[PFCurl] | None): Curl of each protofilament,
            ``lattice_params.n_pf`` entries.
        bend (MTBend | None): Whole-MT bend, applied after the lattice is
            assembled and before the ``(p0, base_q)`` transform. ``None``
            or ``kappa_max == 0`` leaves the lattice straight.
        jitter (Jitter | None): Per-dimer rigid disorder, applied in the
            lattice-local frame after the bend and before the
            ``(p0, base_q)`` transform. ``None`` or an inactive
            :class:`Jitter` (both sigmas zero) leaves the lattice
            coherent. Collisions between dimers of the same microtubule
            are not checked, jittered or not.
        site_mask (np.ndarray | None): Boolean array of shape
            ``(lattice_params.n_pf, max(n_dimers))``; ``False`` removes an
            interior site (a hole). A site past the length of its
            protofilament is never emitted, whatever the mask holds there.
        id0 (int): Monomer type ID stamped on every lattice dimer.
        code0 (str): Monomer code stamped on every lattice dimer.

    Raises:
        TypeError: If ``dimer`` is not an :class:`MTDimer`,
            ``lattice_params`` is not an :class:`MTLatticeParams`,
            ``bend`` is not an :class:`MTBend` or ``jitter`` is not a
            :class:`Jitter`.
        ValueError: If ``n_dimers`` has the wrong length or an entry that
            is 0 or negative, if ``p0`` does not have 3 elements, if
            ``base_q`` is not a non-zero quaternion of length 4, if
            ``curl_per_pf`` does not have ``lattice_params.n_pf`` entries,
            if ``site_mask`` has the wrong shape or a non-boolean dtype,
            or if no site survives the lengths and the mask.
    """

    def __init__(
        self,
        dimer: MTDimer,
        lattice_params: MTLatticeParams,
        n_dimers: int | Sequence[int] | np.ndarray,
        p0: Sequence[float] | np.ndarray = (0.0, 0.0, 0.0),
        base_q: "npt.ArrayLike | None" = None,
        curl_per_pf: "list[PFCurl] | None" = None,
        bend: MTBend | None = None,
        jitter: Jitter | None = None,
        site_mask: np.ndarray | None = None,
        id0: int = 0,
        code0: str = "",
    ) -> None:
        if not isinstance(dimer, MTDimer):
            raise TypeError("dimer must be an MTDimer instance.")
        if not isinstance(lattice_params, MTLatticeParams):
            raise TypeError(
                "lattice_params must be an MTLatticeParams instance."
            )
        n_dimers_arr = _normalize_n_dimers(n_dimers, lattice_params.n_pf)
        if not hasattr(p0, "__len__") or len(p0) != 3:
            raise ValueError("p0 must have exactly 3 elements.")
        p0 = np.asarray(p0, dtype=float)
        if base_q is None:
            base_q = np.asarray((1.0, 0.0, 0.0, 0.0))
        base_q = np.asarray(base_q, dtype=float)
        if base_q.shape != (4,):
            raise ValueError(
                "base_q must be a length-4 quaternion (w, x, y, z)."
            )
        q_norm = float(np.linalg.norm(base_q))
        if q_norm <= 0.0:
            raise ValueError("base_q must be a non-zero quaternion.")
        base_q = base_q / q_norm
        if curl_per_pf is not None and len(curl_per_pf) != lattice_params.n_pf:
            raise ValueError(
                "curl_per_pf must have exactly lattice_params.n_pf entries."
            )
        if bend is not None and not isinstance(bend, MTBend):
            raise TypeError("bend must be an MTBend instance or None.")
        if jitter is not None and not isinstance(jitter, Jitter):
            raise TypeError("jitter must be a Jitter instance or None.")
        site_mask = _normalize_site_mask(
            site_mask, lattice_params.n_pf, int(n_dimers_arr.max())
        )

        super().__init__(m_surf=dimer.vtp, id0=id0, code0=code0)

        self._dimer: MTDimer = dimer
        self._lattice_params: MTLatticeParams = lattice_params
        self._n_dimers: np.ndarray = n_dimers_arr
        self._curl_per_pf: "list[PFCurl] | None" = curl_per_pf
        self._bend: MTBend | None = bend
        self._jitter: Jitter | None = jitter
        self._given_site_mask: np.ndarray | None = site_mask
        self._site_mask: np.ndarray | None = None
        self._p0: np.ndarray = p0
        self._base_q: np.ndarray = base_q
        self._id0: int = int(id0)
        self._code0: str = str(code0)
        self._pf_idx: np.ndarray = np.empty(0, dtype=int)
        self._dim_idx: np.ndarray = np.empty(0, dtype=int)
        self._cached_vol: float = 0.0

        self._build()

    # ------------------------------------------------------------------
    # Build
    # ------------------------------------------------------------------

    def _build(self) -> None:
        """Fill the monomer list from the output of ``mt_transforms``."""
        positions, rotations, pf_idx, dim_idx = mt_transforms(
            self._lattice_params,
            self._n_dimers,
            curl_per_pf=self._curl_per_pf,
            bend=self._bend,
            site_mask=self._given_site_mask,
        )
        if self._jitter is not None and self._jitter.is_active:
            dt, dR = draw_jitter(self._jitter, positions.shape[0])
            positions, rotations = apply_jitter(positions, rotations, dt, dR)
        positions_world, rotations_world = self._rigid_transform(
            positions, rotations
        )
        self._pf_idx = pf_idx.copy()
        self._dim_idx = dim_idx.copy()

        applied = np.zeros(
            (self._lattice_params.n_pf, int(self._n_dimers.max())),
            dtype=bool,
        )
        applied[pf_idx, dim_idx] = True
        self._site_mask = applied

        for j in range(positions_world.shape[0]):
            R_world = rotations_world[j]
            r_world = positions_world[j]
            t_world = np.ascontiguousarray(R_world[:, 2])
            q_world = rot_to_quat(R_world)

            m = Monomer(self._m_surf, self._m_diam)
            m.rotate_q(q_world)
            m.translate(r_world)
            self.add_monomer(
                r_world,
                t_world,
                q_world,
                m,
                mmer_id=self._id0,
                code=self._code0,
            )

        # The dimer surface is decimated, hence open, and measuring it
        # gives a biased volume. The volume the dimer encloses is
        # recorded on the surface; measuring is left for a surface
        # that carries no record.
        dimer_vol = poly_recorded_volume(self._dimer.vtp)
        if dimer_vol is None:
            dimer_vol = poly_volume(self._dimer.vtp)
        n_dimers_built = positions_world.shape[0]
        self._cached_vol = dimer_vol * n_dimers_built

    def _rigid_transform(
        self, positions: np.ndarray, rotations: np.ndarray
    ) -> tuple[np.ndarray, np.ndarray]:
        """Apply the rigid ``(p0, base_q)`` placement to lattice poses.

        It is ``R_world = base_R @ R`` and ``r_world = p0 + base_R @ r``,
        with ``base_R = quat_to_mat(base_q)``. :meth:`_build` and
        :meth:`lattice_to_world` share it, so both place a pose alike.

        Args:
            positions (np.ndarray): ``(K, 3)`` lattice-frame centroids.
            rotations (np.ndarray): ``(K, 3, 3)`` lattice-frame rotation
                matrices.

        Returns:
            tuple[np.ndarray, np.ndarray]:
            ``(positions_world, rotations_world)``, with the shapes of the
            inputs.
        """
        base_R = np.asarray(quat_to_mat(self._base_q), dtype=float)
        k = positions.shape[0]
        positions_world = np.empty((k, 3), dtype=float)
        rotations_world = np.empty((k, 3, 3), dtype=float)
        for j in range(k):
            rotations_world[j] = base_R @ rotations[j]
            positions_world[j] = self._p0 + base_R @ positions[j]
        return positions_world, rotations_world

    def lattice_to_world(
        self,
        positions: "npt.ArrayLike",
        rotations: "npt.ArrayLike",
    ) -> tuple[np.ndarray, np.ndarray]:
        """Transform lattice-local poses into world coordinates.

        Applies the whole-MT bend, if the polymer has one, and then the
        rigid ``(p0, base_q)`` placement that the constructor applies to the
        lattice dimers. Neither jitter nor curl is applied: it is the
        geometry that carries lumen sites from the lattice-local frame
        (``+z`` along the axis) into world coordinates.

        Args:
            positions (npt.ArrayLike): ``(K, 3)`` lattice-local centroids
                in A.
            rotations (npt.ArrayLike): ``(K, 3, 3)`` lattice-local
                rotation matrices.

        Returns:
            tuple[np.ndarray, np.ndarray]:
            ``(positions_world, rotations_world)``, arrays of shape ``(K, 3)``
            and ``(K, 3, 3)``.

        Raises:
            ValueError: If ``positions`` is not shaped ``(K, 3)`` or
                ``rotations`` is not shaped ``(K, 3, 3)`` for the same
                ``K``.
        """
        positions = np.asarray(positions, dtype=float)
        rotations = np.asarray(rotations, dtype=float)
        if positions.ndim != 2 or positions.shape[1] != 3:
            raise ValueError("positions must have shape (K, 3).")
        k = positions.shape[0]
        if rotations.shape != (k, 3, 3):
            raise ValueError("rotations must have shape (K, 3, 3).")

        if self._bend is not None:
            positions, rotations = apply_mt_bend(
                positions, rotations, self._bend
            )

        return self._rigid_transform(positions, rotations)

    # ------------------------------------------------------------------
    # Read-only lattice introspection
    # ------------------------------------------------------------------

    @property
    def pf_indices(self) -> np.ndarray:
        """Protofilament index of every monomer, ``-1`` for an extra.

        A monomer appended by :meth:`add_decoration` or :meth:`add_lumen`
        carries ``-1``; :attr:`decoration_indices` locates them.
        """
        return self._pf_idx

    @property
    def dimer_indices(self) -> np.ndarray:
        """Dimer index along its protofilament, ``-1`` for an extra."""
        return self._dim_idx

    @property
    def num_lattice_mmers(self) -> int:
        """Number of lattice monomers, which come first in the chain."""
        return int(np.count_nonzero(self._pf_idx >= 0))

    @property
    def decoration_indices(self) -> np.ndarray:
        """Indices of the decoration and lumen monomers, in insertion order."""
        return np.flatnonzero(self._pf_idx == -1)

    @property
    def n_dimers_per_pf(self) -> np.ndarray:
        """Length of each protofilament, as an ``(n_pf,)`` int copy.

        It is the length given to :func:`mt_transforms`, not the number of
        sites emitted when ``site_mask`` punches holes; see
        :attr:`site_mask` for those.
        """
        return self._n_dimers.copy()

    @property
    def site_mask(self) -> np.ndarray | None:
        """Boolean ``(n_pf, max(n_dimers_per_pf))`` mask of emitted sites.

        It is ``True`` where a lattice monomer was placed: where the given
        mask allows it and ``j < n_dimers_per_pf[i]``.
        """
        return self._site_mask

    @property
    def lattice_params(self) -> MTLatticeParams:
        """Reference :class:`MTLatticeParams` of this microtubule."""
        return self._lattice_params

    @property
    def jitter(self) -> Jitter | None:
        """The :class:`Jitter` of this microtubule, or ``None``."""
        return self._jitter

    # ------------------------------------------------------------------
    # Decorations and lumen particles
    # ------------------------------------------------------------------

    def _append_extra(
        self,
        r: np.ndarray,
        q: np.ndarray,
        m: Monomer,
        mmer_id: int,
        code: str,
    ) -> None:
        """Append a monomer outside the lattice, at pose ``(r, q)``.

        Shared by :meth:`add_decoration` and :meth:`add_lumen`. It stamps
        ``pf_idx = dim_idx = -1``, so the monomer is left out of
        :attr:`n_dimers_per_pf`, :attr:`site_mask` and :meth:`get_skel`,
        and adds its ``Monomer.vol`` to :attr:`vol`.

        Args:
            r (np.ndarray): ``(3,)`` world centroid in A.
            q (np.ndarray): ``(4,)`` unit quaternion ``(w, x, y, z)``.
            m (Monomer): Monomer, already moved to pose ``(r, q)``.
            mmer_id (int): Monomer type ID; at least 1, since 0 is the ID
                of the lattice dimers.
            code (str): Monomer code.

        Raises:
            ValueError: If ``mmer_id < 1``, or if ``r`` or ``q`` do not
                have 3 and 4 elements.
            TypeError: If ``r`` or ``q`` is not an ndarray or ``m`` is not
                a :class:`Monomer`.
        """
        if mmer_id < 1:
            raise ValueError("mmer_id must be >= 1.")

        R = np.asarray(quat_to_mat(q), dtype=float)
        t = np.ascontiguousarray(R[:, 2])

        self.add_monomer(r, t, q, m, mmer_id=int(mmer_id), code=str(code))
        self._pf_idx = np.append(self._pf_idx, -1)
        self._dim_idx = np.append(self._dim_idx, -1)
        self._cached_vol += m.vol

    def add_decoration(
        self, k: int, m: Monomer, mmer_id: int, code: str = ""
    ) -> None:
        """Append a decoration monomer, posed at lattice site ``k``.

        The monomer takes the centre and rotation of lattice monomer
        ``k``. It carries ``pf_idx = dim_idx = -1``, so it is left out of
        :attr:`n_dimers_per_pf`, :attr:`site_mask` and :meth:`get_skel`,
        and its ``Monomer.vol`` is added to :attr:`vol`.

        Args:
            k (int): Index of the lattice monomer the decoration sits on,
                ``0 <= k < num_lattice_mmers``.
            m (Monomer): Decoration monomer, already moved to the pose of
                site ``k``.
            mmer_id (int): Monomer type ID; at least 1, since 0 is the ID
                of the lattice dimers.
            code (str): Monomer code, the registry code of the decoration
                species.

        Raises:
            IndexError: If ``k`` is not the index of a lattice monomer.
            ValueError: If ``mmer_id < 1``.
            TypeError: If ``m`` is not a :class:`Monomer`.
        """
        n_lattice = self.num_lattice_mmers
        if not (0 <= k < n_lattice):
            raise IndexError(f"k must be in [0, {n_lattice}), got {k}.")

        r = self.get_mmer_center(k).copy()
        q = self.get_mmer_rotation(k).copy()
        self._append_extra(r, q, m, mmer_id, code)

    def add_lumen(
        self,
        r: Sequence[float] | np.ndarray,
        q: Sequence[float] | np.ndarray,
        m: Monomer,
        mmer_id: int,
        code: str = "",
    ) -> None:
        """Append a lumen particle monomer, posed at world pose ``(r, q)``.

        Like :meth:`add_decoration`, the monomer carries
        ``pf_idx = dim_idx = -1`` and adds its ``Monomer.vol`` to
        :attr:`vol`. :attr:`decoration_indices` lists lumen particles and
        decorations alike.

        Args:
            r (Sequence[float] | np.ndarray): ``(3,)`` world centroid
                in A.
            q (Sequence[float] | np.ndarray): ``(4,)`` unit quaternion
                ``(w, x, y, z)``.
            m (Monomer): Lumen monomer, already moved to pose ``(r, q)``.
            mmer_id (int): Monomer type ID; at least 1, since 0 is the ID
                of the lattice dimers.
            code (str): Monomer code, the registry code of the lumen
                species.

        Raises:
            ValueError: If ``mmer_id < 1``, or if ``r`` or ``q`` do not
                have 3 and 4 elements.
            TypeError: If ``m`` is not a :class:`Monomer`.
        """
        r = np.array(r, dtype=float)
        q = np.array(q, dtype=float)
        self._append_extra(r, q, m, mmer_id, code)

    # ------------------------------------------------------------------
    # Polymer overrides
    # ------------------------------------------------------------------

    @property
    def vol(self) -> float:
        """Total monomer volume, computed once and cached.

        It is the volume one dimer encloses times the number of lattice
        monomers actually placed (after per-protofilament lengths and
        ``site_mask``), plus ``Monomer.vol`` of every monomer appended
        by :meth:`add_decoration` or :meth:`add_lumen`.
        The volume of the dimer is the one recorded on its surface
        (:func:`~polnet.utils.utils.poly_recorded_volume`);
        a surface with no record is measured as it stands
        (:func:`~polnet.utils.poly.poly_volume`).
        Overrides :attr:`Polymer.vol`,
        which sums over all monomers at each call.
        """
        return float(self._cached_vol)

    def get_skel(
        self,
        add_verts: bool = True,
        add_lines: bool = True,
        verts_rad: float = 0,
    ) -> vtk.vtkPolyData:
        """Skeleton with one polyline per run of dimers in a protofilament.

        Overrides :meth:`Polymer.get_skel`, which joins the monomers in
        insertion order into one polyline. Here an interior hole splits a
        protofilament into two or more runs, one polyline each, wherever
        the dimer index jumps by more than one. A ragged end does not
        split it. Decoration and lumen monomers add no point.

        Args:
            add_verts (bool): Include a vertex at every anchor.
            add_lines (bool): Include the polylines.
            verts_rad (float): Radius of the sphere glyphs of the
                vertices; 0 or less gives point vertices.

        Returns:
            vtk.vtkPolyData: The skeleton; an empty one if the polymer
            has no monomer.
        """
        poly = vtk.vtkPolyData()
        points = vtk.vtkPoints()
        verts = vtk.vtkCellArray()
        lines = vtk.vtkCellArray()

        if len(self._r) == 0:
            return poly

        anchors = np.asarray(self._r)
        n_pf = self._lattice_params.n_pf
        for i in range(n_pf):
            mask = np.flatnonzero(self._pf_idx == i)
            if mask.size == 0:
                continue
            order = mask[np.argsort(self._dim_idx[mask])]
            dim_sorted = self._dim_idx[order]
            # A gap of more than one in the sorted dim_idx starts a
            # new run (an interior hole); a ragged end has no gap.
            splits = np.flatnonzero(np.diff(dim_sorted) > 1) + 1
            for run in np.split(order, splits):
                pf_pt_ids = []
                for k in run:
                    pt = anchors[k]
                    pid = points.InsertNextPoint(
                        float(pt[0]), float(pt[1]), float(pt[2])
                    )
                    pf_pt_ids.append(pid)
                    if add_verts and verts_rad <= 0:
                        verts.InsertNextCell(1)
                        verts.InsertCellPoint(pid)
                if add_lines and len(pf_pt_ids) >= 2:
                    lines.InsertNextCell(len(pf_pt_ids))
                    for pid in pf_pt_ids:
                        lines.InsertCellPoint(pid)

        poly.SetPoints(points)
        if add_verts and verts_rad <= 0:
            poly.SetVerts(verts)
        if add_lines:
            poly.SetLines(lines)

        if add_verts and verts_rad > 0:
            sph = points_to_poly_spheres(
                [anchors[k] for k in range(anchors.shape[0])],
                verts_rad,
            )
            poly = merge_polys(sph, poly)
        return poly

    # ------------------------------------------------------------------
    # Abstract hooks — MT is built whole, not grown per-dimer
    # ------------------------------------------------------------------

    def set_reference(self, *args: Any, **kwargs: Any) -> None:
        """Unsupported: MT lattice is fixed at construction time.

        Args:
            *args (Any): Ignored.
            **kwargs (Any): Ignored.

        Raises:
            NotImplementedError: Always; an ``MTPolymer`` is built whole
                in its constructor.
        """
        raise NotImplementedError(
            "MTPolymer is built as a whole in __init__; "
            "create a new instance to re-root."
        )

    def gen_new_monomer(
        self, *args: Any, **kwargs: Any
    ) -> tuple[np.ndarray, np.ndarray, np.ndarray, Monomer] | None:
        """Unsupported: MT is not grown one dimer at a time.

        Args:
            *args (Any): Ignored.
            **kwargs (Any): Ignored.

        Raises:
            NotImplementedError: Always; per-dimer growth is not
                supported.
        """
        raise NotImplementedError(
            "MTPolymer is built as a whole in __init__; "
            "per-dimer growth is not supported."
        )
