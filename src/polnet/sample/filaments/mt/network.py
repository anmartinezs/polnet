"""Network of whole-lattice microtubules.

Defines :class:`NetMT`, which places whole-lattice microtubules inside a
3-D volume of interest (VOI) up to a target occupancy, and then, if
configured, decorates them and fills their lumen with particles.
"""

import random
from collections.abc import Sequence
from typing import TYPE_CHECKING

import numpy as np

from .decorations import (
    DecorationSpec,
    LumenSpec,
    decorate_polymer,
    dimer_sites,
    lumen_positions,
    lumen_sites,
    occupancy_along_pf,
    place_lumen,
    site_weights,
)
from .dimer import MTDimer
from .disorder import Jitter
from .lattice import (
    MTBend,
    MTLatticeParams,
    PFCurl,
    _normalize_n_dimers,
    _normalize_site_mask,
)
from .polymer import MTPolymer
from .sampling import MTSamplingSpec, sample_mt_build
from ...polymers import Network, OverlapTolerance
from ....utils.affine import gen_rand_unit_quaternion, quat_to_mat, rot_to_quat
from ....utils.poly import poly_diam

if TYPE_CHECKING:  # annotations only
    from ..footprint_unit import FootprintUnit


class NetMT(Network):
    """Network of whole-lattice microtubules.

    Places :class:`MTPolymer` instances with uniformly random 3D
    orientations inside the VOI until the target occupancy is met or
    ``max_tries`` attempts are exhausted. Each microtubule is accepted or
    rejected as a single unit (see ``_rejects``); a partial MT is
    never inserted. Afterwards, outer-surface decorations and luminal
    particles are placed on the accepted microtubules, if configured.

    The microtubule configuration comes in one of two exclusive modes:

    * Fixed mode: ``lattice_params`` and ``n_dimers``, plus optionally
      ``curl_per_pf``, ``bend``, ``jitter`` and ``site_mask``. All
      microtubules share these values.
    * Sampled mode: ``sampling_spec``. Each placement attempt draws
      a new lattice, lengths per protofilament, curl, bend, jitter
      and site mask. All protofilaments of one microtubule share the curl
      fraction, kappa and ramp fraction (when curl fires), each measured
      against its own, possibly ragged, length. The whole microtubule
      shares one optional :class:`MTBend`, one :class:`Jitter` and one
      ``site_mask``.

    Args:
        voi (np.ndarray): 3-D boolean or numeric VOI array.
        v_size (float): Voxel size in A.
        dimer (MTDimer): Reference tubulin dimer (density and surface).
        lattice_params (MTLatticeParams | None): Surface-lattice geometry,
            fixed mode.
        n_dimers (int | Sequence[int] | np.ndarray | None): Dimers per
            protofilament, fixed mode. An int gives every protofilament
            that many sites (above 0); a sequence of
            ``lattice_params.n_pf`` ints, each at least 1, gives one
            length per protofilament (a ragged plus end).
        occ (float): Target occupancy in percent, in [0, 100]. Required.
        curl_per_pf (list[PFCurl] | None): Curl of each protofilament,
            fixed mode, ``lattice_params.n_pf`` entries. ``None`` means no
            curl.
        bend (MTBend | None): Whole-MT planar bend, fixed mode. ``None``
            means no bend.
        jitter (Jitter | None): Per-dimer lattice disorder, fixed mode.
            ``None`` or an inactive :class:`Jitter` means a coherent
            lattice.
        site_mask (np.ndarray | None): Boolean array of shape
            ``(lattice_params.n_pf, max(n_dimers))``, fixed mode; ``False``
            removes an interior site (a hole).
        over_tolerance (float | OverlapTolerance): Overlap fraction
            allowed in :meth:`Monomer.overlap_voi` and
            :meth:`Monomer.overlap_net`. A float is turned into a uniform
            :class:`OverlapTolerance` by :meth:`OverlapTolerance.coerce`.
        max_tries (int): Maximum number of placement attempts, at least 1.
            One microtubule can fill several percent of the VOI, so the
            default is lower than for the other fiber networks.
        sampling_spec (MTSamplingSpec | None): Per-MT sampling ranges,
            sampled mode.
        decorations (Sequence[tuple[DecorationSpec, FootprintUnit]] | None):
            Outer-surface decoration species, each a ``(spec, unit)``
            pair: ``spec`` sets the per-MT draw and the occupancy of the
            sites, ``unit.vtp`` is the placed surface. Species are drawn in
            the order given, and species ``s`` stamps ``mmer_id = 1 + s``
            on its decorations. Valid in both modes. ``None`` means no
            decoration pass.
        lumen (tuple[LumenSpec, Sequence[FootprintUnit]] | None):
            Luminal particles, a ``(spec, units)`` pair: ``spec`` sets
            the per-MT draw, the axial point process and the choice of
            species, and ``units`` holds one placed surface (``unit.vtp``)
            per entry of ``spec.codes``, in the same order. The bounding
            radii ``poly_diam(unit.vtp) / 2`` are computed once here.
            ``None`` means no lumen pass.

    Raises:
        TypeError: If ``dimer``, ``lattice_params``, ``bend``, ``jitter``,
            ``sampling_spec`` or ``over_tolerance`` has the wrong type, if
            an entry of ``decorations`` has a first element that is not a
            :class:`DecorationSpec` or a second one without ``vtp``, or if
            ``lumen`` is not a 2-tuple of a :class:`LumenSpec` and units
            with ``vtp``.
        ValueError: If ``occ`` is missing or outside [0, 100], if
            ``max_tries`` is below 1, if ``over_tolerance`` is a number
            outside [0, 1], if both modes or neither is configured, if
            ``curl_per_pf`` has the wrong length, if ``n_dimers`` has the
            wrong length or an entry that is 0 or negative, if
            ``site_mask`` has the wrong shape or a non-boolean dtype, or if
            ``lumen`` does not have one unit per entry of ``spec.codes``.
    """

    def __init__(
        self,
        voi: np.ndarray,
        v_size: float,
        dimer: MTDimer,
        lattice_params: MTLatticeParams | None = None,
        n_dimers: int | Sequence[int] | np.ndarray | None = None,
        occ: float | None = None,
        curl_per_pf: list[PFCurl] | None = None,
        bend: MTBend | None = None,
        jitter: Jitter | None = None,
        site_mask: np.ndarray | None = None,
        over_tolerance: float | OverlapTolerance = 0,
        max_tries: int = 200,
        sampling_spec: MTSamplingSpec | None = None,
        decorations: (
            "Sequence[tuple[DecorationSpec, FootprintUnit]] | None"
        ) = None,
        lumen: "tuple[LumenSpec, Sequence[FootprintUnit]] | None" = None,
    ) -> None:
        if not isinstance(dimer, MTDimer):
            raise TypeError("dimer must be an MTDimer instance.")
        if occ is None:
            raise ValueError("occ is required.")
        if occ < 0 or occ > 100:
            raise ValueError("occ must be in [0, 100].")
        tolerance = OverlapTolerance.coerce(over_tolerance)
        if max_tries < 1:
            raise ValueError("max_tries must be >= 1.")

        if sampling_spec is not None:
            if not isinstance(sampling_spec, MTSamplingSpec):
                raise TypeError(
                    "sampling_spec must be an MTSamplingSpec instance."
                )
            if (
                lattice_params is not None
                or n_dimers is not None
                or curl_per_pf is not None
                or bend is not None
                or jitter is not None
                or site_mask is not None
            ):
                raise ValueError(
                    "sampling_spec is mutually exclusive with "
                    "lattice_params / n_dimers / curl_per_pf / bend / "
                    "jitter / site_mask."
                )
            n_dimers_arr = None
        else:
            if lattice_params is None or n_dimers is None:
                raise ValueError(
                    "Provide either sampling_spec, or both "
                    "lattice_params and n_dimers."
                )
            if not isinstance(lattice_params, MTLatticeParams):
                raise TypeError(
                    "lattice_params must be an MTLatticeParams instance."
                )
            n_dimers_arr = _normalize_n_dimers(n_dimers, lattice_params.n_pf)
            if (
                curl_per_pf is not None
                and len(curl_per_pf) != lattice_params.n_pf
            ):
                raise ValueError(
                    "curl_per_pf must have exactly "
                    "lattice_params.n_pf entries."
                )
            if bend is not None and not isinstance(bend, MTBend):
                raise TypeError("bend must be an MTBend instance or None.")
            if jitter is not None and not isinstance(jitter, Jitter):
                raise TypeError("jitter must be a Jitter instance or None.")
            site_mask = _normalize_site_mask(
                site_mask, lattice_params.n_pf, int(n_dimers_arr.max())
            )

        if decorations is None:
            decorations = ()
        else:
            decorations = tuple(decorations)
            for entry in decorations:
                spec, unit = entry
                if not isinstance(spec, DecorationSpec):
                    raise TypeError(
                        "Each decorations entry's first element must "
                        "be a DecorationSpec instance."
                    )
                if not hasattr(unit, "vtp"):
                    raise TypeError(
                        "Each decorations entry's second element "
                        "must expose a .vtp surface (e.g. a "
                        "FootprintUnit)."
                    )

        lumen_radii = None
        lumen_r_max = None
        if lumen is not None:
            if not isinstance(lumen, tuple) or len(lumen) != 2:
                raise TypeError(
                    "lumen must be a (LumenSpec, Sequence[unit]) pair."
                )
            lumen_spec, lumen_units = lumen
            if not isinstance(lumen_spec, LumenSpec):
                raise TypeError("lumen[0] must be a LumenSpec instance.")
            lumen_units = tuple(lumen_units)
            if len(lumen_units) != len(lumen_spec.codes):
                raise ValueError(
                    "lumen[1] must have exactly len(spec.codes) units."
                )
            for unit in lumen_units:
                if not hasattr(unit, "vtp"):
                    raise TypeError(
                        "Each lumen unit must expose a .vtp surface "
                        "(e.g. a FootprintUnit)."
                    )
            lumen = (lumen_spec, lumen_units)
            lumen_radii = np.asarray(
                [poly_diam(unit.vtp) / 2.0 for unit in lumen_units],
                dtype=float,
            )
            lumen_r_max = float(lumen_radii.max())

        super().__init__(voi, v_size, svol=dimer.tomo)

        self._dimer: MTDimer = dimer
        self._lattice_params: MTLatticeParams | None = lattice_params
        self._n_dimers: np.ndarray | None = n_dimers_arr
        self._occ: float = float(occ)
        self._curl_per_pf: list[PFCurl] | None = curl_per_pf
        self._bend: MTBend | None = bend
        self._jitter: Jitter | None = jitter
        self._site_mask: np.ndarray | None = site_mask
        self._tolerance: OverlapTolerance = tolerance
        self._max_tries: int = int(max_tries)
        self._sampling_spec: MTSamplingSpec | None = sampling_spec
        self._decorations: (
            "tuple[tuple[DecorationSpec, FootprintUnit], ...]"
        ) = decorations
        self._lumen: "tuple[LumenSpec, tuple[FootprintUnit, ...]] | None" = (
            lumen
        )
        self._lumen_radii: np.ndarray | None = lumen_radii
        self._lumen_r_max: float | None = lumen_r_max

    def build_network(self) -> None:
        """Place microtubules until ``occ`` is reached or tries run out.

        Each iteration samples a base point uniformly inside the VOI
        bounding box, draws a random orientation, builds a candidate
        :class:`MTPolymer` and accepts or rejects it as a unit with
        ``_rejects``. In sampled mode the lattice, curl, bend, jitter
        and site mask are also drawn at each iteration. When all
        microtubules are placed and a decoration species or a lumen is
        configured, ``_decorate`` places them; that does not change
        which microtubules were accepted.
        """
        tries = 0
        while self._pl_occ < self._occ and tries < self._max_tries:
            tries += 1
            p0 = self._sample_base_point()
            base_q = gen_rand_unit_quaternion()
            if self._sampling_spec is not None:
                (
                    lattice,
                    n_dimers,
                    curl_per_pf,
                    bend,
                    jitter,
                    site_mask,
                ) = sample_mt_build(self._sampling_spec)
            else:
                lattice = self._lattice_params
                n_dimers = self._n_dimers
                curl_per_pf = self._curl_per_pf
                bend = self._bend
                jitter = self._jitter
                site_mask = self._site_mask
            candidate = MTPolymer(
                self._dimer,
                lattice,
                n_dimers,
                p0=p0,
                base_q=base_q,
                curl_per_pf=curl_per_pf,
                bend=bend,
                jitter=jitter,
                site_mask=site_mask,
            )
            if self._rejects(candidate):
                self._pmer_fails += 1
                continue
            self.add_polymer(candidate)

        if self._decorations or self._lumen is not None:
            self._decorate()

    # ------------------------------------------------------------------
    # Placement helpers (isolated so collision strategy is swappable)
    # ------------------------------------------------------------------

    def _sample_base_point(self) -> np.ndarray:
        """Return a uniformly random point inside the VOI bounding box.

        Returns:
            np.ndarray: Coordinate in A, shape ``(3,)``.
        """
        nx, ny, nz = self._voi.shape
        return np.asarray(
            (
                nx * self._v_size * random.random(),
                ny * self._v_size * random.random(),
                nz * self._v_size * random.random(),
            )
        )

    def _rejects(self, polymer: MTPolymer) -> bool:
        """Return True if ``polymer`` cannot be placed.

        Args:
            polymer (MTPolymer): Candidate microtubule.

        Returns:
            bool: True if the candidate must be rejected.
        """
        # Checks, from cheapest to most expensive: every anchor inside
        # the VOI bounding box; no dimer surface outside the VOI mask
        # beyond the boundary tolerance (Monomer.overlap_voi); no dimer
        # overlapping a monomer already in the network
        # (Monomer.overlap_net).
        if not self._anchors_in_bbox(polymer):
            return True
        for k in range(polymer.num_mmers):
            mmer = polymer.get_monomer(k)
            if mmer.overlap_voi(
                self._voi,
                self._v_size,
                over_tolerance=self._tolerance.boundary,
            ):
                return True
        if self._collides_with_net(polymer):
            return True
        return False

    def _anchors_in_bbox(self, polymer: MTPolymer) -> bool:
        """Return True if every dimer anchor lies inside the VOI box.

        Args:
            polymer (MTPolymer): Candidate microtubule.

        Returns:
            bool: True if all anchors fall in ``[0, shape * v_size)``.
        """
        # A cheap numpy check that spares overlap_voi the usual failure,
        # an MT whose base point is too close to a VOI edge to fit.
        nx, ny, nz = self._voi.shape
        anchors = np.stack(
            [polymer.get_mmer_center(k) for k in range(polymer.num_mmers)]
        )
        voxel_anchors = anchors / self._v_size
        if (voxel_anchors < 0).any():
            return False
        if (voxel_anchors[:, 0] >= nx).any():
            return False
        if (voxel_anchors[:, 1] >= ny).any():
            return False
        if (voxel_anchors[:, 2] >= nz).any():
            return False
        return True

    def _collides_with_net(self, polymer: MTPolymer) -> bool:
        """Return True if any dimer overlaps a monomer already placed.

        Args:
            polymer (MTPolymer): Candidate microtubule.

        Returns:
            bool: True if any dimer overlaps a monomer of the network
            beyond the inter-polymer tolerance.
        """
        if not self._pl:
            return False
        for k in range(polymer.num_mmers):
            mmer = polymer.get_monomer(k)
            if mmer.overlap_net(self, over_tolerance=self._tolerance.inter):
                return True
        return False

    # ------------------------------------------------------------------
    # Decoration and lumen post-pass
    # ------------------------------------------------------------------

    def _decorate(self) -> None:
        """Place the decoration species and the lumen on every microtubule.

        It runs once, after the placement loop of :meth:`build_network`.
        Microtubule acceptance is not affected by it.
        """
        # Outer loop: every microtubule in placement order (index p into
        # pmers_list). Inner loop: every decoration species in the order
        # given, with mmer_id = 1 + s. For each (p, s):
        #   1. The species is skipped on this MT unless spec.prob > 0 and
        #      one random.random() draw falls below it; with prob <= 0 no
        #      draw is made.
        #   2. The coverage and run of this MT are drawn with
        #      random.uniform.
        #   3. The eligible sites for spec.site are taken among the
        #      lattice monomers only (truncated to num_lattice_mmers), so
        #      a decoration of an earlier species is never a site.
        #   4. The occupancy chain (global numpy.random) runs on each
        #      protofilament in increasing order, over its eligible sites
        #      only; a protofilament with none draws nothing.
        #   5. The occupied sites are placed with decorate_polymer and the
        #      collision cache is extended at once with append_monomers,
        #      so later species and later hosts see them.
        # After the species loop of microtubule p, its lumen is placed
        # (_place_lumen_on) before the next microtubule, so the draws of
        # the decorations are the same with or without a lumen.
        for p, polymer in enumerate(self._pl):
            n_pf = polymer.lattice_params.n_pf
            dimer_step = polymer.lattice_params.dimer_step
            s_max = (float(polymer.n_dimers_per_pf.max()) - 1.0) * dimer_step

            for s, (spec, unit) in enumerate(self._decorations):
                if spec.prob <= 0.0 or random.random() >= spec.prob:
                    continue
                coverage = random.uniform(*spec.coverage)
                run = random.uniform(*spec.run)

                k = polymer.num_lattice_mmers
                pf = polymer.pf_indices[:k]
                dim = polymer.dimer_indices[:k]
                eligible = dimer_sites(spec.site, pf, dim, polymer.site_mask)

                occupied_indices = []
                for i in range(n_pf):
                    on_pf = eligible[pf[eligible] == i]
                    if on_pf.size == 0:
                        continue
                    weights = site_weights(
                        dim[on_pf], dimer_step, s_max, spec.gradient_A
                    )
                    occ = occupancy_along_pf(
                        int(on_pf.size), coverage, run, weights
                    )
                    occupied_indices.extend(on_pf[occ].tolist())

                placed = decorate_polymer(
                    polymer,
                    unit,
                    1 + s,
                    occupied_indices,
                    self._voi,
                    self._v_size,
                    self._tolerance,
                    self,
                    p,
                    code=spec.code,
                )
                self.append_monomers(p, placed)

            self._place_lumen_on(p, polymer)

    def _place_lumen_on(self, p: int, polymer: MTPolymer) -> None:
        """Place the luminal particles of one microtubule, if configured.

        Args:
            p (int): Index of ``polymer`` in :attr:`pmers_list`, passed to
                :func:`place_lumen` as ``pmer_index``.
            polymer (MTPolymer): The host microtubule, already decorated.
        """
        # Draw order:
        #   1. Nothing is drawn if no lumen is configured.
        #   2. random.random() against spec.prob, only if spec.prob > 0;
        #      a miss returns without further draws.
        #   3. The density of this MT with random.uniform.
        #   4. On global numpy.random: lumen_positions, windowed to the
        #      lumen span L - 2 * R_max (R_max the largest bounding radius
        #      of the species, computed in __init__); if it gives no
        #      position the method returns. Then the species of each
        #      particle, floor(numpy.random.random(m) * n_species), and
        #      lumen_sites, given the bounding radius of each species.
        #   5. lattice_to_world carries the site poses to world
        #      coordinates, and place_lumen screens and appends the
        #      particles to the host; neither draws.
        #   6. append_monomers extends the collision cache with the
        #      accepted particles, as for a decoration.
        if self._lumen is None:
            return
        spec, units = self._lumen

        if spec.prob <= 0.0 or random.random() >= spec.prob:
            return
        density = random.uniform(*spec.density)

        dimer_step = polymer.lattice_params.dimer_step
        L = float(polymer.n_dimers_per_pf.max()) * dimer_step
        length = L - 2.0 * self._lumen_r_max
        axial = lumen_positions(length, density, spec.min_gap_A)
        if axial.size == 0:
            return
        axial = axial + self._lumen_r_max

        m = axial.size
        species_idx = np.floor(np.random.random(m) * len(units)).astype(int)

        pos_local, q_local = lumen_sites(
            axial,
            polymer.lattice_params.n_pf,
            polymer.lattice_params.radius,
            self._dimer.radial_half_extent_A,
            self._lumen_radii[species_idx],
        )

        R_local = np.stack([quat_to_mat(q_local[i]) for i in range(m)], axis=0)
        pos_world, R_world = polymer.lattice_to_world(pos_local, R_local)
        q_world = np.stack([rot_to_quat(R_world[i]) for i in range(m)], axis=0)

        n_dec = len(self._decorations)
        species = [
            (unit, 1 + n_dec + c, spec.codes[c])
            for c, unit in enumerate(units)
        ]

        placed = place_lumen(
            polymer,
            species,
            pos_world,
            q_world,
            species_idx,
            self._voi,
            self._v_size,
            self._tolerance,
            self,
            p,
        )
        self.append_monomers(p, placed)
