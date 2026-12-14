"""Microtubule decoration and lumen placement as monomers.

Contains :func:`decorate_polymer` and :func:`place_lumen`, which turn
the occupied sites of a decoration species, or the poses of luminal
particles, into :class:`Monomer` instances. Each monomer is posed on
or inside the host
:class:`~polnet.sample.filaments.mt.polymer.MTPolymer`, screened for
collisions and appended to the host. This is the only module of the
subpackage that needs VTK; it draws nothing and does not import
:mod:`polnet.sample.filaments.mt.network`.
"""

from collections.abc import Iterable, Sequence
from typing import TYPE_CHECKING

import numpy as np

from ....polymers import Monomer
from .....utils.poly import poly_diam

if TYPE_CHECKING:  # annotations only
    import numpy.typing as npt

    from ....polymers import Network, OverlapTolerance
    from ...footprint_unit import FootprintUnit
    from ..polymer import MTPolymer


def _blocked_by_host(
    candidate: Monomer,
    host_mmers: list[Monomer],
    host_centers: np.ndarray,
    over_tolerance: float,
) -> bool:
    """Return True if the candidate overlaps a host monomer beyond tolerance.

    Only the host monomers whose centre lies within
    ``candidate.diameter`` of the candidate centre, found in one numpy
    pass, are tested with ``candidate.overlap_mmer``.

    Args:
        candidate (Monomer): Candidate monomer, already posed.
        host_mmers (list[Monomer]): Host monomers to test against.
        host_centers (np.ndarray): ``center_mass`` of each host
            monomer, shape ``(len(host_mmers), 3)``.
        over_tolerance (float): Maximum allowed overlap fraction.

    Returns:
        bool: True if the candidate overlaps any host monomer beyond
        ``over_tolerance``.
    """
    if host_centers.shape[0] == 0:
        return False
    delta = host_centers - candidate.center_mass
    dist = np.sqrt(np.einsum("ij,ij->i", delta, delta))
    near = np.flatnonzero(dist <= candidate.diameter)
    for i in near:
        if candidate.overlap_mmer(
            host_mmers[i], over_tolerance=over_tolerance
        ):
            return True
    return False


def _blocked_by_voi_or_net(
    candidate: Monomer,
    voi: np.ndarray,
    v_size: float,
    tolerance: "OverlapTolerance",
    net: "Network",
    pmer_index: int,
) -> bool:
    """Return True if the candidate leaves the VOI or hits another polymer.

    The VOI test uses ``tolerance.boundary``; the test against the
    polymers of ``net``, host excluded, uses ``tolerance.inter``.

    Args:
        candidate (Monomer): Candidate monomer, already posed.
        voi (np.ndarray): Boolean 3-D VOI mask.
        v_size (float): Voxel size in A.
        tolerance (OverlapTolerance): Overlap tolerances.
        net (Network): Network the host polymer is registered in.
        pmer_index (int): Index of the host polymer in
            ``net.pmers_list``.

    Returns:
        bool: True if the candidate is blocked by either test.
    """
    if candidate.overlap_voi(voi, v_size, over_tolerance=tolerance.boundary):
        return True
    if candidate.overlap_net(
        net, over_tolerance=tolerance.inter, exclude_pmer=pmer_index
    ):
        return True
    return False


def decorate_polymer(
    polymer: "MTPolymer",
    unit: "FootprintUnit",
    mmer_id: int,
    site_indices: Iterable[int],
    voi: np.ndarray,
    v_size: float,
    tolerance: "OverlapTolerance",
    net: "Network",
    pmer_index: int,
    code: str = "",
) -> list[Monomer]:
    """Place one decoration species on the sites of a host microtubule.

    For each lattice monomer index ``k`` in ``site_indices``, in order,
    builds a :class:`Monomer` from ``unit.vtp``, which is in the dimer
    frame, and poses it with the centre and rotation of site ``k``. A
    candidate is accepted if it passes three tests, in order:

    1. it stays inside the VOI (``tolerance.boundary``);
    2. it does not overlap another polymer of ``net``, the host
       excluded (``tolerance.inter``);
    3. it does not overlap a decoration already on the host, including
       those accepted earlier in this call (``tolerance.intra``).

    The dimers of the host are not tested: a decoration touches its
    site by construction. An accepted monomer is appended to the host
    with :meth:`MTPolymer.add_decoration`.

    Args:
        polymer (MTPolymer): Host microtubule.
        unit (FootprintUnit): Decoration unit; ``unit.vtp`` is its
            surface in the dimer frame.
        mmer_id (int): Monomer type ID of the decorations, at least 1.
        site_indices (Iterable[int]): Lattice monomer indices to try,
            in order.
        voi (np.ndarray): Boolean 3-D VOI mask.
        v_size (float): Voxel size in A.
        tolerance (OverlapTolerance): Overlap tolerances.
        net (Network): Network the host polymer is registered in.
        pmer_index (int): Index of the host polymer in
            ``net.pmers_list``, excluded from test 2.
        code (str): Monomer code of the decorations, the registry code
            of the species. Defaults to "".

    Returns:
        list[Monomer]: The accepted monomers, in ``site_indices`` order; a
        blocked site stays bare.

    Raises:
        ValueError: If ``mmer_id < 1`` and a candidate is accepted, as
            raised by :meth:`MTPolymer.add_decoration`.
    """
    placed = []

    # Running cache of the host's decoration monomers and their centres,
    # seeded from the decorations the host already carries and extended
    # on every acceptance below. Test 3 then needs one distance pass
    # per candidate and calls the VTK overlap test only on the near
    # decorations.
    host_mmers = [
        polymer.get_monomer(int(d_idx)) for d_idx in polymer.decoration_indices
    ]
    host_centers = np.asarray(
        [m.center_mass for m in host_mmers], dtype=float
    ).reshape(-1, 3)

    for k in site_indices:
        r = polymer.get_mmer_center(k)
        q = polymer.get_mmer_rotation(k)

        candidate = Monomer(unit.vtp, poly_diam(unit.vtp))
        candidate.rotate_q(q)
        candidate.translate(r)

        if _blocked_by_voi_or_net(
            candidate, voi, v_size, tolerance, net, pmer_index
        ):
            continue
        if _blocked_by_host(
            candidate, host_mmers, host_centers, tolerance.intra
        ):
            continue

        polymer.add_decoration(k, candidate, mmer_id, code=code)
        placed.append(candidate)
        host_mmers.append(candidate)
        host_centers = np.vstack([host_centers, candidate.center_mass])

    return placed


def place_lumen(
    polymer: "MTPolymer",
    species: Sequence[tuple["FootprintUnit", int, str]],
    positions: "npt.ArrayLike",
    quaternions: "npt.ArrayLike",
    species_idx: "npt.ArrayLike",
    voi: np.ndarray,
    v_size: float,
    tolerance: "OverlapTolerance",
    net: "Network",
    pmer_index: int,
) -> list[Monomer]:
    """Place luminal particles inside a host microtubule.

    For each particle ``i``, in order, builds a :class:`Monomer` from
    ``species[species_idx[i]].unit.vtp``, rotates it by
    ``quaternions[i]`` and translates it to ``positions[i]``, both in
    world coordinates. A candidate is accepted if it passes four tests,
    in order:

    1. it stays inside the VOI (``tolerance.boundary``);
    2. it does not overlap another polymer of ``net``, the host
       excluded (``tolerance.inter``);
    3. it does not overlap a lattice dimer of the host
       (``tolerance.intra``);
    4. it does not overlap a monomer already appended to the host,
       decorations and lumen particles, including those accepted
       earlier in this call (``tolerance.intra``).

    Unlike a decoration, a lumen particle does not touch its site by
    construction, since the radial position of
    :func:`~polnet.sample.filaments.mt.decorations.sites.lumen_sites`
    is only an estimate from the bounding radius; hence test 3. An
    accepted monomer is appended to the host with
    :meth:`MTPolymer.add_lumen`.

    Args:
        polymer (MTPolymer): Host microtubule.
        species (Sequence[tuple[FootprintUnit, int, str]]):
            ``(unit, mmer_id, code)`` for each lumen species.
            ``unit.vtp`` is the particle surface;
            ``mmer_id``, at least 1, and ``code`` are stamped on its
            accepted particles.
        positions (npt.ArrayLike): World centroids in A, shape
            ``(m, 3)``.
        quaternions (npt.ArrayLike): Unit quaternions ``(w, x, y, z)`` in
            the world frame, shape ``(m, 4)``.
        species_idx (npt.ArrayLike): Index into ``species`` of each
            particle, shape ``(m,)``.
        voi (np.ndarray): Boolean 3-D VOI mask.
        v_size (float): Voxel size in A.
        tolerance (OverlapTolerance): Overlap tolerances.
        net (Network): Network the host polymer is registered in.
        pmer_index (int): Index of the host polymer in
            ``net.pmers_list``, excluded from test 2.

    Returns:
        list[Monomer]: The accepted particles, in particle order; a blocked
        candidate is dropped.

    Raises:
        ValueError: If the shapes of ``positions``, ``quaternions`` and
            ``species_idx`` do not match, or an entry of
            ``species_idx`` is out of range for ``species``.
    """
    positions = np.asarray(positions, dtype=float)
    quaternions = np.asarray(quaternions, dtype=float)
    species_idx = np.asarray(species_idx, dtype=int)

    if positions.ndim != 2 or positions.shape[1] != 3:
        raise ValueError("positions must have shape (m, 3).")
    m = positions.shape[0]
    if quaternions.shape != (m, 4):
        raise ValueError("quaternions must have shape (m, 4).")
    if species_idx.shape != (m,):
        raise ValueError("species_idx must have shape (m,).")
    n_species = len(species)
    if m and (
        int(species_idx.min()) < 0 or int(species_idx.max()) >= n_species
    ):
        raise ValueError("species_idx entries must index into species.")

    placed = []

    # Test 3: the host's own lattice dimers, fixed for the whole call,
    # so built once and not once per particle.
    n_lattice = polymer.num_lattice_mmers
    lattice_mmers = [polymer.get_monomer(k) for k in range(n_lattice)]
    lattice_centers = np.asarray(
        [mm.center_mass for mm in lattice_mmers], dtype=float
    ).reshape(-1, 3)

    # Test 4: running cache of the host's appended monomers
    # (decorations and earlier lumen particles), seeded from those the
    # host already carries and extended on every acceptance below, as
    # in decorate_polymer.
    host_mmers = [
        polymer.get_monomer(int(d_idx)) for d_idx in polymer.decoration_indices
    ]
    host_centers = np.asarray(
        [m.center_mass for m in host_mmers], dtype=float
    ).reshape(-1, 3)

    for i in range(m):
        unit, mmer_id, code = species[int(species_idx[i])]
        r = positions[i]
        q = quaternions[i]

        candidate = Monomer(unit.vtp, poly_diam(unit.vtp))
        candidate.rotate_q(q)
        candidate.translate(r)

        if _blocked_by_voi_or_net(
            candidate, voi, v_size, tolerance, net, pmer_index
        ):
            continue
        if _blocked_by_host(
            candidate, lattice_mmers, lattice_centers, tolerance.intra
        ):
            continue
        if _blocked_by_host(
            candidate, host_mmers, host_centers, tolerance.intra
        ):
            continue

        polymer.add_lumen(r, q, candidate, mmer_id, code=code)
        placed.append(candidate)
        host_mmers.append(candidate)
        host_centers = np.vstack([host_centers, candidate.center_mass])

    return placed
