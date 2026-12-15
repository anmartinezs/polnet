"""Single-tile density renderer: posed atoms -> one Fourier pass.

:func:`render_tile` renders one tile, optionally with a halo: it
transforms every :class:`Instances`' atoms into the box in
memory-bounded chunks, bins them into real-space accumulator grids at
``params.v_size`` or ``params.supersample`` times finer (one per
density term), convolves them once in Fourier space with the
per-element kernels (:mod:`polnet.render.kernels`), applies the lipid
membrane bands (:class:`Band`) and adds the continuum solvent
(:mod:`polnet.render.solvent`). Label seeding
(:mod:`polnet.render.labels`) streams through the same chunks.

Also here: :class:`RenderParams` (the parameters) and
:class:`RenderedTile` (the result); :func:`band_distance` and
:func:`box_mask` (a band's geometry on a tile);
:func:`transform_atoms` and :func:`bin_atoms` (the atom transform and
the nearest-voxel deposit); :func:`lipid_packing_min` (the threshold
of the displaced-lipid footprint).
"""

from collections.abc import Iterator, Sequence
from dataclasses import dataclass

import numpy as np
import torch

from polnet.templates.atoms import AtomSet

from . import kernels
from . import labels
from . import solvent

ELEMENT_SYMBOL = {1: "H", 6: "C", 7: "N", 8: "O", 15: "P", 16: "S"}

# The band's solvent exclusion is lifted over the footprint of the
# lipids another entity (a membrane protein) displaced -- band voxels with
# that entity's atoms near (its in-band vdW volume smoothed at
# FOOTPRINT_SIGMA_A above FOOTPRINT_EPS) and no lipid packing left (the
# membrane's own vdW volume smoothed at LIPID_PACKING_SIGMA_A, about the
# radius of one lipid's cross-section, sqrt(64 / pi) = 4.5 A, below
# lipid_packing_min(v_size)). That threshold is LIPID_PACKING_FRACTION of the
# lowest value the same quantity takes over the core of an intact POPC
# membrane at the render's voxel size (LIPID_PACKING_CORE_MIN, a measured
# table), so an intact membrane never qualifies: only space the displaced
# lipids left gets ice back.
FOOTPRINT_SIGMA_A = 6.0
FOOTPRINT_EPS = 1e-3
LIPID_PACKING_SIGMA_A = 5.0
LIPID_PACKING_FRACTION = 0.8

#: Pairs ``(v_size_A, minimum)`` per render voxel size, ``minimum`` being the
#: lowest LIPID_PACKING_SIGMA_A-smoothed lipid vdW fill over the core
#: ``|d| <= 15 A`` of an intact POPC bilayer (the r = 200 A vesicle without
#: membrane proteins, 64 A^2 per lipid). It rises with the voxel but for
#: the 7.5 A entry (a coarser voxel averages the packing over more
#: volume); between the entries it is interpolated linearly, outside them
#: held at the end values.
LIPID_PACKING_CORE_MIN = (
    (3.0, 0.2999),
    (4.0, 0.3126),
    (5.0, 0.3143),
    (6.0, 0.3233),
    (7.5, 0.3090),
    (10.0, 0.3517),
    (12.5, 0.3734),
    (15.0, 0.4228),
    (20.0, 0.4922),
)


def lipid_packing_min(v_size: float) -> float:
    """Footprint threshold: below it a band voxel holds no lipid packing.

    Args:
        v_size (float): Voxel size, in A, of the grid the lipid packing is
            evaluated on (:func:`render_tile` passes its fine grid's,
            ``v_size / supersample``).

    Returns:
        float: ``LIPID_PACKING_FRACTION`` of the intact core's lowest
        smoothed lipid vdW fill at that voxel size, read from
        :data:`LIPID_PACKING_CORE_MIN` by linear interpolation and held at
        its end values below 3 A and above 20 A.
    """
    v, low = zip(*LIPID_PACKING_CORE_MIN)
    return LIPID_PACKING_FRACTION * float(np.interp(float(v_size), v, low))


@dataclass
class RenderParams:
    """Density-rendering parameters (from the ``render`` YAML section).

    The dataclass validates nothing:
    :meth:`~polnet.render.config.RenderConfig.validate` and
    :func:`render_tile` do.

    Attributes:
        v_size (float): Render voxel size in A.
        density_model (str): ``"scattering"``, the only density model
            (:func:`polnet.render.kernels.kernel` refuses any other).
        resolution_A (float): Anchor resolution of the Gaussian kernel
            width, in A.
        gaussian_sigma_factor (float): Factor of the kernel width,
            ``sigma_A = gaussian_sigma_factor * resolution_A``.
        b_factor_A2 (float): Extra Debye-Waller damping
            ``exp(-b_factor_A2 s^2)``, ``s = |k| / 2``, on top of the
            resolution anchor, in A^2. Not applied on the
            ``weights="z"`` path of :func:`render_tile`.
        ice_density_g_cm3 (float): Bulk ice density in g/cm^3; ``0``
            disables the solvent entirely.
        ice_texture_amplitude (float): Texture amplitude, as a fraction
            of the ice level; ``0`` disables the texture.
        ice_texture_length_A (float): Texture correlation length in A.
        seed (int): Base seed of the texture field.
        tomo_index (int): Tomogram index, mixed into the texture seed.
        band_occupancy (str): How far an atomistic lipid membrane's band
            (:class:`Band`) excludes the solvent. ``"core"`` (default)
            excludes it over ``|d| <= band_core_A`` only; any other
            value is read as ``"full"``, the whole band, a comparison
            mode that leaves the head groups without water and darker
            than ice.
        band_core_A (float): Half-width of the hydrophobic core in A.
        fold_hydrogens (bool): Deposits the implicit hydrogens
            (:attr:`~polnet.templates.atoms.AtomSet.n_h`) at their
            heavy atoms: one extra ``f_H`` term weighted ``n_h``
            (weight ``Z + n_h`` on the ``weights="z"`` path of
            :func:`render_tile`). The occupancy and the labels do not
            see them; the level of the band core fill counts the two
            hydrogens of its CH2 only with it.
        band_core_fill (bool): Floors a band's core ``|d| <= band_core_A``
            at a hydrocarbon continuum, so a void between lipids renders
            as liquid hydrocarbon instead of vacuum (the core holds no
            solvent). Each core voxel gains
            ``V_hc * clip(1 - occ / occ_hc, 0, 1)``, ``occ`` being the
            atoms' smoothed van der Waals occupancy in ``[0, 1]`` and
            ``V_hc`` / ``occ_hc`` the level and the occupancy of liquid
            hydrocarbon at the density below, as given by
            :func:`polnet.render.solvent.hydrocarbon_level` and by
            :func:`polnet.render.solvent.hydrocarbon_occupancy`. Off by
            default. It skips the footprint of the lipids another entity
            displaced and changes neither the occupancy nor the labels.
        band_core_fill_density_g_cm3 (float): Mass density of that
            continuum as CH2, in g/cm^3. The default,
            :data:`polnet.render.solvent.HYDROCARBON_DENSITY_G_CM3`, is
            the heavy-atom density of the native CHARMM36 POPC core at
            its mid-plane, its least dense region.
        supersample (int): Render supersampling factor (``1`` = no
            supersampling); products stay at ``v_size``.
        supersample_taper (float): Start of the isotropic raised-cosine
            taper as a fraction of the coarse Nyquist; ``1.0`` = no
            taper. Read only when ``supersample > 1``.
    """

    v_size: float
    density_model: str = "scattering"
    resolution_A: float = 10.0
    gaussian_sigma_factor: float = 0.225
    b_factor_A2: float = 0.0
    ice_density_g_cm3: float = 0.93
    ice_texture_amplitude: float = 0.0
    ice_texture_length_A: float = 3.0
    seed: int = 0
    tomo_index: int = 0
    band_occupancy: str = "core"
    band_core_A: float = 15.0
    fold_hydrogens: bool = True
    band_core_fill: bool = False
    band_core_fill_density_g_cm3: float = solvent.HYDROCARBON_DENSITY_G_CM3
    supersample: int = 1
    supersample_taper: float = 0.7

    @property
    def sigma_A(self) -> float:
        """Gaussian kernel width in A, sigma factor times resolution."""
        return self.gaussian_sigma_factor * self.resolution_A

    @property
    def unit(self) -> str:
        """Unit of the density of a ``weights="potential"`` render, ``"V"``."""
        return "V"


@dataclass
class Instances:
    """Every posed copy of ONE template.

    Attributes:
        atoms (AtomSet): The template's atom set, local frame.
        positions (np.ndarray): Array of shape ``(N, 3)``, in A, VOI
            frame; read as float32.
        quaternions (np.ndarray): Array of shape ``(N, 4)``, unit
            quaternions ``(w, x, y, z)``, active convention: rotate the
            template's local frame, then translate to ``positions``.
            Read as float32 and not normalised.
        entity (int): Entity id (the motif table's ``label_registry``
            label) shared by every row of this template.
            :func:`render_tile` reads it when it is given ``bands``, to
            tell a band's own lipids from the other entities, and when
            asked for ``label_keys``, which need ``entity >= 1``.
        row_index (np.ndarray | None): int array of shape ``(N,)``, the
            motif-table row index of each posed copy; the instance id
            is ``row_index + 1``. Needed when :func:`render_tile` is
            asked for ``label_keys``.
    """

    atoms: AtomSet
    positions: np.ndarray
    quaternions: np.ndarray
    entity: int = 0
    row_index: np.ndarray | None = None


@dataclass
class Band:
    """The footprint band of an atomistic lipid membrane.

    ``|d| <= d_max_A`` around the membrane's mid-surface, where ``d``
    is the signed distance the lipids were placed on. It carries no
    density (the lipid rows do); it fills the solvent occupancy
    (:attr:`RenderParams.band_occupancy`) and seeds the entity label
    over the whole band, save the voxels another entity's own occupancy
    claims (:func:`polnet.render.labels.cede_band`).

    Attributes:
        entity (int): Entity id (the ``label`` of the lipid rows).
        d_max_A (float): Half-width of the band in A.
        geometry (dict): The mid-surface, as the sidecar's ``membranes``
            entry records it. :func:`band_distance` knows two types:
            ``{"type": "field", "field": <mrc>, "spacing_A": h, ...}``
            (the placement's own mesh-distance field, trilinearly
            interpolated) and the closed-form
            ``{"type": "sphere", "center_A": [...], "radius_A": r}``.
        field (torch.Tensor | None): For ``type = "field"``, the field
            itself as a tensor of shape ``(nx, ny, nz)`` (VOI frame,
            node ``i`` at ``i * spacing_A``), which the engine loads
            from the band ``.mrc`` as float64; ``None`` otherwise.
        label_box_A (tuple | None): ``((lo_x, lo_y, lo_z), (hi_x, hi_y,
            hi_z))`` in A, the sidecar entry's ``label_box_A``: the
            placement domain (VOI minus the ``voi_offset`` border,
            half-open ``lo <= centre < hi``). The label seeding and the
            solvent exclusion are clipped to it: outside the box a band
            voxel gets the background solvent and no membrane label.
            ``None`` (a sidecar entry without this key) renders the
            whole band.
    """

    entity: int
    d_max_A: float
    geometry: dict
    field: torch.Tensor | None = None
    label_box_A: (
        tuple[tuple[float, float, float], tuple[float, float, float]] | None
    ) = None


def box_mask(
    box: Sequence[Sequence[float]],
    shape: Sequence[int],
    origin_voxels: Sequence[int],
    v_size: float,
    device: str | torch.device,
) -> torch.Tensor:
    """Voxels of a tile whose centre lies in a box given in A, half-open.

    Voxel centres sit at ``(origin_voxels + index) * v_size``; a voxel
    is inside when ``lo <= centre < hi`` on every axis, as in
    :func:`~polnet.sample.membranes.lipids.label_box_a`, the rule that
    made the sample stage's ``bg_voi``.

    Args:
        box (Sequence[Sequence[float]]): ``((lo_x, lo_y, lo_z), (hi_x,
            hi_y, hi_z))`` in A.
        shape (Sequence[int]): ``(nx, ny, nz)`` of the tile.
        origin_voxels (Sequence[int]): Global voxel origin of the tile.
        v_size (float): Voxel size in A.
        device (str | torch.device): Torch device of the returned tensor.

    Returns:
        torch.Tensor: bool tensor of shape ``shape``.
    """
    lo, hi = box
    mask = torch.ones(
        tuple(int(s) for s in shape), dtype=torch.bool, device=device
    )
    for axis, (n, o) in enumerate(zip(shape, origin_voxels)):
        centres = (
            torch.arange(int(n), dtype=torch.float64, device=device) + float(o)
        ) * float(v_size)
        along = (centres >= float(lo[axis])) & (centres < float(hi[axis]))
        view = [1, 1, 1]
        view[axis] = int(n)
        mask &= along.reshape(view)
    return mask


def _interpolate_field(
    field: torch.Tensor,
    spacing: float,
    shape: Sequence[int],
    origin_voxels: Sequence[int],
    v_size: float,
    device: str | torch.device,
    slab: int = 8,
) -> torch.Tensor:
    """Trilinear interpolation of a ``(nx, ny, nz)`` field at voxel centres.

    Corner indices are clamped to the field's grid (a voxel outside the
    field's box reads its nearest face); the same interpolant as
    ``sample.membranes.lipids.field_values_at``, in float64.

    .. note:: Keep in sync with ``polnet.sample.membranes.lipids.
       field_values_at`` (its numpy twin): the envelope ``d_max`` is
       measured there and the band is cut here, so both must agree to
       float32 rounding. ``tests/unit/test_field_interpolants.py`` pins
       them together; it is deliberate that they are not unified.

    ``slab`` is the number of x-planes evaluated at once. The result
    does not depend on it (``tests/unit/test_render_memory.py``); it only
    bounds the float64 temporaries of the eight corners, which scale with
    the slab instead of the tile.
    """
    values = field.to(device=device, dtype=torch.float64)
    n_x, n_y, n_z = values.shape
    nx, ny, nz = (int(s) for s in shape)
    ox, oy, oz = (float(o) for o in origin_voxels)
    scale = float(v_size) / float(spacing)

    def corners(
        n_out: int, o: float, n_in: int
    ) -> tuple[torch.Tensor, torch.Tensor, torch.Tensor]:
        """Lower and upper corner indices on one axis, and the upper weight."""
        f = (
            torch.arange(n_out, dtype=torch.float64, device=device) + o
        ) * scale
        base = torch.floor(f)
        lo = base.to(torch.int64).clamp_(0, n_in - 1)
        hi = (base.to(torch.int64) + 1).clamp_(0, n_in - 1)
        w = (f - base).clamp_(0.0, 1.0)
        return lo, hi, w

    i0, i1, wx = corners(nx, ox, n_x)
    j0, j1, wy = corners(ny, oy, n_y)
    k0, k1, wz = corners(nz, oz, n_z)
    wy = wy[None, :, None]
    wz = wz[None, None, :]

    def gather(
        i: torch.Tensor, j: torch.Tensor, k: torch.Tensor
    ) -> torch.Tensor:
        """Field values at the outer product of three index vectors."""
        return values[i[:, None, None], j[None, :, None], k[None, None, :]]

    # The same expression as the one-shot form
    #   c00 = g(i0,j0,k0) (1-wx) + g(i1,j0,k0) wx   (c10, c01, c11 alike)
    #   c0 = c00 (1-wy) + c10 wy, c1 = c01 (1-wy) + c11 wy
    #   out = c0 (1-wz) + c1 wz
    # evaluated per slab of x-planes with each ``+`` written into its
    # left operand: every element goes through the same operations in
    # the same order, so the values are bit-identical, while the
    # temporaries scale with the slab instead of the tile.
    out = torch.empty((nx, ny, nz), dtype=torch.float64, device=device)
    for x0 in range(0, nx, max(int(slab), 1)):
        xs = slice(x0, min(x0 + max(int(slab), 1), nx))
        i0s, i1s, wxs = i0[xs], i1[xs], wx[xs][:, None, None]
        c00 = gather(i0s, j0, k0) * (1.0 - wxs)
        c00 += gather(i1s, j0, k0) * wxs
        c10 = gather(i0s, j1, k0) * (1.0 - wxs)
        c10 += gather(i1s, j1, k0) * wxs
        c0 = c00 * (1.0 - wy)
        c0 += c10 * wy
        del c00, c10
        c01 = gather(i0s, j0, k1) * (1.0 - wxs)
        c01 += gather(i1s, j0, k1) * wxs
        c11 = gather(i0s, j1, k1) * (1.0 - wxs)
        c11 += gather(i1s, j1, k1) * wxs
        c1 = c01 * (1.0 - wy)
        c1 += c11 * wy
        del c01, c11
        c0 *= 1.0 - wz
        c0 += c1 * wz
        out[xs] = c0
        del c0, c1
    return out


def band_distance(
    geometry: dict,
    shape: Sequence[int],
    origin_voxels: Sequence[int],
    v_size: float,
    device: str | torch.device,
    field: torch.Tensor | None = None,
) -> torch.Tensor:
    """Signed distance to a band's mid-surface at every voxel centre.

    Voxel centres sit at ``(origin_voxels + index) * v_size``, the
    convention of :mod:`polnet.render.tiles` and of the nodes of the
    placement field. For geometry ``type = "field"`` the distance is that
    field, trilinearly interpolated in float64 with its indices clamped to
    the grid (a voxel outside the field's box reads the nearest face, a
    voxel centre on a node takes the node's value). For ``"sphere"`` it is
    the closed form ``|x - center_A| - radius_A``.

    Args:
        geometry (dict): A :attr:`Band.geometry` mapping.
        shape (Sequence[int]): ``(nx, ny, nz)`` of the tile, halo included.
        origin_voxels (Sequence[int]): Global voxel origin of the tile.
        v_size (float): Voxel size in A.
        device (str | torch.device): Torch device of the returned tensor.
        field (torch.Tensor | None): :attr:`Band.field`, needed for
            ``type = "field"`` and not read for ``"sphere"``.

    Returns:
        torch.Tensor: float64 tensor of shape ``shape``, in A; negative
        inside a sphere, with the sign of the field's values otherwise.

    Raises:
        ValueError: For ``"field"`` without a field tensor.
        NotImplementedError: For any geometry type but ``"field"`` and
            ``"sphere"``, a geometry without ``type`` included.
        KeyError: For ``"field"`` with a field tensor and no ``spacing_A``,
            or for ``"sphere"`` without ``center_A`` or ``radius_A``.
    """
    kind = geometry.get("type")
    if kind == "field":
        if field is None:
            raise ValueError(
                "band geometry 'field' needs the field tensor (Band.field)"
            )
        return _interpolate_field(
            field,
            float(geometry["spacing_A"]),
            shape,
            origin_voxels,
            v_size,
            device,
        )
    if kind != "sphere":
        raise NotImplementedError(
            f"band geometry {kind!r}: only 'field' and 'sphere' "
            "are implemented"
        )
    nx, ny, nz = (int(s) for s in shape)
    ox, oy, oz = (float(o) for o in origin_voxels)
    x = (torch.arange(nx, dtype=torch.float64, device=device) + ox) * v_size
    y = (torch.arange(ny, dtype=torch.float64, device=device) + oy) * v_size
    z = (torch.arange(nz, dtype=torch.float64, device=device) + oz) * v_size
    centre = torch.as_tensor(
        geometry["center_A"], dtype=torch.float64, device=device
    )
    r2 = (
        (x[:, None, None] - centre[0]) ** 2
        + (y[None, :, None] - centre[1]) ** 2
        + (z[None, None, :] - centre[2]) ** 2
    )
    return torch.sqrt(r2) - float(geometry["radius_A"])


@dataclass
class RenderedTile:
    """One rendered tile.

    The tensors are on the render device. ``(nx, ny, nz)`` is the tile's
    shape and a flat tensor holds its ``nx * ny * nz`` voxels in that order.
    "Another entity" is an :class:`Instances` of the rendered ``instances``
    whose entity is not a band's.

    Attributes:
        density (torch.Tensor): float32 ``(nx, ny, nz)`` tensor, absolute
            density in ``unit``.
        occupancy (torch.Tensor): float32 ``(nx, ny, nz)`` tensor, van der
            Waals occupancy in ``[0, 1]``, the bands' fill included.
        ice_level (float): The constant ice level, in volts; ``0.0`` at
            ``ice_density_g_cm3 = 0``.
        unit (str): Physical unit of ``density``: ``"V"``, or ``"e/A3"``
            for a ``weights="z"`` render.
        label_keys (torch.Tensor | None): int64 flat tensor, per voxel the
            highest key ``entity * 2**32 + instance`` among the atoms binned
            in it and the bands that cover it (instance 0), zero where
            unset; ``None`` unless ``render_tile`` was called with
            ``label_keys=True``, like ``atom_occupancy``.
        atom_occupancy (torch.Tensor | None): float32 ``(nx, ny, nz)``
            tensor, the atom-only van der Waals occupancy in ``[0, 1]``,
            without the band term; ``None`` without ``label_keys=True``.
        band_fill (torch.Tensor | None): float32 ``(nx, ny, nz)`` tensor,
            ``1`` where a band excludes the solvent (per
            :attr:`RenderParams.band_occupancy`), ``0`` elsewhere and on
            ``band_footprint``; ``None`` when no band was given.
        band_mask (torch.Tensor | None): bool ``(nx, ny, nz)`` tensor, the
            union of every band's ``|d| <= d_max`` inside its
            ``label_box_A``, the voxels the bands' entity labels cover;
            ``None`` when no band was given.
        claim_keys (torch.Tensor | None): int32 flat tensor, the keys of
            ``label_keys`` seeded only by the atoms of the other entities
            (proteins, filaments) and never by a band, stored as codes of
            ``key_table``; ``None`` unless ``label_keys=True``, a band was
            given and ``instances`` held another entity.
        claim_occupancy (torch.Tensor | None): float32 ``(nx, ny, nz)``
            tensor, the van der Waals occupancy in ``[0, 1]`` of those same
            atoms alone, the voxels they may take from a band; ``None``
            whenever ``claim_keys`` is.
        band_keys (torch.Tensor | None): int32 flat tensor, the keys of the
            band voxels with the other entities' atoms left out (the bands'
            own lipid atoms and band seeds), zero outside the bands, stored
            as codes of ``key_table``: the membrane label a band voxel keeps
            when no other entity's occupancy claims it; ``None`` whenever
            ``claim_keys`` is.
        band_footprint (torch.Tensor | None): bool ``(nx, ny, nz)`` tensor,
            the band voxels whose solvent exclusion was lifted because
            another entity displaced the lipids there (see
            :func:`lipid_packing_min`), whatever ``label_keys``; ``None``
            unless a band was given and ``instances`` held another entity.
        key_table (torch.Tensor | None): int64 tensor, the sorted packed
            keys that ``claim_keys`` and ``band_keys`` index, code ``c``
            being ``key_table[c - 1]``; ``None`` whenever ``claim_keys`` is.
    """

    density: torch.Tensor
    occupancy: torch.Tensor
    ice_level: float
    unit: str
    label_keys: torch.Tensor | None = None
    atom_occupancy: torch.Tensor | None = None
    band_fill: torch.Tensor | None = None
    band_mask: torch.Tensor | None = None
    claim_keys: torch.Tensor | None = None
    claim_occupancy: torch.Tensor | None = None
    band_keys: torch.Tensor | None = None
    band_footprint: torch.Tensor | None = None
    key_table: torch.Tensor | None = None


def quat_to_mat_batch(q: torch.Tensor) -> torch.Tensor:
    """Batched quaternion (w, x, y, z) -> 3x3 rotation matrix.

    The convention and the formula of
    :func:`polnet.utils.affine.quat_to_mat`, one matrix per row of
    ``q``. The rows are not normalised: a rotation comes out of a
    unit quaternion only.

    Args:
        q (torch.Tensor): float tensor of shape ``(N, 4)``.

    Returns:
        torch.Tensor: Tensor of shape ``(N, 3, 3)``, of the dtype of ``q``.
    """
    q0, q1, q2, q3 = q[:, 0], q[:, 1], q[:, 2], q[:, 3]

    r00 = 2 * (q0 * q0 + q1 * q1) - 1
    r01 = 2 * (q1 * q2 - q0 * q3)
    r02 = 2 * (q1 * q3 + q0 * q2)

    r10 = 2 * (q1 * q2 + q0 * q3)
    r11 = 2 * (q0 * q0 + q2 * q2) - 1
    r12 = 2 * (q2 * q3 - q0 * q1)

    r20 = 2 * (q1 * q3 - q0 * q2)
    r21 = 2 * (q2 * q3 + q0 * q1)
    r22 = 2 * (q0 * q0 + q3 * q3) - 1

    rows = (
        torch.stack((r00, r01, r02), dim=-1),
        torch.stack((r10, r11, r12), dim=-1),
        torch.stack((r20, r21, r22), dim=-1),
    )
    return torch.stack(rows, dim=-2)


def transform_atoms(
    instances: Instances, device: str | torch.device
) -> tuple[torch.Tensor, torch.Tensor, torch.Tensor, torch.Tensor]:
    """Transform every posed copy of one template's atoms into the box.

    ``r = R(q) . a + t`` for every atom ``a`` of the template, one
    posed copy per row of ``instances.positions``.

    Args:
        instances (Instances): Posed copies of one template.
        device (str | torch.device): Torch device of the four
            returned tensors.

    Returns:
        tuple[torch.Tensor, torch.Tensor, torch.Tensor, torch.Tensor]:
        ``(xyz, z, vdw, n_h)``, of shape ``(N * M, 3)`` for ``xyz`` and
        ``(N * M,)`` for the others, where ``N`` is the instance count and
        ``M`` the atom count, copy after copy with each copy's atoms in
        template order; ``xyz`` float32 in A in the VOI frame, ``z`` int64
        atomic number, ``vdw`` float32 van der Waals volume, ``n_h`` float32
        implicit-hydrogen count of each heavy atom.
    """
    atoms = instances.atoms
    local_xyz = torch.as_tensor(atoms.xyz, dtype=torch.float32, device=device)
    z = torch.as_tensor(atoms.z, dtype=torch.int64, device=device)
    vdw = torch.as_tensor(
        atoms.vdw_volume_A3, dtype=torch.float32, device=device
    )
    n_h = torch.as_tensor(atoms.n_h, dtype=torch.float32, device=device)
    positions = torch.as_tensor(
        instances.positions, dtype=torch.float32, device=device
    )
    quaternions = torch.as_tensor(
        instances.quaternions, dtype=torch.float32, device=device
    )

    n_inst = positions.shape[0]
    rot = quat_to_mat_batch(quaternions)
    xyz = torch.einsum("nij,mj->nmi", rot, local_xyz) + positions[:, None, :]
    xyz = xyz.reshape(-1, 3)
    z_full = z.repeat(n_inst)
    vdw_full = vdw.repeat(n_inst)
    n_h_full = n_h.repeat(n_inst)
    return xyz, z_full, vdw_full, n_h_full


def bin_atoms(
    xyz: torch.Tensor,
    weights: torch.Tensor,
    shape: Sequence[int],
    origin_voxels: Sequence[int],
    v_size: float,
) -> torch.Tensor:
    """Nearest-voxel deposit of ``weights`` into a grid.

    An atom goes to voxel ``round(xyz / v_size) - origin_voxels``
    (``torch.round``, a half to the even index) and the weights of a
    voxel are summed. Atoms landing outside ``shape`` are dropped.

    Args:
        xyz (torch.Tensor): float tensor of shape ``(K, 3)``, in A,
            in the VOI frame.
        weights (torch.Tensor): Tensor of shape ``(K,)``, converted
            to float32.
        shape (Sequence[int]): ``(nx, ny, nz)`` of the output grid.
        origin_voxels (Sequence[int]): Global voxel origin of the grid.
        v_size (float): Voxel size in A.

    Returns:
        torch.Tensor: float32 tensor of shape ``shape``, xyz order, on
        the device of ``xyz``.
    """
    nx, ny, nz = shape
    origin = torch.as_tensor(
        tuple(origin_voxels), dtype=torch.long, device=xyz.device
    )
    idx = torch.round(xyz / v_size).long() - origin
    inside = (
        (idx[:, 0] >= 0)
        & (idx[:, 0] < nx)
        & (idx[:, 1] >= 0)
        & (idx[:, 1] < ny)
        & (idx[:, 2] >= 0)
        & (idx[:, 2] < nz)
    )
    idx = idx[inside]
    w = weights[inside].to(torch.float32)

    grid = torch.zeros(nx * ny * nz, dtype=torch.float32, device=xyz.device)
    flat = (idx[:, 0] * ny + idx[:, 1]) * nz + idx[:, 2]
    grid.index_put_((flat,), w, accumulate=True)
    return grid.reshape(nx, ny, nz)


def _atom_id_tensors(
    inst: Instances, n_atoms: int, device: str | torch.device
) -> tuple[torch.Tensor, torch.Tensor]:
    """Per-atom ``(entity, instance)`` id tensors for one ``Instances``.

    One row's ``entity`` is constant across its atoms; its instance id
    (``row_index + 1``) is likewise repeated over the row's atoms, in the
    same ``(row, atom)`` order :func:`transform_atoms` flattens to.

    Args:
        inst (Instances): The posed template whose atoms were just
            transformed.
        n_atoms (int): Atom count of ``inst.atoms`` (its local frame).
        device (str | torch.device): Torch device for the returned
            tensors.

    Returns:
        tuple[torch.Tensor, torch.Tensor]: ``(entity, instance)``, int32
        tensors of shape ``(N * n_atoms,)``.
    """
    row_index = torch.as_tensor(
        inst.row_index, dtype=torch.int64, device=device
    )
    entity = torch.full(
        (row_index.shape[0] * n_atoms,),
        int(inst.entity),
        dtype=torch.int32,
        device=device,
    )
    instance = torch.repeat_interleave(row_index + 1, n_atoms).to(torch.int32)
    return entity, instance


def _chunk_instances(
    instances: list[Instances], chunk_atoms: int | None
) -> Iterator[Instances]:
    """Split each :class:`Instances` into posed-atom-bounded slices.

    Every slice keeps ``n_rows * inst.atoms.n_atoms <= chunk_atoms``,
    at least one row per slice regardless of ``chunk_atoms``; an
    ``Instances`` with zero rows yields nothing. ``chunk_atoms = None``
    yields one slice per ``Instances``, unchanged.

    Args:
        instances (list[Instances]): One entry per posed template.
        chunk_atoms (int | None): Posed-atom count budget per slice, or
            ``None``.

    Yields:
        Instances: Row-sliced copies of each input, same ``atoms`` and
        ``entity``, in row order.
    """
    for inst in instances:
        n_rows = inst.positions.shape[0]
        if n_rows == 0:
            continue
        if chunk_atoms is None:
            step = n_rows
        else:
            step = max(1, chunk_atoms // max(inst.atoms.n_atoms, 1))
        for start in range(0, n_rows, step):
            end = min(start + step, n_rows)
            row_index = (
                inst.row_index[start:end]
                if inst.row_index is not None
                else None
            )
            yield Instances(
                atoms=inst.atoms,
                positions=inst.positions[start:end],
                quaternions=inst.quaternions[start:end],
                entity=inst.entity,
                row_index=row_index,
            )


def _band_fields(
    bands: list[Band],
    shape: Sequence[int],
    origin_voxels: Sequence[int],
    v_size: float,
    params: RenderParams,
    device: str | torch.device,
    with_core: bool = False,
) -> Iterator[tuple[Band, torch.Tensor, torch.Tensor, torch.Tensor | None]]:
    """Yield ``(band, inside, fill, core)`` per band on the given grid.

    ``core`` is the band's core ``|d| <= band_core_A`` inside the
    band, whatever ``band_occupancy`` dries (the region the band core
    fill floors); it is only built when ``with_core`` is set and is
    ``None`` otherwise.
    """
    for band in bands:
        d_abs = band_distance(
            band.geometry,
            shape,
            origin_voxels,
            v_size,
            device,
            field=band.field,
        )
        d_abs.abs_()
        inside = d_abs <= float(band.d_max_A)
        if band.label_box_A is not None:
            # The placement domain: no lipids were placed outside it
            # and the sample's collision band stops there, so neither
            # the label nor the solvent override reach past it (the
            # margin is background ice, unlabelled).
            inside &= box_mask(
                band.label_box_A, shape, origin_voxels, v_size, device
            )
        if params.band_occupancy == "core":
            fill = (d_abs <= float(params.band_core_A)) & inside
        else:
            fill = inside
        core = None
        if with_core:
            core = (
                fill
                if params.band_occupancy == "core"
                else (d_abs <= float(params.band_core_A)) & inside
            )
        yield band, inside, fill, core


def _strided(field: torch.Tensor, ss: int) -> torch.Tensor:
    """Return ``field`` sampled at every ``ss``-th voxel (a view).

    The coarse voxel ``i`` of a render with ``supersample = ss`` sits
    at fine voxel ``ss i``, so this is the coarse sampling of a fine
    field; ``ss = 1`` returns ``field`` itself.
    """
    if ss == 1:
        return field
    return field[::ss, ::ss, ::ss]


def _crop_fine(
    grid: torch.Tensor,
    lowpass: torch.Tensor,
    fine_shape: Sequence[int],
    shape: Sequence[int],
) -> torch.Tensor:
    """Taper a fine real grid and Fourier-crop it to ``shape``."""
    spectrum = torch.fft.rfftn(grid) * lowpass
    return torch.fft.irfftn(
        kernels.fourier_crop(spectrum, fine_shape, shape), s=shape
    )


def render_tile(
    instances: list[Instances],
    shape: Sequence[int],
    params: RenderParams,
    device: str | torch.device = "cpu",
    origin_voxels: Sequence[int] = (0, 0, 0),
    norm_shape: Sequence[int] | None = None,
    chunk_atoms: int | None = None,
    label_keys: bool = False,
    bands: list[Band] | None = None,
    weights: str = "potential",
) -> RenderedTile:
    """Render one density tile from posed templates.

    Transforms and bins every :class:`Instances`' atoms, chunk by chunk,
    into one real-space grid per density term plus one van der Waals grid;
    the density grids are convolved with their kernels and summed in
    Fourier space before a single inverse transform. The van der Waals
    occupancy takes any lipid band before its clamp to ``[0, 1]``, the band
    cores are floored at the hydrocarbon continuum when
    ``params.band_core_fill`` asks for it, and the solvent is added as
    ``ice_level * (1 - occupancy)``, with its texture when
    ``params.ice_texture_amplitude > 0``. An empty ``instances`` list is
    valid: a box of ice.

    With ``params.supersample = s > 1`` the atoms are binned on a grid of
    ``s * shape`` voxels of ``v_size / s`` and the bands, the clamp, the
    core fill and the ice fill are evaluated there. The density and the
    occupancies are then tapered (``params.supersample_taper``), cropped to
    ``shape`` by :func:`polnet.render.kernels.fourier_crop` and the
    occupancies clamped again; the texture is added at ``shape``. The label
    keys are seeded at ``shape``, and the masks of the returned tile are the
    fine ones at every ``s``-th voxel.

    Args:
        instances (list[Instances]): One entry per posed template.
        shape (Sequence[int]): ``(nx, ny, nz)`` of the tile, with its
            halo if it has one.
        params (RenderParams): Rendering parameters.
        device (str | torch.device): Torch device to render on.
        origin_voxels (Sequence[int]): Global voxel origin of the tile;
            voxel ``i`` is centred at ``(origin_voxels + i) * v_size``.
        norm_shape (Sequence[int] | None): Shape the texture field's
            Parseval factor is computed on; ``None`` uses ``shape`` itself
            (a single-tile render).
        chunk_atoms (int | None): Posed-atom count budget per transform/bin
            chunk (:func:`polnet.render.tiles.chunk_atoms`), a chunk holding
            at least one row; ``None`` means one chunk per ``Instances``.
        label_keys (bool): When ``True``, the returned :class:`RenderedTile`
            also carries ``label_keys`` and ``atom_occupancy`` and, with a
            band and another entity in ``instances``, the claim and band
            key grids. Every ``Instances`` then needs a ``row_index`` and
            an entity ``>= 1`` (key 0 means unset).
        bands (list[Band] | None): One :class:`Band` per atomistic lipid
            membrane; ``None`` or an empty list is no band. A band adds
            **no density**: it sets the occupancy to 1 over ``|d| <= d_max``
            (over the core only with ``params.band_occupancy = "core"``),
            except on the footprint of the lipids another entity displaced
            (:func:`lipid_packing_min`). With ``label_keys=True`` it seeds
            every voxel of ``|d| <= d_max`` with its entity's key at
            instance 0, which loses by ``amax`` to the membrane's own lipid
            atoms and to the atoms of an entity of higher id. A band with a
            :attr:`Band.label_box_A` fills and seeds only inside that box.
        weights (str): ``"potential"`` (default) renders the electrostatic
            potential in volts: one grid per element present, each
            contributing ``C f_e`` blurred by the anchor Gaussian of
            ``params.sigma_A``, plus, with ``params.fold_hydrogens``, an
            ``f_H`` grid weighted by each heavy atom's ``n_h``. ``"z"`` is
            the footprint path (:func:`polnet.templates.cache.footprint`):
            one grid of weight ``Z`` (``Z + n_h`` when folding) under the
            anchor Gaussian alone, in e/A^3.

    Returns:
        RenderedTile: The density, the occupancy, the ice level and the
        unit, plus the label and band fields the arguments ask for.

    Raises:
        ValueError: If ``weights`` is neither of the above; if it is ``"z"``
            with a solvent (``params.ice_density_g_cm3 > 0``), with the
            band core fill or with ``params.supersample > 1``; if the fill
            is asked for at a density ``<= 0``; if ``params.supersample > 1``
            with a ``params.supersample_taper`` outside ``(0, 1]``; if
            ``instances`` holds a posed atom, ``weights`` is ``"potential"``
            and ``params.density_model`` is not ``"scattering"``; or if a
            band of geometry type ``"field"`` has no ``field``.
        KeyError: With ``weights="potential"``, if a posed atom's atomic
            number is not a key of ``ELEMENT_SYMBOL`` (H, C, N, O, P and S).
        TypeError: With ``label_keys=True``, if an ``Instances`` with rows
            has no ``row_index``.
        NotImplementedError: If a band's geometry type is neither
            ``"field"`` nor ``"sphere"``.
    """
    if weights not in ("potential", "z"):
        raise ValueError(f"unknown weights: {weights!r}")
    if weights == "z" and params.ice_density_g_cm3 > 0:
        raise ValueError(
            "weights='z' is the footprint path and takes no solvent "
            "(set ice_density_g_cm3 = 0)"
        )
    if params.band_core_fill:
        if weights == "z":
            raise ValueError(
                "weights='z' is the footprint path and takes no band "
                "core fill (set band_core_fill = False)"
            )
        if params.band_core_fill_density_g_cm3 <= 0:
            raise ValueError(
                "band_core_fill_density_g_cm3 must be > 0, got "
                f"{params.band_core_fill_density_g_cm3}"
            )
    use_z = weights == "z"
    ss = int(params.supersample)
    if use_z and ss > 1:
        raise ValueError(
            "weights='z' is the footprint path and is not supersampled "
            "(set supersample = 1)"
        )
    shape = tuple(int(s) for s in shape)
    nx, ny, nz = shape
    n_voxels = nx * ny * nz
    k2 = kernels.k2_grid(shape, params.v_size, device)
    if ss > 1:
        # Bin and convolve on the fine grid, crop back to ``shape``.
        grid_shape = tuple(ss * n for n in shape)
        grid_v = params.v_size / ss
        grid_origin = tuple(ss * int(o) for o in origin_voxels)
        k2_fine = kernels.k2_grid(grid_shape, grid_v, device)
        lowpass = kernels.taper(
            k2_fine, params.v_size, params.supersample_taper
        )
    else:
        grid_shape = shape
        grid_v = params.v_size
        grid_origin = origin_voxels
        k2_fine = k2
        lowpass = None

    key_grid = None
    if label_keys:
        key_grid = torch.zeros(n_voxels, dtype=torch.int64, device=device)

    vdw_grid = torch.zeros(grid_shape, dtype=torch.float32, device=device)
    # The atoms of the entities that are not a band (proteins,
    # filaments) are binned a second time, alone, for the band voxels
    # their own occupancy takes from the membrane label.
    band_entities = {int(band.entity) for band in bands} if bands else set()
    # The vdW split feeds the solvent (the displaced-lipid footprint)
    # whatever outputs are asked for; the key grids only the labels.
    claim_keys = claim_vdw = band_keys = band_vdw = key_table = None
    if bands and any(
        int(inst.entity) not in band_entities for inst in instances
    ):
        claim_vdw = torch.zeros(grid_shape, dtype=torch.float32, device=device)
        band_vdw = torch.zeros(grid_shape, dtype=torch.float32, device=device)
        if label_keys:
            # The claim and band grids hold int32 codes of the keys
            # this tile can see (every row of every Instances plus one
            # bare key per band), in key order, not packed int64 keys;
            # the amax rule is unchanged by the re-indexing.
            key_table = labels.key_table(
                torch.cat(
                    [
                        int(inst.entity) * labels.INSTANCE_BITS
                        + torch.as_tensor(
                            inst.row_index, dtype=torch.int64, device=device
                        )
                        + 1
                        for inst in instances
                    ]
                    + [
                        torch.tensor(
                            [int(band.entity) * labels.INSTANCE_BITS],
                            dtype=torch.int64,
                            device=device,
                        )
                        for band in bands
                    ]
                )
            )
            claim_keys = torch.zeros(
                n_voxels, dtype=torch.int32, device=device
            )
            band_keys = torch.zeros(n_voxels, dtype=torch.int32, device=device)
    if use_z:
        weight_grid = torch.zeros(
            grid_shape, dtype=torch.float32, device=device
        )
    else:
        element_grids: dict[str, torch.Tensor] = {}

    # Deposit rule. Potential path: one grid of unit weights per
    # element and, with ``fold_hydrogens``, one ``"H"`` grid weighted
    # ``n_H`` at each heavy atom's position, next to the per-element
    # ones. Footprint path: one grid of weight ``Z`` (``Z + n_H`` when
    # folding). The van der Waals grid and the labels never see the
    # hydrogens.
    for chunk in _chunk_instances(instances, chunk_atoms):
        xyz, z, vdw, n_h = transform_atoms(chunk, device)
        if use_z:
            weight = z.to(torch.float32)
            if params.fold_hydrogens:
                weight = weight + n_h
            weight_grid += bin_atoms(
                xyz, weight, grid_shape, grid_origin, grid_v
            )
        else:
            if params.fold_hydrogens and float(n_h.sum()) > 0.0:
                h_grid = element_grids.setdefault(
                    "H",
                    torch.zeros(
                        grid_shape, dtype=torch.float32, device=device
                    ),
                )
                h_grid += bin_atoms(xyz, n_h, grid_shape, grid_origin, grid_v)
            for z_value in torch.unique(z).tolist():
                mask = z == z_value
                element = ELEMENT_SYMBOL[int(z_value)]
                grid = element_grids.setdefault(
                    element,
                    torch.zeros(
                        grid_shape, dtype=torch.float32, device=device
                    ),
                )
                grid += bin_atoms(
                    xyz[mask],
                    torch.ones(
                        int(mask.sum()), dtype=torch.float32, device=device
                    ),
                    grid_shape,
                    grid_origin,
                    grid_v,
                )
        vdw_binned = bin_atoms(xyz, vdw, grid_shape, grid_origin, grid_v)
        vdw_grid += vdw_binned
        if claim_vdw is not None:
            if int(chunk.entity) in band_entities:
                band_vdw += vdw_binned
            else:
                claim_vdw += vdw_binned
        if label_keys:
            entity, instance = _atom_id_tensors(
                chunk, chunk.atoms.n_atoms, device
            )
            labels.seed_keys(
                key_grid,
                xyz,
                entity,
                instance,
                shape,
                origin_voxels,
                params.v_size,
            )
            if claim_keys is not None:
                own_keys = (
                    band_keys
                    if int(chunk.entity) in band_entities
                    else claim_keys
                )
                labels.seed_codes(
                    own_keys,
                    xyz,
                    labels.encode(key_table, entity, instance),
                    shape,
                    origin_voxels,
                    params.v_size,
                )
        del vdw_binned

    if use_z:
        binned = weight_grid / grid_v**3
        spectrum = torch.fft.rfftn(binned) * kernels.gaussian(
            k2, params.sigma_A
        )
        del weight_grid
    else:
        spectrum = torch.zeros_like(k2_fine, dtype=torch.complex64)
        for element in list(element_grids):
            grid = element_grids.pop(element)
            # Scaled and summed in place, so no extra full grid stays
            # alive per element.
            grid /= grid_v**3
            spectrum += torch.fft.rfftn(grid) * kernels.kernel(
                params.density_model,
                element,
                k2_fine,
                sigma_A=params.sigma_A,
                b_factor_A2=params.b_factor_A2,
            )
            del grid

    if lowpass is None:
        density = torch.fft.irfftn(spectrum, s=shape)
    else:
        # The non-linear steps run on the fine grid.
        total_fine = torch.fft.irfftn(spectrum, s=grid_shape)
    del spectrum

    # The atom term is computed once and reused for both the atom-only
    # occupancy and the combined one.
    smoothed_vdw = solvent.vdw_fill(vdw_grid, grid_v, k2_fine, params.sigma_A)
    del vdw_grid
    claim_occ = None
    if claim_keys is not None:
        claim_occ = torch.clamp(
            solvent.vdw_fill(claim_vdw, grid_v, k2_fine, params.sigma_A),
            0.0,
            1.0,
        )
        # Tapered and cropped like the atom-only occupancy below.
        if lowpass is not None:
            claim_occ = torch.clamp(
                _crop_fine(claim_occ, lowpass, grid_shape, shape), 0.0, 1.0
            )

    # Lipid membrane bands: solvent exclusion and label
    # seeding from the geometric band, no density term. At ``s > 1``
    # they live on the fine grid; the labels see every ``s``-th voxel
    # (the coarse voxel centre is the fine voxel ``s i``).
    band_fill = band_mask = core_fill = None
    if bands:
        band_fill = torch.zeros(grid_shape, dtype=torch.float32, device=device)
        band_mask = torch.zeros(grid_shape, dtype=torch.bool, device=device)
        if params.band_core_fill:
            core_fill = torch.zeros(
                grid_shape, dtype=torch.bool, device=device
            )
        for band, inside, fill, core in _band_fields(
            bands,
            grid_shape,
            grid_origin,
            grid_v,
            params,
            device,
            with_core=core_fill is not None,
        ):
            band_fill = torch.maximum(band_fill, fill.to(torch.float32))
            band_mask |= inside
            if core_fill is not None:
                # The core the continuum floors, whatever the band
                # mode dries; the displaced lipids' footprint is cut
                # from it below, with the drying.
                core_fill |= core
            if label_keys:
                inside_c = _strided(inside, ss).reshape(-1)
                labels.seed_band(key_grid, inside_c, int(band.entity))
                if band_keys is not None:
                    labels.seed_band_code(
                        band_keys,
                        inside_c,
                        labels.encode_one(key_table, int(band.entity)),
                    )
                del inside_c
            del inside, fill, core
    band_footprint = None
    if band_keys is not None:
        band_keys.masked_fill_(~_strided(band_mask, ss).reshape(-1), 0)
    if claim_vdw is not None:
        # No solvent exclusion where the lipids were displaced, so
        # the solvent fills what the protein leaves (water, not vacuum);
        # the intact membrane's core stays dry (see lipid_packing_min).
        # Evaluated at the render grid, at ``s > 1`` the fine one.
        near = (
            solvent.vdw_fill(
                claim_vdw * band_mask, grid_v, k2_fine, FOOTPRINT_SIGMA_A
            )
            > FOOTPRINT_EPS
        )
        packed = solvent.vdw_fill(
            band_vdw, grid_v, k2_fine, LIPID_PACKING_SIGMA_A
        ) >= lipid_packing_min(grid_v)
        band_footprint = band_mask & near & ~packed
        band_fill.masked_fill_(band_footprint, 0.0)
        if core_fill is not None:
            core_fill &= ~band_footprint
        del near, packed, claim_vdw, band_vdw

    total_occ = smoothed_vdw
    if band_fill is not None:
        # The band *forces* the occupancy, it does not add to it: the
        # Fourier-smoothed vdW term rings slightly negative near sharp
        # features, and ``1 + (-0.016)`` would let ice back in.
        total_occ = torch.maximum(total_occ, band_fill)
    occ = torch.clamp(total_occ, 0.0, 1.0)
    atom_occ = None
    if label_keys:
        atom_occ = torch.clamp(smoothed_vdw, 0.0, 1.0)

    if core_fill is not None:
        # The hydrocarbon continuum of the core. The band dried the
        # core above, so what the lipid atoms leave would be vacuum;
        # it is liquid hydrocarbon instead: the shortfall of the atoms'
        # own occupancy against the continuum's, times its level --
        # the full level in a void, nothing where the atoms pack at
        # the continuum's density or beyond, zero outside the core.
        # The solvent term below is untouched (the core's occupancy
        # is 1 either way).
        shortfall = torch.clamp(smoothed_vdw, 0.0, 1.0)
        shortfall.div_(
            solvent.hydrocarbon_occupancy(params.band_core_fill_density_g_cm3)
        )
        shortfall.neg_().add_(1.0).clamp_(0.0, 1.0)
        shortfall.mul_(core_fill)
        # Added before the crop at ``s > 1``: the
        # shortfall is non-linear in the occupancy, so it is taken on
        # the fine grid and tapered and cropped with the atoms and
        # the ice.
        target = density if lowpass is None else total_fine
        target.add_(
            shortfall,
            alpha=solvent.hydrocarbon_level(
                params.band_core_fill_density_g_cm3, params.fold_hydrogens
            ),
        )
        del shortfall, core_fill, target

    ice_lvl = solvent.ice_level(params.ice_density_g_cm3)
    if lowpass is None:
        if params.ice_density_g_cm3 > 0:
            density = density + ice_lvl * (1.0 - occ)
    else:
        if params.ice_density_g_cm3 > 0:
            total_fine = total_fine + ice_lvl * (1.0 - occ)
        # The total density (atoms, core fill, ice), the occupancy and,
        # with ``label_keys``, the atom-only occupancy are each multiplied
        # by the isotropic raised-cosine taper of the coarse Nyquist and
        # cropped to ``shape``, and the occupancies re-clamped to
        # ``[0, 1]``: the harmonics of the clamp and of the ice fill are
        # removed by the crop instead of folded by the coarse sampling.
        # The ice is not added again at ``shape``; the texture below
        # uses the cropped occupancy.
        density = _crop_fine(total_fine, lowpass, grid_shape, shape)
        del total_fine
        occ = torch.clamp(
            _crop_fine(occ, lowpass, grid_shape, shape), 0.0, 1.0
        )
        if atom_occ is not None:
            atom_occ = torch.clamp(
                _crop_fine(atom_occ, lowpass, grid_shape, shape), 0.0, 1.0
            )
        if bands:
            # The masks of the returned tile are the fine fields sampled
            # at every ``s``-th voxel; the code grids were seeded at
            # ``shape``.
            band_fill = _strided(band_fill, ss).contiguous()
            band_mask = _strided(band_mask, ss).contiguous()
        if band_footprint is not None:
            band_footprint = _strided(band_footprint, ss).contiguous()
    del smoothed_vdw, total_occ

    if params.ice_density_g_cm3 > 0 and params.ice_texture_amplitude > 0:
        tex = solvent.texture(
            shape,
            origin_voxels,
            params.v_size,
            params.ice_texture_length_A,
            params.seed,
            params.tomo_index,
            device,
            k2,
            norm_shape=norm_shape,
        )
        density = density + (
            params.ice_texture_amplitude * ice_lvl * (1.0 - occ) * tex
        )

    return RenderedTile(
        density=density,
        occupancy=occ,
        ice_level=ice_lvl,
        unit="e/A3" if use_z else params.unit,
        label_keys=key_grid,
        atom_occupancy=atom_occ,
        band_fill=band_fill,
        band_mask=band_mask,
        claim_keys=claim_keys,
        claim_occupancy=claim_occ,
        band_keys=band_keys,
        band_footprint=band_footprint,
        key_table=key_table,
    )
