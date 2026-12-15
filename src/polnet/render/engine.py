"""Tile composition and the tomogram render engine.

:func:`render_tomogram` is the render stage's top-level entry point:
it reads one tomogram's sidecar and motif table, plans tiles, runs
one job per render device, and writes the requested
density/labels/instances volumes plus the render record.
:func:`_render_tiles` is the picklable per-device work unit: it
re-reads the table and rebuilds every
:class:`~polnet.render.density.Instances` and
:class:`~polnet.render.density.Band` itself, then renders, crops and
writes its own share of the tile plan.
"""

import dataclasses
import hashlib
import math
from pathlib import Path
from collections.abc import Sequence
from typing import TYPE_CHECKING

import mrcfile
import numpy as np
import torch

from .. import __version__
from ..motifs import sidecar as motif_sidecar
from ..motifs import table as motif_table
from ..templates import cache as template_cache
from ..templates.registry import Registry
from ..tem import recon
from ..tem.tem_file import TEMFile, validate_tem_params
from ..utils import lio
from ..utils.utils import git_sha
from . import density
from . import labels as render_labels
from . import solvent
from . import tiles
from . import writer
from .config import RenderConfig
from .density import Band, Instances

if TYPE_CHECKING:
    import os

    from ..templates.atoms import AtomSet

# Bondi maximum van der Waals radius over every element PolNet's
# templates carry (sulfur/phosphorus); a fixed module constant, not
# read from the registry.
R_VDW_MAX_A = 1.8

# MRC mode and output-filename suffix per requested output.
_MRC_MODE = {"density": 2, "labels": 6, "instances": 2}
_SUFFIX = {"density": "den", "labels": "lbl", "instances": "inst"}

# The instance volume is exact in float32 only up to this row count.
MAX_INSTANCE_ROWS = 2**24


def _sigma_max_A(config: RenderConfig) -> float:
    """``sigma_max`` for the halo formula.

    ``max(sigma_occ, sigma_density)``: the resolution anchor
    ``gaussian_sigma_factor * resolution_A`` against the Peng width (1 A)
    widened by the optional extra B-factor,
    ``1 + sqrt(b_factor_A2 / (8 pi^2))``. A lipid band is evaluated per
    voxel from its geometry and is not smoothed, so it needs no halo of
    its own.

    Args:
        config (RenderConfig): The render config.

    Returns:
        float: Sigma in A.
    """
    sigma_occ = config.gaussian_sigma_factor * config.resolution_A
    sigma_density = math.sqrt(config.b_factor_A2 / (8.0 * math.pi**2)) + 1.0
    return max(sigma_occ, sigma_density)


def _instances_for_rows(
    atom_set: "AtomSet", rows: np.ndarray, row_index: np.ndarray, entity: int
) -> Instances:
    """One :class:`Instances` from a slice of the motif table."""
    positions = np.stack([rows["x"], rows["y"], rows["z"]], axis=1).astype(
        np.float32
    )
    quaternions = np.stack(
        [rows["q1"], rows["q2"], rows["q3"], rows["q4"]], axis=1
    ).astype(np.float32)
    return Instances(
        atoms=atom_set,
        positions=positions,
        quaternions=quaternions,
        entity=int(entity),
        row_index=row_index.astype(np.int32),
    )


def _load_full_instances(
    registry: Registry,
    label_registry: list[dict],
    motifs: np.ndarray,
) -> list[tuple[Instances, float]]:
    """Whole-table :class:`Instances` of every rigid and lipid entity.

    Registry entries of another kind and entities without rows are skipped.

    Args:
        registry (Registry): The template registry.
        label_registry (list[dict]): The motif table's label registry
            (its schema metadata).
        motifs (np.ndarray): The whole motif table, :data:`MOTIF_DTYPE`,
            file order.

    Returns:
        list[tuple[Instances, float]]: ``(Instances, bounding_radius_A)``
        pairs. A rigid entity builds one pair. Every lipid entity
        contributes one pair per ``(entity, conformer)``: a lipid row's
        template is ``entry["templates"][monomer - 1]``.
    """
    result = []
    for entry in label_registry:
        kind = entry["kind"]
        if kind not in (motif_table.KIND_RIGID, motif_table.KIND_LIPID):
            continue
        label = int(entry["label"])
        mask = motifs["label"] == entry["label"]
        row_index = np.nonzero(mask)[0].astype(np.int32)
        if row_index.size == 0:
            continue
        rows = motifs[mask]

        # Lipid entity: one Instances per (entity, conformer).
        if kind == motif_table.KIND_LIPID:
            templates = entry["templates"]
            for ref in np.unique(rows["monomer"]).tolist():
                sel = rows["monomer"] == ref
                atom_set = template_cache.atoms(
                    registry, templates[int(ref) - 1]
                )
                inst = _instances_for_rows(
                    atom_set, rows[sel], row_index[sel], entry["label"]
                )
                result.append((inst, atom_set.bounding_radius_A))
            continue

        # Rigid entity: one template.
        atom_set = template_cache.atoms(registry, entry["template"])
        positions = np.stack([rows["x"], rows["y"], rows["z"]], axis=1).astype(
            np.float32
        )
        quaternions = np.stack(
            [rows["q1"], rows["q2"], rows["q3"], rows["q4"]], axis=1
        ).astype(np.float32)

        inst = Instances(
            atoms=atom_set,
            positions=positions,
            quaternions=quaternions,
            entity=label,
            row_index=row_index,
        )
        result.append((inst, atom_set.bounding_radius_A))
    return result


def _load_full_bands(
    membranes: list[dict], tomo_dir: "str | os.PathLike | None" = None
) -> list[Band]:
    """One :class:`~polnet.render.density.Band` per lipid membrane entry.

    Args:
        membranes (list[dict]): The sidecar's ``membranes`` block
            entries; only those with ``kind == "lipid"`` become bands.
        tomo_dir (str | os.PathLike | None): Tomogram output directory,
            where a band of geometry ``type = "field"`` has its distance
            field ``.mrc``; the field is loaded into :attr:`Band.field`
            as a float64 ``(nx, ny, nz)`` CPU tensor. ``None`` when the
            bands are only listed (the render record).

    Returns:
        list[Band]: One band per lipid entry.

    Raises:
        ValueError: If a loaded band ``.mrc`` does not have the
            geometry's ``shape_vox`` or ``spacing_A`` (the interpolant
            clamps indices to the grid, so a mis-sized or mis-spaced
            field would silently read the wrong voxels).
    """
    bands = []
    for entry in membranes:
        if entry.get("kind") != motif_table.KIND_LIPID:
            continue
        geometry = dict(entry["geometry"])
        field = None
        if geometry.get("type") == "field" and tomo_dir is not None:
            path = Path(tomo_dir) / geometry["field"]
            field_np = np.ascontiguousarray(
                lio.load_mrc(path), dtype=np.float64
            )
            _check_band_field(path, field_np.shape, geometry)
            field = torch.from_numpy(field_np)
        box = entry.get("label_box_A")
        if box is not None:
            lo, hi = box
            box = (
                tuple(float(v) for v in lo),
                tuple(float(v) for v in hi),
            )
        bands.append(
            Band(
                entity=int(entry["entity"]),
                d_max_A=float(entry["d_max_A"]),
                geometry=geometry,
                field=field,
                label_box_A=box,
            )
        )
    return bands


def _check_band_field(
    path: "str | os.PathLike", shape: Sequence[int], geometry: dict
) -> None:
    """Check a loaded band field against its geometry entry.

    Raises ``ValueError`` naming ``path`` if the loaded band field does
    not match the geometry's recorded ``shape_vox`` / ``spacing_A``.

    The MRC header's voxel size is compared with the geometry's
    spacing (the band ``.mrc`` is written at the construction voxel
    size); a header without a voxel size (0) is not checked.
    """
    expected = geometry.get("shape_vox")
    if expected is not None and tuple(int(n) for n in expected) != tuple(
        int(n) for n in shape
    ):
        raise ValueError(
            f"band field {path}: shape {tuple(int(n) for n in shape)} is not "
            f"the geometry's shape_vox {tuple(int(n) for n in expected)}"
        )
    spacing = geometry.get("spacing_A")
    if spacing is not None:
        header = tuple(float(v) for v in lio.read_mrc_v_size(path))
        if any(h > 0 for h in header) and not all(
            math.isclose(h, float(spacing), rel_tol=1e-4, abs_tol=1e-4)
            for h in header
        ):
            raise ValueError(
                f"band field {path}: voxel size {header} A is not the "
                f"geometry's spacing_A {float(spacing)}"
            )


def _check_devices(devices: list[str]) -> None:
    """Check that every CUDA device of ``devices`` is there.

    Raises ``RuntimeError`` if one is not: torch sees no CUDA device at
    all, or the index is not below ``torch.cuda.device_count()``.
    """
    for device in devices:
        if not device.startswith("cuda"):
            continue
        if not torch.cuda.is_available():
            raise RuntimeError(
                f"render device {device!r} was requested (key 'device' "
                "of the render section, or --device) but torch sees no "
                "CUDA device; use 'cpu', or 'auto' to take whatever is "
                "available"
            )
        count = torch.cuda.device_count()
        index = int(device.partition(":")[2] or 0)
        if index >= count:
            raise RuntimeError(
                f"render device {device!r} was requested (key 'device' "
                f"of the render section, or --device) but torch sees "
                f"{count} CUDA device(s); the valid indices are 0 to "
                f"{count - 1}"
            )


def _check_preconditions(
    config: RenderConfig,
    devices: list[str],
    membranes: list[dict],
    tomo_dir: Path,
) -> None:
    """Check what the render and the TEM stage will need later on.

    :func:`render_tomogram` calls it before it removes the render record
    and creates the volumes, so that a render that cannot finish for one
    of these reasons leaves the files of an earlier render as they were.

    Args:
        config (RenderConfig): The validated render configuration.
        devices (list[str]): :meth:`RenderConfig.devices` of ``config``.
        membranes (list[dict]): The sidecar's ``membranes`` block entries.
        tomo_dir (Path): The tomogram's output directory.

    Raises:
        RuntimeError: If a CUDA device of ``devices`` is not available.
        FileNotFoundError: If the distance field ``.mrc`` of a lipid band
            or the ``config.tem`` file is missing; with ``rec``
            requested, if an IMOD program it needs is not on ``PATH``
            (:func:`polnet.tem.recon.require_imod`).
        ValueError: If the header of a band's distance field does not
            have the shape or the spacing its sidecar entry records;
            with ``mics`` or ``rec`` requested, if the ``.tem`` file
            does not have that extension or its values are not valid
            (:func:`polnet.tem.tem_file.validate_tem_params`).
        KeyError: With ``mics`` or ``rec`` requested, if a required
            ``.tem`` key is missing.
    """
    _check_devices(devices)

    for entry in membranes:
        if entry.get("kind") != motif_table.KIND_LIPID:
            continue
        geometry = entry["geometry"]
        if geometry.get("type") == "field":
            path = tomo_dir / geometry["field"]
            if not path.is_file():
                raise FileNotFoundError(
                    f"band field {path} of membrane entity "
                    f"{entry.get('entity')!r} does not exist"
                )
            # the header only: the tile jobs load the data
            with mrcfile.open(
                str(path), permissive=True, header_only=True
            ) as mrc:
                shape = tuple(
                    int(mrc.header[axis]) for axis in ("nx", "ny", "nz")
                )
            _check_band_field(path, shape, geometry)

    if config.tem is None:
        return
    tem_path = Path(config.tem)
    if not tem_path.is_file():
        raise FileNotFoundError(
            f"the .tem file {tem_path} (key 'tem' of the render section) "
            "does not exist"
        )
    if "mics" in config.outputs or "rec" in config.outputs:
        tem_params = validate_tem_params(TEMFile().load(tem_path))
        if "rec" in config.outputs:
            recon.require_imod(tem_params["RECON_CTF_FLIP"])


def check_render_requirements(config: RenderConfig) -> None:
    """Check what a render of ``config`` needs, without a scene.

    These are the checks of :func:`render_tomogram` that read no file of
    a tomogram: the devices, the ``.tem`` file and, when it is used, its
    keys and the IMOD programs. :func:`polnet.pipeline.check_render`
    calls it before the sample stage of ``polnet run``. It writes
    nothing and draws no random number.

    Args:
        config (RenderConfig): The validated render configuration, its
            ``tem`` path already resolved.

    Raises:
        RuntimeError: If a CUDA device of ``config`` is not available.
        FileNotFoundError: If the ``config.tem`` file is missing; with
            ``rec`` requested, if an IMOD program it needs is not on
            ``PATH`` (:func:`polnet.tem.recon.require_imod`).
        ValueError: With ``mics`` or ``rec`` requested, if the ``.tem``
            file does not have that extension or its values are not
            valid (:func:`polnet.tem.tem_file.validate_tem_params`).
        KeyError: With ``mics`` or ``rec`` requested, if a required
            ``.tem`` key is missing.
    """
    _check_preconditions(config, config.devices(), [], Path("."))


def _render_tiles(job: dict) -> dict:
    """Render, crop and write one device's share of the tile plan.

    Module-level and picklable: ``job`` carries the paths of the registry,
    the sidecar and the motif table instead of their contents, so this
    function loads them and rebuilds every :class:`Instances` and
    :class:`~polnet.render.density.Band` itself, then loops over
    its own tiles.

    Args:
        job (dict): See :func:`render_tomogram` for the keys it sets.

    Returns:
        dict: ``{"device": ..., "peak_device_bytes": ...,
        "n_tiles": ...}``; the peak is
        ``torch.cuda.max_memory_allocated`` on a CUDA device and ``0`` on
        the CPU.
    """
    device = job["device"]
    config: RenderConfig = job["config"]
    v_size = config.v_size
    halo = job["halo"]
    box_shape = job["box_shape"]

    registry = Registry.load(job["registry_path"])
    sidecar = motif_sidecar.read_sidecar(job["sidecar_path"])
    motifs, label_registry = motif_table.read_parquet(job["parquet_path"])

    full_instances = _load_full_instances(registry, label_registry, motifs)
    full_bands = _load_full_bands(
        sidecar.get("membranes", []), job["tomo_dir"]
    )

    params = config.params(job["seed"], job["index"])
    outputs = job["outputs"]
    want_labels = "labels" in outputs
    want_instances = "instances" in outputs
    want_density = "density" in outputs
    keep_atoms = want_labels or want_instances
    chunk_atoms_budget = tiles.chunk_atoms(config.tile_budget_gb)

    n_tiles = 0
    for tile in job["tiles"]:
        n_tiles += 1
        origin = tuple(o - halo for o in tile.origin)
        halo_shape = tuple(s + 2 * halo for s in tile.shape)

        tile_instances = []
        for inst, radius in full_instances:
            sel = tiles.select_rows(
                inst.positions.astype(np.float64),
                np.full(inst.positions.shape[0], radius),
                tile,
                halo,
                v_size,
            )
            if not np.any(sel):
                continue
            tile_instances.append(
                Instances(
                    atoms=inst.atoms,
                    positions=inst.positions[sel],
                    quaternions=inst.quaternions[sel],
                    entity=inst.entity,
                    row_index=inst.row_index[sel],
                )
            )

        rendered = density.render_tile(
            tile_instances,
            halo_shape,
            params,
            device=device,
            origin_voxels=origin,
            norm_shape=box_shape,
            chunk_atoms=chunk_atoms_budget,
            label_keys=keep_atoms,
            bands=full_bands if full_bands else None,
        )

        crop = tuple(slice(halo, halo + s) for s in tile.shape)

        if want_density:
            tile_np = rendered.density[crop].to(torch.float32).cpu().numpy()
            writer.write_tile(outputs["density"], tile.origin, tile_np)
        # Every grid is dropped the moment nothing below reads it, so
        # the tile's peak is one phase's working set, not the sum of
        # the phases. The density, the solvent occupancy and the band
        # fill are written or spent above; the label phase reads only
        # the occupancies, the masks and the key grids.
        rendered.density = None
        rendered.occupancy = None
        rendered.band_fill = None
        rendered.band_footprint = None

        if keep_atoms:
            # Atoms are labelled at the user-tunable
            # ``label_occupancy``; a lipid band is labelled over the
            # whole band, save the voxels another entity's own
            # occupancy claims.
            mask = rendered.atom_occupancy >= config.label_occupancy
            rendered.atom_occupancy = None
            if rendered.band_mask is not None:
                mask |= rendered.band_mask
            entity_grid, instance_grid = render_labels.grow_labels(
                rendered.label_keys,
                mask,
                halo_shape,
                halo,
            )
            rendered.label_keys = None
            del mask
            if rendered.band_mask is not None:
                # A lipid membrane's label is exactly its band:
                # the vdW occupancy of its edge atoms may reach one
                # voxel past |d| = d_max, and that voxel is stripped
                # here so the label neither grows from atoms nor
                # leaves holes. Proteins are untouched.
                lipid_entities = torch.as_tensor(
                    [band.entity for band in full_bands],
                    dtype=entity_grid.dtype,
                    device=entity_grid.device,
                )
                strip = torch.isin(entity_grid, lipid_entities) & (
                    ~rendered.band_mask
                )
                entity_grid.masked_fill_(strip, 0)
                instance_grid.masked_fill_(strip, 0)
                del strip
            if rendered.claim_keys is not None:
                # Inside the band, an entity other than the membrane
                # takes a voxel where its own vdW occupancy reaches
                # ``label_occupancy`` -- the rule every entity is
                # labelled by outside the band -- grown from its atoms
                # alone, so the band seed never stands in its way; an
                # atom centre of it with less occupancy than that does
                # not outrank the membrane by ``amax``. Every other
                # band voxel takes the membrane key it would carry with
                # those entities absent. Outside the band nothing
                # changes. A tile that no atom of another entity
                # reaches has no claim grids and skips this step.
                claim_mask = rendered.claim_occupancy >= config.label_occupancy
                rendered.claim_occupancy = None
                entity_grid, instance_grid = render_labels.cede_band(
                    entity_grid,
                    instance_grid,
                    rendered.band_mask,
                    rendered.band_keys,
                    rendered.claim_keys,
                    claim_mask,
                    halo_shape,
                    halo,
                    key_table=rendered.key_table,
                )
                rendered.claim_keys = None
                rendered.band_keys = None
                rendered.key_table = None
                del claim_mask
            if want_labels:
                tile_np = entity_grid[crop].to(torch.uint16).cpu().numpy()
                writer.write_tile(outputs["labels"], tile.origin, tile_np)
            if want_instances:
                tile_np = instance_grid[crop].to(torch.float32).cpu().numpy()
                writer.write_tile(outputs["instances"], tile.origin, tile_np)
            del entity_grid, instance_grid
        # Nothing of this tile survives into the next render_tile, so
        # one tile's grids never sit under the next tile's peak.
        del rendered

    peak_bytes = (
        torch.cuda.max_memory_allocated(device)
        if device.startswith("cuda")
        else 0
    )
    return {
        "device": device,
        "peak_device_bytes": peak_bytes,
        "n_tiles": n_tiles,
    }


def render_tomogram(
    tomo_dir: "str | os.PathLike",
    index: int,
    config: RenderConfig,
    registry: Registry,
) -> dict[str, Path]:
    """Render one tomogram's density / labels / instances volumes.

    Reads ``tomo_{index:03d}_sidecar.json`` and
    ``tomo_{index:03d}_motifs.parquet`` in ``tomo_dir`` and writes, next
    to them, ``tomo_{index:03d}_{den,lbl,inst}_{v}A.mrc`` (float32, uint16
    and float32) and the render record
    ``tomo_{index:03d}_render_{v}A.json``, ``v`` being the voxel size in
    ``%g`` format. The box has ``round(extent_A / v_size)`` voxels per
    axis and is rendered by tiles, one job for each device that
    :meth:`RenderConfig.devices` lists.

    The volumes replace those of an earlier render at the same voxel
    size. Everything listed under *Raises* as checked before any output
    file is created leaves the earlier volumes and their record
    untouched. Once the checks pass, the earlier record is removed and
    the volumes are created zero-filled, so a render that stops after
    that point leaves incomplete volumes and no record.

    Args:
        tomo_dir (str | os.PathLike): The tomogram's output directory.
        index (int): Tomogram index (1-based), as in the sample stage's
            file names.
        config (RenderConfig): The render configuration; validated again
            here. Of its ``outputs`` only ``density``, ``labels`` and
            ``instances`` are rendered.
        registry (Registry): The loaded template registry.

    Returns:
        dict[str, Path]: The requested outputs among ``"density"``,
        ``"labels"`` and ``"instances"`` mapped to their MRC path, plus
        ``"render"`` mapped to the path of the render record.

    Raises:
        ValueError: Before any output file is created: if ``config`` is
            not valid (:meth:`RenderConfig.validate`), if the schema
            version of the sidecar or of the motif table is not
            :data:`~polnet.motifs.table.SCHEMA_VERSION`, if the sidecar's
            ``templates`` block is stale against the registry (an
            entry's hash differs from the registry's), if a sidecar
            ``membranes`` entry is not an atomistic lipid membrane
            (``kind != "lipid"``), or if ``instances`` is requested and
            the motif table has more than :data:`MAX_INSTANCE_ROWS` rows,
            if the distance field ``.mrc`` of a lipid band does not have
            the shape or the spacing its sidecar entry records, or, with
            ``mics`` or ``rec`` requested, if the ``config.tem`` file is
            not a valid ``.tem`` file.
        KeyError: Before any output file is created: if the sidecar's
            ``templates`` block names a code that is not in the registry
            or, with ``mics`` or ``rec`` requested, if the ``.tem`` file
            lacks a required key.
        FileNotFoundError: Before any output file is created: if the
            sidecar, the motif table, a band's distance field or the
            ``config.tem`` file is missing, or, with ``rec`` requested,
            if IMOD's ``tilt`` is not on ``PATH`` (``ctfphaseflip`` too
            when the ``.tem`` file sets ``RECON_CTF_FLIP``).
        RuntimeError: Before any output file is created: if
            ``config.device`` names a CUDA device and torch sees none,
            or not that index.
    """
    tomo_dir = Path(tomo_dir)
    config.validate()

    sidecar_path = tomo_dir / f"tomo_{index:03d}_sidecar.json"
    parquet_path = tomo_dir / f"tomo_{index:03d}_motifs.parquet"
    sidecar = motif_sidecar.read_sidecar(sidecar_path)
    version = sidecar.get("schema_version")
    if version != motif_table.SCHEMA_VERSION:
        raise ValueError(
            f"{sidecar_path}: sidecar schema {version!r} is not "
            f"{motif_table.SCHEMA_VERSION!r}; regenerate it with "
            "`polnet simulate`"
        )

    stale = [
        code
        for code, entry_hash in sidecar["templates"].items()
        if entry_hash != registry.entry_hash(code)
    ]
    if stale:
        raise ValueError(
            f"{sidecar_path}: the registry entries {stale} changed after "
            "this scene was simulated, so it cannot be rendered; "
            "re-running `polnet simulate` with the same configuration "
            "and seed regenerates the scene"
        )

    v_size = config.v_size
    extent_A = sidecar["extent_A"]
    box_shape = tuple(round(e / v_size) for e in extent_A)

    membranes = sidecar.get("membranes", [])
    for entry in membranes:
        if entry.get("kind") != motif_table.KIND_LIPID:
            raise ValueError(
                f"{sidecar_path}: membrane entity {entry.get('entity')!r} "
                f"has kind {entry.get('kind')!r}; only atomistic lipid "
                "membranes are rendered (MB_LIPID_CODE, "
                "MB_LIPID_N_CONFORMERS, MB_LIPID_ENSEMBLE, "
                "MB_LIPID_OFFSET_A, MB_LIPID_DEPTH_A, MB_LIPID_AREA_A2 in "
                "the .mbs)"
            )
    sigma_max = _sigma_max_A(config)
    reach = tiles.taper_reach(
        v_size, config.supersample, config.supersample_taper
    )
    halo = tiles.halo_voxels(
        sigma_max,
        R_VDW_MAX_A,
        config.ice_texture_length_A,
        v_size,
        texture_amplitude=config.ice_texture_amplitude,
        taper_reach_A=reach,
    )

    edge = tiles.tile_edge(config.tile_budget_gb, halo, config.supersample)
    plan = tiles.plan_tiles(box_shape, edge)
    n_tiles = len(plan)
    devices = config.devices()

    total_rows = len(motif_table.read_parquet(parquet_path)[0])
    if "instances" in config.outputs and total_rows > MAX_INSTANCE_ROWS:
        raise ValueError(
            "instances output supports at most "
            f"{MAX_INSTANCE_ROWS} rows, got {total_rows}"
        )

    _check_preconditions(config, devices, membranes, tomo_dir)

    # From here on the volumes of this voxel size are being replaced, so
    # the record of the render that wrote them goes first: until this
    # render writes its own, no record describes them.
    v_tag = f"{v_size:g}"
    render_path = tomo_dir / f"tomo_{index:03d}_render_{v_tag}A.json"
    render_path.unlink(missing_ok=True)

    output_paths = {}
    for name in ("density", "labels", "instances"):
        if name in config.outputs:
            path = tomo_dir / f"tomo_{index:03d}_{_SUFFIX[name]}_{v_tag}A.mrc"
            writer.create(path, box_shape, _MRC_MODE[name])
            output_paths[name] = path

    # The texture's base seed: the sidecar's, 0 when absent or null.
    seed = sidecar.get("seed")
    seed = 0 if seed is None else seed
    registry_path = registry.root / "registry.yaml"

    jobs = []
    for i, device in enumerate(devices):
        jobs.append(
            {
                "sidecar_path": sidecar_path,
                "parquet_path": parquet_path,
                "tomo_dir": tomo_dir,
                "registry_path": registry_path,
                "outputs": output_paths,
                "config": config,
                "index": index,
                "seed": seed,
                "device": device,
                "halo": halo,
                "box_shape": box_shape,
                "tiles": plan[i :: len(devices)],
            }
        )

    # One job per device, the tiles dealt to the devices in turn:
    # in-process for a single device, a spawned pool otherwise.
    if len(devices) == 1:
        results = [_render_tiles(jobs[0])]
    else:
        ctx = torch.multiprocessing.get_context("spawn")
        with ctx.Pool(len(devices)) as pool:
            results = pool.map(_render_tiles, jobs)
    peak_device_bytes = {r["device"]: r["peak_device_bytes"] for r in results}

    unit = "V"
    ice_lvl = solvent.ice_level(config.ice_density_g_cm3)
    slab_thickness_A = extent_A[2]
    label = (
        f"polnet render: unit={unit} ice={ice_lvl:.4g} "
        f"slab_A={slab_thickness_A:g} "
        f"h={'fold' if config.fold_hydrogens else 'none'}"
    )
    if config.supersample > 1:
        label += f" s={config.supersample} t={config.supersample_taper:g}"
    for path in output_paths.values():
        writer.finalize(path, v_size, label)

    # The render record: the config's fields plus the run's derived
    # values (unit, ice level, slab thickness, box shape, halo, tile
    # edge, atom chunk, tile count, devices, polnet version, peak
    # device memory, output file names, bands, .tem name and hash).
    render_block = dataclasses.asdict(config)
    render_block.update(
        {
            "unit": unit,
            "ice_level": ice_lvl,
            "slab_thickness_A": slab_thickness_A,
            "box_shape_voxels": list(box_shape),
            "halo_voxels": halo,
            "tile_edge": edge,
            "chunk_atoms": tiles.chunk_atoms(config.tile_budget_gb),
            "n_tiles": n_tiles,
            "devices": devices,
            "polnet": {
                "version": __version__,
                "git_sha": git_sha(Path(__file__).parent),
            },
            "snr": None,
            "peak_device_bytes": peak_device_bytes,
            "output_files": {
                name: path.name for name, path in output_paths.items()
            },
            "bands": [
                {
                    "entity": band.entity,
                    "d_max_A": band.d_max_A,
                    "geometry": band.geometry.get("type"),
                    # informative: connected pieces of the membrane's
                    # band in the box (several when the VOI cuts a
                    # space-filling membrane such as curvatubes)
                    "n_components": entry.get("n_components"),
                }
                for band, entry in zip(
                    _load_full_bands(membranes),
                    [
                        m
                        for m in membranes
                        if m.get("kind") == motif_table.KIND_LIPID
                    ],
                )
            ],
        }
    )
    if config.tem is not None:
        render_block["tem"] = Path(config.tem).name
        render_block["tem_sha256"] = hashlib.sha256(
            Path(config.tem).read_bytes()
        ).hexdigest()
    else:
        render_block["tem"] = None
        render_block["tem_sha256"] = None
    render_block = {
        "schema_version": motif_table.SCHEMA_VERSION,
        **render_block,
    }

    motif_sidecar.write_sidecar(render_path, render_block)

    result = dict(output_paths)
    result["render"] = render_path
    return result
