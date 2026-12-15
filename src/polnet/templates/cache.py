"""Per-entry disk cache for template atom sets and footprints.

:func:`atoms` loads a template with :mod:`polnet.templates.atoms`
(a gemmi parse) and caches the result under
``<cache_root>/<entry_hash>/atoms.npz``. :func:`footprint` renders the
entry's atoms into a normalised collision-footprint box with
:mod:`polnet.render.density` and caches it under
``<cache_root>/<entry_hash>/footprint_<v_size>A_s<factor>.mrc``.
:func:`cache_root` returns a registry's default cache directory.
"""

import math
import os
from pathlib import Path

import numpy as np

from polnet.render.density import Instances, RenderParams, render_tile
from polnet.utils.lio import load_mrc, write_mrc
from polnet.utils.utils import lin_map

from . import atoms as _atoms
from .atoms import AtomSet
from .registry import Registry

# Collision-proxy Gaussian sigma factor for footprint(). Not the
# render default (0.225, ChimeraX's density map convention), which
# lives in render.density.RenderParams.
FOOTPRINT_SIGMA_FACTOR = 0.60


def cache_root(registry: Registry) -> Path:
    """Return the default cache directory of a registry.

    Args:
        registry (Registry): The loaded registry.

    Returns:
        Path: ``registry.root / "cache"``; the directory is not created.
    """
    return registry.root / "cache"


_default_cache_root = cache_root


def atoms(
    registry: Registry, code: str, cache_root: str | os.PathLike | None = None
) -> AtomSet:
    """Load a template's atoms, caching them in an ``.npz`` file.

    The file is ``<cache_root>/<entry_hash>/atoms.npz``. A hit returns
    its arrays without calling gemmi. A miss (no file, or a file
    without the ``chain`` or the ``n_h`` field) loads the entry with
    :func:`polnet.templates.atoms.load` and writes the file, replacing
    an old one.

    Args:
        registry (Registry): The loaded registry.
        code (str): Registry key of the template to load.
        cache_root (str | os.PathLike | None): Cache directory; ``None`` takes
            :func:`cache_root` of ``registry``.

    Returns:
        AtomSet: The template's atoms.

    Raises:
        KeyError: If ``code`` is not in the registry.
        FileNotFoundError: If the entry's source file is missing: its
            hash reads the file, even on a hit.
        ValueError: On a miss, as :func:`polnet.templates.atoms.load`
            raises it.
    """
    if cache_root is None:
        cache_root = _default_cache_root(registry)

    npz_path = Path(cache_root) / registry.entry_hash(code) / "atoms.npz"
    if npz_path.is_file():
        with np.load(npz_path) as data:
            if "chain" in data and "n_h" in data:
                return AtomSet(
                    xyz=data["xyz"],
                    z=data["z"],
                    vdw_volume_A3=data["vdw_volume_A3"],
                    chain=data["chain"],
                    chain_ids=tuple(str(c) for c in data["chain_ids"]),
                    n_h=data["n_h"],
                    n_atoms_without_h_rule=int(data["n_atoms_without_h_rule"]),
                )
        # An npz without the ``chain`` or ``n_h`` field is a cache
        # miss: fall through and recompute, overwriting the file
        # below.

    atom_set = _atoms.load(registry[code])
    npz_path.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(
        npz_path,
        xyz=atom_set.xyz,
        z=atom_set.z,
        vdw_volume_A3=atom_set.vdw_volume_A3,
        chain=atom_set.chain,
        chain_ids=np.asarray(atom_set.chain_ids),
        n_h=atom_set.n_h,
        n_atoms_without_h_rule=np.int64(atom_set.n_atoms_without_h_rule),
    )
    return atom_set


def footprint(
    registry: Registry,
    code: str,
    v_size: float,
    cache_root: str | os.PathLike | None = None,
) -> np.ndarray:
    """Return a template's collision footprint, cached as an MRC file.

    The file is ``<cache_root>/<entry_hash>/footprint_<v>A_s<f>.mrc``,
    ``<v>`` and ``<f>`` being ``v_size`` and ``FOOTPRINT_SIGMA_FACTOR``
    in ``g`` format (``footprint_10A_s0.6.mrc``). A hit returns the
    file's array without loading atoms or rendering.

    A miss renders the entry's atoms (:func:`atoms`) with Z weights
    under the anchor Gaussian (``weights="z"``) of
    ``sigma = FOOTPRINT_SIGMA_FACTOR * v_size``, no solvent, hydrogens
    not folded, on the CPU, into a cubic box of odd side
    ``n = 2 * ceil((bounding_radius_A + 4 * sigma) / v_size) + 3`` with
    the template's local origin on its central voxel; the result is
    min-max rescaled to ``[0, 1]`` and written to the file.

    Args:
        registry (Registry): The loaded registry.
        code (str): Registry key of the template to render.
        v_size (float): Collision voxel size in A.
        cache_root (str | os.PathLike | None): Cache directory; ``None`` takes
            :func:`cache_root` of ``registry``.

    Returns:
        np.ndarray: float32 ``(n, n, n)`` footprint. The rescaling is done
        in float32, so its extremes are 0 and 1 only up to rounding (a
        minimum of ``-1.4e-8`` was measured on a two-atom template).

    Raises:
        KeyError: If ``code`` is not in the registry.
        FileNotFoundError: If the entry's source file is missing: its
            hash reads the file, even on a hit.
        ValueError: On a miss, as :func:`atoms` raises it.
    """
    if cache_root is None:
        cache_root = _default_cache_root(registry)

    mrc_path = (
        Path(cache_root)
        / registry.entry_hash(code)
        / f"footprint_{v_size:g}A_s{FOOTPRINT_SIGMA_FACTOR:g}.mrc"
    )
    if mrc_path.is_file():
        return load_mrc(mrc_path).astype(np.float32)

    atom_set = atoms(registry, code, cache_root)
    sigma = FOOTPRINT_SIGMA_FACTOR * v_size
    n = 2 * math.ceil((atom_set.bounding_radius_A + 4 * sigma) / v_size) + 3
    c = (n - 1) // 2

    instances = [
        Instances(
            atoms=atom_set,
            positions=np.asarray([(c * v_size,) * 3], dtype=np.float32),
            quaternions=np.asarray([(1.0, 0.0, 0.0, 0.0)], dtype=np.float32),
        )
    ]
    params = RenderParams(
        v_size=v_size,
        resolution_A=v_size,
        gaussian_sigma_factor=FOOTPRINT_SIGMA_FACTOR,
        ice_density_g_cm3=0.0,
        # The footprint is a geometry proxy thresholded at a fixed iso
        # level calibrated with heavy atoms only; folding hydrogens
        # would move every footprint.
        fold_hydrogens=False,
    )
    tile = render_tile(instances, (n, n, n), params, device="cpu", weights="z")
    vol = tile.density.cpu().numpy().astype(np.float32)
    vol = lin_map(vol, lb=0, ub=1).astype(np.float32)

    mrc_path.parent.mkdir(parents=True, exist_ok=True)
    write_mrc(vol, mrc_path, v_size=v_size)
    return vol
