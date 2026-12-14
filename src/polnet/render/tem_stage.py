"""TEM stage of the render: micrographs and reconstruction.

:func:`run_tem` loads a rendered density volume and a validated
``.tem`` config, builds this run's seeded generator,
and drives :func:`polnet.tem.acquire.simulate` to produce the tilt
series (``mics``) and, when requested, its IMOD reconstruction
(``rec``). In ``physics`` mode, ``record_path`` is read with
:func:`read_physical_scalars` for the render record's ice level
and slab thickness (the volume is in volts), which are passed on to
:func:`polnet.tem.acquire.simulate` as ``physical``; in ``gaussian``
mode the record is not read.
"""

from pathlib import Path
from typing import TYPE_CHECKING

import numpy as np

from ..motifs import sidecar as motif_sidecar
from ..motifs import table as motif_table
from ..tem import acquire
from ..tem.acquire import TemResult
from ..tem.tem_file import TEMFile, validate_tem_params
from ..utils import lio

if TYPE_CHECKING:  # annotations only
    import os


def read_physical_scalars(
    record_path: "str | os.PathLike", v_size: float
) -> dict:
    """Read the physics-mode scalars out of a render record.

    Args:
        record_path (str | os.PathLike): Path to the render record JSON that
            :func:`polnet.render.engine.render_tomogram` wrote.
        v_size (float): This run's voxel size in A; checked against the
            record's own ``v_size``.

    Returns:
        dict: ``{"ice_level", "slab_thickness_A"}``, taken from the record.

    Raises:
        ValueError: If the record's ``schema_version`` is absent or is not
            :data:`polnet.motifs.table.SCHEMA_VERSION` (such a record
            must be re-rendered), or if its ``v_size`` differs from
            ``v_size`` by more than ``1e-6``.
        FileNotFoundError: If ``record_path`` does not exist.
        KeyError: If the record lacks ``v_size``, ``ice_level`` or
            ``slab_thickness_A``.
    """
    record = motif_sidecar.read_sidecar(record_path)
    version = record.get("schema_version")
    if version != motif_table.SCHEMA_VERSION:
        raise ValueError(
            f"render record schema_version {version!r} is not "
            f"{motif_table.SCHEMA_VERSION!r}; re-render: {record_path}"
        )
    if abs(record["v_size"] - v_size) > 1.0e-6:
        raise ValueError(
            f"render record v_size {record['v_size']!r} does not "
            f"match the run's v_size {v_size!r}: {record_path}"
        )
    return {
        "ice_level": record["ice_level"],
        "slab_thickness_A": record["slab_thickness_A"],
    }


def run_tem(
    density_path: "str | os.PathLike",
    record_path: "str | os.PathLike",
    tem_path: "str | os.PathLike",
    v_size: float,
    work_dir: "str | os.PathLike",
    seed: int,
    tomo_index: int,
    device: str = "cpu",
    budget_gb: float = 4.0,
    mics_path: "str | os.PathLike | None" = None,
    rec_path: "str | os.PathLike | None" = None,
) -> TemResult:
    """Run the acquisition stage on a rendered density volume.

    Loads the density and the ``.tem`` file, seeds the stage's generator
    with ``[seed, tomo_index, 0x7E4]`` and hands them to
    :func:`polnet.tem.acquire.simulate`, which does the work.

    Args:
        density_path (str | os.PathLike): Path to the rendered density MRC
            (loaded in xyz order).
        record_path (str | os.PathLike): Path to the render record JSON; read
            with :func:`read_physical_scalars` when ``NOISE_MODE`` is
            ``"physics"``, ignored in ``gaussian`` mode.
        tem_path (str | os.PathLike): Path to the ``.tem`` microscope config
            file.
        v_size (float): Voxel size in A.
        work_dir (str | os.PathLike): TEM working directory; created if
            missing.
        seed (int): The sample sidecar's seed (``0`` when absent), as
            :func:`polnet.pipeline.render_tomos` reads it.
        tomo_index (int): The tomogram's 1-based index.
        device (str): Torch device for the projector.
        budget_gb (float): Memory budget of the projector, in gigabytes.
        mics_path (str | os.PathLike | None): Destination for the tilt-series
            MRC; skipped when ``None``.
        rec_path (str | os.PathLike | None): Destination for the 3-D
            reconstruction MRC; skipped when ``None``.

    Returns:
        TemResult: The acquisition summary, including ``commands``, the
        IMOD argv lists run for ``rec``.

    Raises:
        ValueError: If ``tem_path`` does not end in ``.tem``; as
            :func:`polnet.tem.tem_file.validate_tem_params` raises for
            the file's keys; if ``seed`` or ``tomo_index`` is negative
            (numpy refuses it as seed entropy); in ``physics`` mode, as
            :func:`read_physical_scalars` raises or if the thickness map
            falls below 0.2 of the slab.
        KeyError: If a required ``.tem`` key is missing.
        FileNotFoundError: If the density or the ``.tem`` file does not
            exist; in ``physics`` mode, if the record does not; with
            ``rec_path``, if an IMOD program it needs is not on ``PATH``.
        RuntimeError: With ``rec_path``, if an IMOD program exits with a
            non-zero status.
    """
    density = lio.load_mrc(density_path)
    tem_params = validate_tem_params(TEMFile().load(Path(tem_path)))
    rng = np.random.default_rng([seed, tomo_index, 0x7E4])

    physical = None
    if tem_params["NOISE_MODE"] == "physics":
        physical = read_physical_scalars(record_path, v_size)

    return acquire.simulate(
        density,
        v_size,
        tem_params,
        rng,
        work_dir,
        mics_path,
        rec_path,
        device=device,
        budget_gb=budget_gb,
        physical=physical,
    )
