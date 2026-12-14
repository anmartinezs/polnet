"""Tomogram generation and render pipelines.

Both functions take the parsed YAML configuration and are called by
:mod:`polnet.cli`; they can also be used programmatically.

* :func:`gen_tomos` (``simulate``/``run``): builds one
  :class:`~polnet.tomogram.SynthTomo` per tomogram, generates its
  sample and writes its ``TomoNNN`` output directory.
* :func:`render_tomos` (``render``/``run``): renders the ``TomoNNN``
  directories of a :func:`gen_tomos` run per the ``render`` YAML
  section and, when micrographs or a reconstruction are requested,
  runs the TEM stage on the rendered density.
* :func:`check_render` (``run``): checks the render configuration
  before the sample stage, so that a render that cannot start stops
  the run at once.
* :func:`stale_renders` (``simulate``/``run``): lists the render files
  and TEM work directories an output directory already holds, which a
  new sample stage would leave beside a different scene.
"""

import random
import re
import time
from collections.abc import Sequence
from pathlib import Path

import numpy as np
import torch

from .logging_conf import _LOGGER as logger
from .motifs.sidecar import read_sidecar, write_sidecar
from .render import (
    RenderConfig,
    check_render_requirements,
    render_tomogram,
)
from .render.tem_stage import run_tem
from .templates.registry import Registry
from .tomogram import SynthTomo

# The files of the render stage in a TomoNNN directory: the volumes
# tomo_NNN_{den,lbl,inst,mics,rec}_<v>A.mrc and the record
# tomo_NNN_render_<v>A.json, <v> being the voxel size in %g format.
_RENDER_FILE = re.compile(
    r"tomo_\d+_(?:(?P<kind>den|lbl|inst|mics|rec)_(?P<v_mrc>.+)A\.mrc"
    r"|render_(?P<v_json>.+)A\.json)"
)

# The work directory of the TEM stage in a TomoNNN directory: tem_<v>A.
_TEM_DIR = re.compile(r"tem_(?P<v>.+)A")

# The render output (a name of render.outputs) behind each volume tag.
_OUTPUT_OF_KIND = {
    "den": "density",
    "lbl": "labels",
    "inst": "instances",
    "mics": "mics",
    "rec": "rec",
}


def stale_renders(
    out_dir: Path,
    n_tomos: int,
    keep_v_size: float | None = None,
    keep_outputs: Sequence[str] | None = None,
) -> dict[str, list[str]]:
    """List the renders in the tomogram directories a run will write.

    The sample stage writes a new scene into ``Tomo001`` to
    ``Tomo{n_tomos:03d}`` and leaves every other file there as it is.
    Volumes, render records and TEM work directories of an earlier
    scene then sit beside a scene they were not made from. This
    function finds them; the command line warns about them before the
    sample stage.

    ``polnet run`` renders the new scene itself, so what that render
    writes again is not listed: at its voxel size, the volumes of the
    outputs it renders, the render record and, when it renders ``mics``
    or ``rec``, the TEM work directory. Everything else is listed: the
    renders at another voxel size, and at its own size the volumes of
    outputs it does not render (an old ``lbl`` when only ``density`` is
    rendered now) and a TEM work directory it does not use.

    Args:
        out_dir (Path): The output directory (``folders.output``).
        n_tomos (int): The number of tomograms the run writes.
        keep_v_size (float | None): The voxel size in A at which the
            run renders the new scene (``polnet run``); ``None`` lists
            the renders of every voxel size (``polnet simulate``).
        keep_outputs (Sequence[str] | None): With ``keep_v_size``, the
            outputs the run renders (``render.outputs``, names of
            :data:`polnet.render.config.OUTPUTS`); ``None`` stands for
            all five.

    Returns:
        dict[str, list[str]]: For each of those directories that exists
        and holds such renders, its name and their sorted names: the
        files ``tomo_NNN_{den,lbl,inst,mics,rec}_<v>A.mrc`` and
        ``tomo_NNN_render_<v>A.json``, and the directories ``tem_<v>A``
        written with a trailing ``/``; in directory order. Empty when
        there is none, when ``out_dir`` does not exist or when
        ``n_tomos`` is not an int.
    """
    found: dict[str, list[str]] = {}
    if not isinstance(n_tomos, int) or not out_dir.is_dir():
        return found
    keep_tag = None if keep_v_size is None else f"{keep_v_size:g}"
    kept = set(
        _OUTPUT_OF_KIND.values() if keep_outputs is None else keep_outputs
    )
    keeps_tem = "mics" in kept or "rec" in kept
    for tomo_dir in sorted(out_dir.iterdir()):
        index = tomo_dir.name[len("Tomo") :]
        if (
            not tomo_dir.name.startswith("Tomo")
            or not index.isdecimal()
            or tomo_dir.name != f"Tomo{int(index):03d}"
            or not 1 <= int(index) <= n_tomos
            or not tomo_dir.is_dir()
        ):
            continue
        names = []
        for path in tomo_dir.iterdir():
            if path.is_dir():
                match = _TEM_DIR.fullmatch(path.name)
                if match is not None and not (
                    match["v"] == keep_tag and keeps_tem
                ):
                    names.append(path.name + "/")
                continue
            match = _RENDER_FILE.fullmatch(path.name)
            if match is None or not path.is_file():
                continue
            if (match["v_mrc"] or match["v_json"]) != keep_tag:
                names.append(path.name)
            elif (
                match["kind"] is not None
                and _OUTPUT_OF_KIND[match["kind"]] not in kept
            ):
                names.append(path.name)
        if names:
            found[tomo_dir.name] = sorted(names)
    return found


def _seed_rngs(seed: int | None) -> None:
    """Seed the global generators of ``random``, ``np.random`` and ``torch``.

    With an int, ``random.seed`` and ``np.random.seed`` take it (NumPy
    refuses one outside ``[0, 2**32 - 1]``) and ``torch.manual_seed`` seeds
    torch's default CPU generator with it. The CUDA generators get the same
    seed: ``torch.manual_seed`` passes it on to them itself (torch 2.14),
    and ``torch.cuda.manual_seed_all``, which seeds the default generator
    of every CUDA device, is called as well when CUDA is available.

    With ``None``, ``random`` and ``np.random`` are reseeded from the
    system's entropy and ``torch.seed()`` gives torch's default generator a
    fresh non-deterministic seed, which torch 2.14 also passes on to the
    CUDA generators. A run without a seed is therefore not reproducible,
    also after a seeded run in the same process.

    Only these global generators are seeded, and no determinism flag of
    torch is set: the seed fixes what they draw, not the arithmetic of a
    GPU stage. The torch CPU generator is the one the ``curvatubes`` flows
    other than ``cons`` draw their initial phase field from
    (``torch.rand``). Generators built with ``np.random.default_rng`` (the
    lipid placement, the TEM stage) take their own seed.
    """
    random.seed(seed)
    np.random.seed(seed)
    if seed is None:
        torch.seed()
        return
    torch.manual_seed(seed)
    if torch.cuda.is_available():
        torch.cuda.manual_seed_all(seed)


def gen_tomos(config: dict, export_csv: bool = False) -> None:
    """Generate and save the sample of every tomogram of a configuration.

    The global generators are seeded once with ``global.seed``
    (:func:`_seed_rngs`). Then, for ``i`` from 1 to ``global.ntomos``, a
    :class:`~polnet.tomogram.SynthTomo` is built, its sample generated and
    its outputs saved to ``Tomo{i:03d}`` under the output directory. The
    generators are not reseeded between tomograms, so tomogram ``i`` draws
    from them after tomograms ``1..i-1`` have. Nothing is caught: an error
    of the sample stage aborts the run, and the tomograms written before it
    stay on disk. A key of a ``.pns``, ``.pms``, ``.mbs`` or ``.flms`` file
    that no stage reads is logged as a warning once per run, with the
    first tomogram that loads the file
    (:func:`~polnet.config_keys.warn_unknown_model_keys`).

    Keys read from ``config``:

    * ``folders.root``: the project root; absent, ``None`` or empty takes
      the current working directory.
    * ``folders.input``: the input data directory, relative to the root. It
      must exist and hold ``templates/registry.yaml``.
    * ``folders.output``: the output directory, relative to the root;
      created when missing.
    * ``global.ntomos`` (int): the number of tomograms.
    * ``global.seed`` (int in ``[0, 2**32 - 1]`` or ``None``, optional):
      seeds the global generators and, with the tomogram index and the
      membrane's entity id, each lipid placement. Absent or ``None``, the
      run is unseeded and not reproducible.
    * ``sample.voi_shape`` (list of three ints): the VOI shape
      ``[X, Y, Z]`` in voxels.
    * ``sample.voi_offset`` (list of three ints): the border in voxels, per
      axis, excluded from the VOI at both ends of that axis.
    * ``sample.v_size`` (float): the voxel size in A.
    * ``sample.membranes``, ``sample.filaments``, ``sample.pns`` and
      ``sample.pms`` (lists of str, optional, empty by default): the
      ``.mbs``, ``.flms``, ``.pns`` and ``.pms`` files, relative to the
      input data directory.

    Args:
        config (dict): The parsed YAML configuration.
        export_csv (bool): Also write the tab-separated
            ``tomo_NNN_motif_list.csv`` text export of every tomogram.

    Raises:
        KeyError: If the ``folders``, ``global`` or ``sample`` section is
            missing, or if ``folders.input``, ``folders.output``,
            ``global.ntomos``, ``sample.voi_shape``, ``sample.voi_offset``
            or ``sample.v_size`` is missing or ``None``.
        FileNotFoundError: If the input data directory or its
            ``templates/registry.yaml`` does not exist, or if a listed
            sample file does not.
        ValueError: If the config has a non-empty top-level ``tem`` section
            (the TEM stage is configured under ``render.tem``), if the
            registry file breaks its schema, if ``global.seed`` is an int
            outside ``[0, 2**32 - 1]``, or if a listed sample file does not
            have its loader's extension or is an ``.mbs`` that is not a
            lipid membrane.
        TypeError: With at least one tomogram, as
            :class:`~polnet.tomogram.SynthTomo` raises: if
            ``sample.voi_shape`` is not a list of three ints, if
            ``sample.v_size`` is not a positive ``float`` (the int ``10``
            is refused), or if ``sample.voi_offset`` is not a list of
            length 3.
    """

    logger.info("Starting tomogram generation pipeline.")

    logger.info("Parsing configuration and validating input paths.")

    if "folders" not in config:
        raise KeyError("Config missing 'folders' section.")
    root_dir = Path(config["folders"].get("root") or Path.cwd())

    data_rpath = config["folders"].get("input", None)
    if data_rpath is None:
        raise KeyError("Config missing 'input' path in 'folders' section.")
    data_apath = Path(root_dir / data_rpath)
    if not data_apath.exists():
        raise FileNotFoundError(f"Data path {data_apath} does not exist.")

    out_rpath = config["folders"].get("output", None)
    if out_rpath is None:
        raise KeyError("Config missing 'output' path in 'folders' section.")
    out_apath = Path(root_dir / out_rpath)
    if not out_apath.exists():
        out_apath.mkdir(parents=True, exist_ok=True)

    seed = config["global"].get("seed", None)
    n_tomos = config["global"].get("ntomos", None)
    if n_tomos is None:
        raise KeyError("Config missing 'ntomos' in 'global' section.")

    voi_shape = config["sample"].get("voi_shape", None)
    if voi_shape is None:
        raise KeyError("Config missing 'voi_shape' in 'sample' section.")

    voi_offs = config["sample"].get("voi_offset", None)
    if voi_offs is None:
        raise KeyError("Config missing 'voi_offset' in 'sample' section.")

    v_size = config["sample"].get("v_size", None)
    if v_size is None:
        raise KeyError("Config missing 'v_size' in 'sample' section.")

    membranes = config["sample"].get("membranes", [])
    filaments = config["sample"].get("filaments", [])
    proteins = config["sample"].get("pns", [])
    mb_proteins = config["sample"].get("pms", [])

    if config.get("tem"):
        raise ValueError(
            "Config has a top-level 'tem' section; the TEM stage is "
            "configured under 'render.tem'. Move the section there."
        )

    registry_path = data_apath / "templates" / "registry.yaml"
    if not registry_path.exists():
        raise FileNotFoundError(
            f"Template registry not found at {registry_path}."
        )
    registry = Registry.load(registry_path)

    logger.info("Setting random seed to %s for reproducibility.", seed)
    _seed_rngs(seed)

    logger.info(
        "Generating %d tomogram(s) with VOI shape %s, offset %s, "
        "and voxel size %s A.",
        n_tomos,
        voi_shape,
        voi_offs,
        v_size,
    )

    # The model files are loaded again for every tomogram: the unknown
    # keys reported so far are shared, so that each is reported once.
    reported_keys: set = set()

    for tomo_id in range(n_tomos):
        logger.info("Generating tomogram %d/%d.", tomo_id + 1, n_tomos)
        synth_tomo = SynthTomo(
            index=tomo_id + 1,
            mbs_file_list=membranes,
            flms_file_list=filaments,
            pns_file_list=proteins,
            pms_file_list=mb_proteins,
            data_path=data_apath,
            tomo_dir=out_apath / f"Tomo{tomo_id + 1:03d}",
            shape=voi_shape,
            v_size=v_size,
            offset=voi_offs,
            registry=registry,
            seed=seed,
            export_csv=export_csv,
            reported_keys=reported_keys,
        )

        logger.info(
            "Generating sample for tomogram %d/%d.", tomo_id + 1, n_tomos
        )
        synth_tomo.generate_sample()

        logger.info("Saving outputs for tomogram %d/%d.", tomo_id + 1, n_tomos)
        synth_tomo.save()
        synth_tomo.print_summary()

        logger.info(
            "Tomogram %d/%d generation complete.", tomo_id + 1, n_tomos
        )


def check_render(config: dict, overrides: dict) -> RenderConfig:
    """Check the render stage of a configuration without a scene.

    ``polnet run`` calls it before :func:`gen_tomos`, so that a render
    that cannot start (an unknown key of the ``render`` section, a value
    out of range, a CUDA device that is not there, a ``.tem`` file that
    is missing or not valid, IMOD not on ``PATH``) stops the run before
    the sample stage and not after it.

    The ``render`` section and ``overrides`` are merged into a validated
    :class:`~polnet.render.RenderConfig` as :func:`render_tomos` does,
    its ``tem`` path taken relative to the input data directory, and
    :func:`~polnet.render.engine.check_render_requirements` is applied
    to it. What needs the scene (the sample sidecar, the band fields,
    the number of rows for ``instances``) is still checked by the
    render stage. Nothing is written, no file of a tomogram is read and
    no random number is drawn.

    Args:
        config (dict): The parsed YAML configuration: a ``folders``
            section (``root``, ``input``) and a ``render`` section.
        overrides (dict): Keys applied on top of the ``render`` section,
            as the CLI flags give them; empty for none.

    Returns:
        RenderConfig: The merged, validated render configuration.

    Raises:
        KeyError: If ``folders``, ``folders.input`` or ``render`` is
            missing (a ``None`` path counts as missing); with ``mics``
            or ``rec`` requested, if a required ``.tem`` key is missing.
        FileNotFoundError: If the input data directory or the ``.tem``
            file does not exist; with ``rec`` requested, if an IMOD
            program it needs is not on ``PATH``.
        TypeError: If the merged ``render`` keys lack ``v_size`` or hold a
            key that :class:`~polnet.render.RenderConfig` does not have.
        ValueError: If the merged render configuration is not valid
            (:meth:`~polnet.render.RenderConfig.validate`); with ``mics``
            or ``rec`` requested, if the ``.tem`` file is not valid.
        RuntimeError: If a CUDA device the render asks for is not
            available.
    """
    if "folders" not in config:
        raise KeyError("Config missing 'folders' section.")
    root_dir = Path(config["folders"].get("root") or Path.cwd())

    data_rpath = config["folders"].get("input", None)
    if data_rpath is None:
        raise KeyError("Config missing 'input' path in 'folders' section.")
    data_apath = Path(root_dir / data_rpath)
    if not data_apath.exists():
        raise FileNotFoundError(f"Data path {data_apath} does not exist.")

    render_config = RenderConfig.from_dict(config["render"], overrides)
    if render_config.tem is not None:
        render_config.tem = str(data_apath / render_config.tem)

    check_render_requirements(render_config)
    return render_config


def render_tomos(
    config: dict, overrides: dict, tomo: int | None = None
) -> None:
    """Render the ``TomoNNN`` directories of a sample run.

    ``folders`` is read as :func:`gen_tomos` reads it, except that the
    output directory must exist. The ``render`` section and ``overrides``
    are merged into a validated :class:`~polnet.render.RenderConfig`, whose
    ``tem`` path is taken relative to the input data directory. The global
    generators are seeded with ``global.seed`` (:func:`_seed_rngs`;
    ``None`` when the section or the key is absent). Every directory under
    the output directory whose name starts with ``Tomo`` is then rendered,
    in name order, with :func:`~polnet.render.render_tomogram`; with
    ``tomo`` given, only ``Tomo{tomo:03d}``.

    When ``mics`` or ``rec`` is requested, the TEM stage
    (:func:`~polnet.render.tem_stage.run_tem`) runs afterwards on the
    rendered density of each tomogram, on the first render device and in
    the work directory ``tem_<v>A`` (``<v>`` the render voxel size in
    ``%g`` format). Its generator takes the seed recorded in the
    tomogram's sample sidecar (``0`` when that is null), not the
    ``global.seed`` of this call. Its results are added to the render
    record: ``snr``, ``noise_mode``, ``tilt_angles``, ``specimen_angles``,
    ``true_specimen_angles``, ``thickness_map``, ``exposure_filter``,
    ``tem_params``, ``tem_commands`` and, under ``output_files``, the names
    ``tomo_NNN_mics_<v>A.mrc`` and ``tomo_NNN_rec_<v>A.mrc`` of the
    requested ones.

    Args:
        config (dict): The parsed YAML configuration: a ``folders`` section
            (``root``, ``input``, ``output``), a ``render`` section and,
            optionally, ``global.seed``.
        overrides (dict): Keys applied on top of the ``render`` section, as
            the CLI flags give them (see
            :meth:`~polnet.render.RenderConfig.from_dict`); empty for none.
        tomo (int | None): Index of the only ``TomoNNN`` to render;
            ``None`` renders every tomogram directory found.

    Raises:
        KeyError: If ``folders``, ``folders.input``, ``folders.output`` or
            ``render`` is missing (a ``None`` path counts as missing).
        FileNotFoundError: If the input data directory, the output
            directory or ``templates/registry.yaml`` does not exist, if
            ``tomo`` names a directory that is not there, or if a tomogram
            directory has no sample sidecar.
        TypeError: If the merged ``render`` keys lack ``v_size`` or hold a
            key that :class:`~polnet.render.RenderConfig` does not have.
        ValueError: If the merged render configuration is not valid
            (:meth:`~polnet.render.RenderConfig.validate`), if the registry
            file breaks its schema, if ``global.seed`` is an int outside
            ``[0, 2**32 - 1]``, if a directory name starts with ``Tomo``
            and does not go on with an integer, or when
            :func:`~polnet.render.render_tomogram` refuses a sidecar.
    """
    logger.info("Starting render pipeline.")

    if "folders" not in config:
        raise KeyError("Config missing 'folders' section.")
    root_dir = Path(config["folders"].get("root") or Path.cwd())

    data_rpath = config["folders"].get("input", None)
    if data_rpath is None:
        raise KeyError("Config missing 'input' path in 'folders' section.")
    data_apath = Path(root_dir / data_rpath)
    if not data_apath.exists():
        raise FileNotFoundError(f"Data path {data_apath} does not exist.")

    out_rpath = config["folders"].get("output", None)
    if out_rpath is None:
        raise KeyError("Config missing 'output' path in 'folders' section.")
    out_apath = Path(root_dir / out_rpath)
    if not out_apath.exists():
        raise FileNotFoundError(f"Output path {out_apath} does not exist.")

    registry_path = data_apath / "templates" / "registry.yaml"
    if not registry_path.exists():
        raise FileNotFoundError(
            f"Template registry not found at {registry_path}."
        )
    registry = Registry.load(registry_path)

    render_config = RenderConfig.from_dict(config["render"], overrides)
    if render_config.tem is not None:
        render_config.tem = str(data_apath / render_config.tem)

    seed = config.get("global", {}).get("seed", None)
    logger.info("Setting random seed to %s for reproducibility.", seed)
    _seed_rngs(seed)

    if tomo is not None:
        tomo_dir = out_apath / f"Tomo{tomo:03d}"
        if not tomo_dir.is_dir():
            raise FileNotFoundError(
                f"Tomogram directory {tomo_dir} does not exist."
            )
        tomo_dirs = [tomo_dir]
    else:
        tomo_dirs = sorted(
            p
            for p in out_apath.iterdir()
            if p.is_dir() and p.name.startswith("Tomo")
        )

    want_tem = (
        "mics" in render_config.outputs or "rec" in render_config.outputs
    )
    v_tag = f"{render_config.v_size:g}"

    for tomo_dir in tomo_dirs:
        index = int(tomo_dir.name[len("Tomo") :])
        logger.info("Rendering tomogram %s.", tomo_dir.name)
        tic = time.time()

        result = render_tomogram(tomo_dir, index, render_config, registry)

        if want_tem:
            output_files = {}
            mics_path = None
            if "mics" in render_config.outputs:
                mics_path = tomo_dir / f"tomo_{index:03d}_mics_{v_tag}A.mrc"
                output_files["mics"] = mics_path.name
            rec_path = None
            if "rec" in render_config.outputs:
                rec_path = tomo_dir / f"tomo_{index:03d}_rec_{v_tag}A.mrc"
                output_files["rec"] = rec_path.name

            sample_sidecar = read_sidecar(
                tomo_dir / f"tomo_{index:03d}_sidecar.json"
            )
            seed = sample_sidecar.get("seed")
            seed = 0 if seed is None else seed

            tem_result = run_tem(
                result["density"],
                result["render"],
                Path(render_config.tem),
                render_config.v_size,
                tomo_dir / f"tem_{v_tag}A",
                seed,
                index,
                device=render_config.devices()[0],
                budget_gb=render_config.tile_budget_gb,
                mics_path=mics_path,
                rec_path=rec_path,
            )

            record = read_sidecar(result["render"])
            record["snr"] = tem_result.snr
            record["noise_mode"] = tem_result.noise_mode
            record["tilt_angles"] = tem_result.tilt_angles
            record["specimen_angles"] = tem_result.specimen_angles
            record["true_specimen_angles"] = tem_result.true_specimen_angles
            record["thickness_map"] = tem_result.thickness_map
            record["exposure_filter"] = tem_result.exposure_filter
            record["tem_params"] = {
                key: list(value) if isinstance(value, tuple) else value
                for key, value in tem_result.tem_params.items()
            }
            record["tem_commands"] = tem_result.commands
            record.setdefault("output_files", {}).update(output_files)
            write_sidecar(result["render"], record)

        toc = time.time()
        logger.info(
            "Tomogram %s rendered in %.2f seconds.", tomo_dir.name, toc - tic
        )
