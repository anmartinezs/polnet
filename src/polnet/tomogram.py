"""Single-tomogram sample-stage orchestrator.

:class:`SynthTomo` builds one tomogram's synthetic sample from its
``.mbs``/``.flms``/``.pns``/``.pms`` files and writes its outputs
(VTPs, band fields, motif table, sidecar, optional text export). It
is the execution unit of :func:`polnet.pipeline.gen_tomos`.
"""

import shutil
import time
from pathlib import Path

from . import __version__
from .config_keys import (
    missing_key_names_file,
    warn_keys_without_effect,
    warn_unknown_model_keys,
)
from .logging_conf import _LOGGER as logger
from .motifs import sidecar as motif_sidecar
from .motifs import table as motif_table
from .sample import (
    FlmsFile,
    MbFile,
    PmFile,
    PnFile,
    SyntheticSample,
)
from .sample.membranes.mb_factory import reject_mesh_only_mb_schema
from .templates.registry import Registry
from .utils import lio
from .utils.utils import git_sha


class SynthTomo:
    """The sample stage of one synthetic tomogram.

    :meth:`generate_sample` builds the sample and :meth:`save` writes its
    outputs (VTPs, band fields, motif Parquet table, sidecar JSON and,
    optionally, the text export). The class seeds no global generator
    itself. All arguments are keyword-only.

    Args:
        index (int): Tomogram index (1-based in
            :func:`~polnet.pipeline.gen_tomos`), written zero-padded to
            three digits in the output file names and mixed into the seed
            of each lipid placement.
        mbs_file_list (list[str]): The membrane ``.mbs`` files, relative
            to ``data_path``.
        flms_file_list (list[str]): The filament ``.flms`` files, relative
            to ``data_path``.
        pns_file_list (list[str]): The cytosolic protein ``.pns`` files,
            relative to ``data_path``.
        pms_file_list (list[str]): The membrane protein ``.pms`` files,
            relative to ``data_path``.
        data_path (Path): The input data directory.
        tomo_dir (Path): This tomogram's output directory; :meth:`save`
            creates it.
        shape (list[int]): VOI shape ``[X, Y, Z]`` in voxels. It must be a
            list (a tuple is refused) of three ``int``.
        v_size (float): Voxel size in A, a positive ``float`` (an ``int``
            is refused).
        offset (list[int]): Border in voxels, per axis, excluded from the
            VOI at both ends of that axis. It must be a list of length 3;
            its elements are not checked.
        registry (Registry): Loaded template registry, passed to every
            ``add_*`` call of the sample and read for the sidecar's
            ``templates`` block.
        seed (int | None): ``global.seed``, passed to the lipid placement
            and recorded in the sidecar; ``None`` in an unseeded run.
        export_csv (bool): Also write the tab-separated
            ``tomo_NNN_motif_list.csv`` text export in :meth:`save`.
        reported_keys (set | None): The ``(file, key)`` pairs of the
            unknown keys already reported in this run, shared by its
            tomograms (:func:`~polnet.pipeline.gen_tomos` gives every
            tomogram the same set), so that a key of a file is
            reported once per run and not once per tomogram. ``None``
            starts an empty set of this tomogram's own.

    Raises:
        TypeError: If ``data_path`` or ``tomo_dir`` is not a ``Path``, if
            ``shape`` is not a list of three ``int``, if ``v_size`` is not
            a ``float`` greater than zero (``NaN`` is refused), or if
            ``offset`` is not a list of length 3.
    """

    def __init__(
        self,
        *,
        index: int,
        mbs_file_list: list[str],
        flms_file_list: list[str],
        pns_file_list: list[str],
        pms_file_list: list[str],
        data_path: Path,
        tomo_dir: Path,
        shape: list[int],
        v_size: float,
        offset: list[int],
        registry: Registry,
        seed: int | None = None,
        export_csv: bool = False,
        reported_keys: set | None = None,
    ) -> None:
        if not isinstance(data_path, Path):
            raise TypeError("data_path must be a Path object")
        if not isinstance(tomo_dir, Path):
            raise TypeError("tomo_dir must be a Path object")
        if (
            not isinstance(shape, list)
            or not all(isinstance(s, int) for s in shape)
            or len(shape) != 3
        ):
            raise TypeError("shape must be a list of 3 integers.")
        if not isinstance(v_size, float) or not v_size > 0:
            raise TypeError("v_size must be a positive float")
        if not isinstance(offset, list) or len(offset) != 3:
            raise TypeError("offset must be a list of 3 integers")

        self._id: int = index
        self._mbs_files: list[str] = mbs_file_list
        self._flms_files: list[str] = flms_file_list
        self._pns_files: list[str] = pns_file_list
        self._pms_files: list[str] = pms_file_list
        self._data_path: Path = data_path
        self._tomo_dir: Path = tomo_dir
        self._shape: list[int] = shape
        self._v_size: float = v_size
        self._offset: list[int] = offset
        self._seed: int | None = seed
        self._registry: Registry = registry
        self._export_csv: bool = export_csv
        self._reported_keys: set = (
            set() if reported_keys is None else reported_keys
        )
        self._sample: SyntheticSample | None = None

    def reset(self) -> None:
        """Drop the generated sample and delete the output directory.

        ``tomo_dir`` is removed with everything in it, when it exists.
        """
        self._sample = None
        if self._tomo_dir.exists() and self._tomo_dir.is_dir():
            shutil.rmtree(self._tomo_dir)
            logger.info("Output directory %s cleared.", self._tomo_dir)

    def generate_sample(self) -> None:
        """Build the synthetic sample.

        Adds, in this order and each list in its own order, the lipid
        membranes (``.mbs``), the filament networks (``.flms``), the
        cytosolic proteins (``.pns``) and the membrane proteins
        (``.pms``), then drops the lipids the membrane proteins displace.
        Both kinds of protein are placed with ``surf_dec=0.9``,
        ``mmer_tries=20`` and ``pmer_tries=100``. What the ``add_*``
        methods of the sample raise is not caught. A key of a file that
        no stage reads is logged as a warning when the file is loaded
        (:func:`~polnet.config_keys.warn_unknown_model_keys`), unless an
        earlier tomogram of the run has reported it, and the run goes on.
        The same holds for ``MB_OCC_RG`` and ``MB_OVER_TOL`` set to a
        value other than their default in an ``.mbs`` file: they change
        nothing here (:func:`~polnet.config_keys.warn_keys_without_effect`).

        Raises:
            RuntimeError: If this object holds a sample already: an earlier
                call created one, also when it failed afterwards, and
                :meth:`reset` was not called since.
            ValueError: If a listed file does not have its loader's
                extension, if an ``.mbs`` is not an atomistic lipid
                membrane (``mb_factory.reject_mesh_only_mb_schema``), or
                if every draw of a membrane misses the VOI
                (:data:`polnet.sample.sample.MAX_MISSED_DRAWS`); the
                message names the ``.mbs`` file.
            FileNotFoundError: If a listed file does not exist.
            KeyError: If a listed file lacks a key its stage requires
                (``MMER_ISO`` in a ``.pns``, ``HX_PMER_OCC`` in a
                ``.flms``); the message names the file and the key
                (:func:`~polnet.config_keys.missing_key_names_file`).
        """

        if self._sample is not None:
            raise RuntimeError("Sample has already been generated.")

        logger.info("Generating synthetic sample.")

        tic = time.time()

        self._sample = SyntheticSample(
            shape=self._shape, v_size=self._v_size, offset=self._offset
        )

        logger.info("Adding membranes to the sample.")

        for mb_file_rpath in self._mbs_files:
            mb_file_apath = self._data_path / mb_file_rpath
            mb_file = MbFile()
            mb_params = mb_file.load(mb_file_apath)

            # Every membrane is an atomistic lipid membrane: a
            # mesh-only .mbs is refused.
            reject_mesh_only_mb_schema(mb_params)
            warn_unknown_model_keys(
                mb_file_apath, mb_params, self._reported_keys
            )
            warn_keys_without_effect(
                mb_file_apath, mb_params, self._reported_keys
            )
            with missing_key_names_file(mb_file_apath, mb_params):
                self._sample.add_set_lipid_membranes(
                    params=mb_params,
                    registry=self._registry,
                    data_path=self._data_path,
                    tomo_index=self._id,
                    seed=self._seed,
                    mbs_path=mb_file_apath,
                )

        logger.info(
            "Membranes added. Adding helicoidal networks to the sample."
        )

        for flms_file_rpath in self._flms_files:
            flms_file_apath = self._data_path / flms_file_rpath
            flms_file = FlmsFile()
            flms_params = flms_file.load(flms_file_apath)
            warn_unknown_model_keys(
                flms_file_apath, flms_params, self._reported_keys
            )

            with missing_key_names_file(flms_file_apath, flms_params):
                self._sample.add_helicoidal_network(
                    params=flms_params,
                    registry=self._registry,
                    data_path=self._data_path,
                )

        logger.info(
            "Helicoidal networks added. Adding cytosolic proteins "
            "to the sample."
        )

        for pn_file_rpath in self._pns_files:
            pn_file_apath = self._data_path / pn_file_rpath
            pn_file = PnFile()
            pn_params = pn_file.load(pn_file_apath)
            warn_unknown_model_keys(
                pn_file_apath, pn_params, self._reported_keys
            )

            with missing_key_names_file(pn_file_apath, pn_params):
                self._sample.add_set_cproteins(
                    params=pn_params,
                    registry=self._registry,
                    surf_dec=0.9,
                    mmer_tries=20,
                    pmer_tries=100,
                )

        logger.info(
            "Cytosolic proteins added. Adding membrane-bound proteins "
            "to the sample."
        )

        for pm_file_rpath in self._pms_files:
            pm_file_apath = self._data_path / pm_file_rpath
            pm_file = PmFile()
            pm_params = pm_file.load(pm_file_apath)
            warn_unknown_model_keys(
                pm_file_apath, pm_params, self._reported_keys
            )

            with missing_key_names_file(pm_file_apath, pm_params):
                self._sample.add_set_mb_proteins(
                    params=pm_params,
                    registry=self._registry,
                    surf_dec=0.9,
                    mmer_tries=20,
                    pmer_tries=100,
                )

        # One pass over every membrane protein placed above: drop the
        # lipids they displace.
        self._sample.remove_displaced_lipids(registry=self._registry)

        toc = time.time()
        logger.info("Synthetic sample generated in %.2f seconds.", toc - tic)

    def save(self) -> None:
        """Write the output files of the sample to ``tomo_dir``.

        Creates the directory when missing and writes, in this order
        (``NNN`` the tomogram index and ``EEE`` a membrane's entity id,
        both zero-padded to three digits):

        * ``tomo_NNN_poly_den.vtp``, ``tomo_NNN_poly_skel.vtp`` and
          ``tomo_NNN_mbs.vtp``, each only when the sample holds that
          polydata (a missing one of the first two is logged as a warning);
        * ``tomo_NNN_band_EEE.mrc``, the distance field of each lipid
          membrane, the first time the sample is saved;
        * ``tomo_NNN_motifs.parquet``, the motif table (see
          :func:`~polnet.motifs.table.write_parquet` for its layout);
        * ``tomo_NNN_sidecar.json``;
        * ``tomo_NNN_motif_list.csv``, the tab-separated text export, when
          ``export_csv`` was set at construction. It is written from the
          Parquet file read back, not from the in-memory motif array, so
          it holds the stored values (float32 rounding included).

        Raises:
            AttributeError: If there is no sample (:meth:`generate_sample`
                not called, or :meth:`reset` called since); the directory
                is created all the same.
        """

        output_folder = self._tomo_dir
        output_folder.mkdir(parents=True, exist_ok=True)

        if self._sample.poly_vtp is not None:
            lio.save_vtp(
                self._sample.poly_vtp,
                output_folder / f"tomo_{self._id:03d}_poly_den.vtp",
            )
        else:
            logger.warning("No poly_vtp data to save.")

        if self._sample.skel_vtp is not None:
            lio.save_vtp(
                self._sample.skel_vtp,
                output_folder / f"tomo_{self._id:03d}_poly_skel.vtp",
            )
        else:
            logger.warning("No skel_vtp data to save.")

        if self._sample.mbs_vtp is not None:
            lio.save_vtp(
                self._sample.mbs_vtp,
                output_folder / f"tomo_{self._id:03d}_mbs.vtp",
            )

        self._write_band_fields(output_folder)

        label_registry, templates = self._build_templates_and_registry()

        parquet_path = output_folder / f"tomo_{self._id:03d}_motifs.parquet"
        motif_table.write_parquet(
            parquet_path, self._sample.motifs, label_registry
        )

        sidecar_path = output_folder / f"tomo_{self._id:03d}_sidecar.json"
        motif_sidecar.write_sidecar(
            sidecar_path, self._build_sidecar(templates)
        )

        if self._export_csv:
            motifs, stored_registry = motif_table.read_parquet(parquet_path)
            csv_path = output_folder / f"tomo_{self._id:03d}_motif_list.csv"
            motif_table.write_text_export(csv_path, motifs, stored_registry)

        logger.info("Outputs saved to %s", output_folder)

    def _write_band_fields(self, output_folder: Path) -> None:
        """Write each lipid membrane's distance field as a band ``.mrc``.

        The sample stage keeps the field under the entry's private
        ``_distance`` key (``(nx, ny, nz)`` float32, VOI frame at the
        construction voxel); it is written as
        ``tomo_NNN_band_EEE.mrc`` (``lio.write_mrc``, same convention as
        every other volume), the key is dropped and the filename is
        recorded in ``geometry["field"]`` for the render and for the
        label registry entry that carries the same block. The key is
        dropped from the sample's own entry, so a second call writes no
        file for that membrane.
        """
        for entry in self._sample.membranes:
            field = entry.pop("_distance", None)
            if field is None:
                continue
            name = f"tomo_{self._id:03d}_band_{int(entry['entity']):03d}.mrc"
            lio.write_mrc(field, output_folder / name, v_size=self._v_size)
            # the same geometry dict object is shared with the label
            # registry entry (``lipid.geometry``), so both name it
            entry["geometry"]["field"] = name

    def _build_templates_and_registry(
        self,
    ) -> tuple[list[dict], dict[str, str]]:
        """Build the table's ``label_registry`` and the sidecar ``templates``.

        Every rigid entry of ``sample.label_registry`` already
        carries the ``template`` code the sample stage stamped it
        from, and every lipid entry its ``templates`` codes (one per
        conformer); this method resolves those codes against
        ``self._registry`` to build the ``templates`` block.

        Returns:
            tuple[list[dict], dict[str, str]]: ``(label_registry,
            templates)``, where ``label_registry`` holds a shallow copy of
            every entry of the sample's registry and ``templates`` maps
            each distinct template code used to its
            ``registry.entry_hash(code)``.

        Raises:
            KeyError: If an entry's template code is not in
                ``self._registry``. The code came from a loader that
                resolved it moments earlier, so this signals a bug,
                not a configuration error.
            ValueError: If an entry's ``kind`` is neither rigid nor lipid.
        """
        registry = self._registry

        label_registry = []
        templates = {}
        for entry in self._sample.label_registry:
            entry = dict(entry)
            if entry["kind"] == motif_table.KIND_RIGID:
                codes = [entry["template"]]
            elif entry["kind"] == motif_table.KIND_LIPID:
                # One conformer template per ``monomer`` value.
                codes = list(entry["templates"])
            else:
                raise ValueError(
                    f"label {entry['label']}: unknown entity kind "
                    f"{entry['kind']!r}"
                )
            for code in codes:
                if code not in registry:
                    raise KeyError(
                        f"label {entry['label']}: template {code!r} "
                        "is not in the registry"
                    )
                if code not in templates:
                    templates[code] = registry.entry_hash(code)
            label_registry.append(entry)
        return label_registry, templates

    def _build_sidecar(self, templates: dict) -> dict:
        """Build the sidecar dict.

        Args:
            templates (dict): The ``templates`` block, as returned
                by :meth:`_build_templates_and_registry`.

        Returns:
            dict: The sidecar contents: ``schema_version``, ``polnet``
            (``version`` and ``git_sha``), ``seed``, ``extent_A`` (the
            shape times the voxel size, per axis), ``templates``,
            ``membranes`` (the sample's entries, each with the ``vtp``
            filename added).
        """
        shape = self._shape
        membranes = [
            {**entry, "vtp": f"tomo_{self._id:03d}_mbs.vtp"}
            for entry in self._sample.membranes
        ]
        sidecar = {
            "schema_version": motif_table.SCHEMA_VERSION,
            "polnet": {
                "version": __version__,
                "git_sha": git_sha(Path(__file__).parent),
            },
            "seed": self._seed,
            "extent_A": [s * self._v_size for s in shape],
            "templates": templates,
            "membranes": membranes,
        }
        return sidecar

    def print_summary(self) -> None:
        """Log the summary of the sample, or an error when there is none."""
        if self._sample is None:
            logger.error("No sample generated yet.")
            return

        self._sample.print_summary()
