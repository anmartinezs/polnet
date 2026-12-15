# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [2.0.0] - 2026-12-15

PolNet 2.0 builds the sample from atomic models, lipid membranes included, and renders it in a separate stage. It breaks compatibility with 1.x: the first section lists what a 1.x user must change.

### Breaking changes: migrating from 1.x

- **Running PolNet** — `polnet <config.yaml>` is `polnet run <config.yaml>`. *Change:* add the subcommand `run` (or `simulate`, then `render`).
- **Configuration file** — a non-empty top-level `tem:` section stops `simulate` and `run` with an error (`render` ignores it). *Change:* write a `render:` section with `v_size`, `outputs` and, for a tilt series, the `.tem` file in `render.tem`.
- **`docs/default_settings.pdf`** — the 1.x content is removed; the file now lists the 2.0 configuration keys, generated from the code, as `docs/user_guide/config_keys.md` does. *Change:* look up a key there, with its default and whether it is required.
- **Example configurations and model folders** — `config/curvatubes.yaml` is `config/tubular_membrane_network.yaml`, and the per-voxel-size folders `data/in_10A/`, `data/in_5A/` and `data/in_8A/` are `data/in_pns/` and `data/in_pms/`, with one file per protein for every voxel size. *Change:* update the paths in `sample.pns` and `sample.pms`.
- **Protein templates** — `MMER_SVOL` in a `.pns` or `.pms` file is an error: proteins are atomic models, not density maps. *Change:* name a code of `data/templates/registry.yaml` in `MMER_ID`. For your own protein, add its atomic model (mmCIF) to `data/templates/cif/` and register it (local frame; a `membrane` block for a membrane protein).
- **Membrane files** — `MB_DEN_CF_RG` and `MB_LAYER_S_RG` stop the run with an error that names the key. *Change:* remove both keys and add `MB_LIPID_ENSEMBLE`, which every `.mbs` file needs. See the examples in `data/in_mbs/`. `MB_OCC_RG` and `MB_OVER_TOL` do not set the amount of membrane any more: each `.mbs` file listed under `sample.membranes` gives one membrane, and its shape keys set the size (see "Membranes" below and "Membrane shape keys" in `docs/user_guide/configuration.md`).
- **Membrane-protein files** — on a lipid membrane `MMER_CENTER` is an error and `MB_Z_HEIGHT` is ignored with a warning. *Change:* position the protein with `PMER_DEPTH_A` and orient it with `PMER_SIDE` (`outer` or `inner`, the side the template's +z faces).
- **Microtubule files** — `MT_RAD` and `MT_NUNITS` stop the run with an error that names them. *Change:* give the number of protofilaments in `MT_N_PF`; the radius follows from `MT_MON_WIDTH` and `MT_N_PF`. The file also needs `MT_DIMER_CODE`, `MT_MMER_ISO`, `MT_MON_LEN` and `MT_N_DIMERS`. Start from `data/in_flms/mt.flms`.
- **Actin files** — `HX_MMER_RAD`, `HX_PMER_L`, `HX_HP_LEN`, `HX_MZ_LEN_F` and `HX_OVER_TOL` stop the run with an error that names them. *Change:* name the subunit in `ACT_MONOMER_CODE` (with `ACT_MMER_ISO`) and the Arp2/3 complex in `ACT_ARP_CODE` (with `ACT_ARP_MMER_ISO`), give the twist in `ACT_TWIST_DEG` and the overlap tolerances in `ACT_OVER_TOL_INTER` and `ACT_OVER_TOL_VOI`. `A_BPROP` above 1 is an error. Start from `data/in_flms/actin.flms`.
- **Overlap tolerance** — `PMER_OVER_TOL` is a fraction between 0 and 1, and a value above 1 is an error (in 1.x such a value disables the overlap check). *Change:* write a percentage as a fraction.
- **`.tem` files** — a 1.x file fails because of missing keys (`NOISE_MODE`, `VOLTAGE_KV`, `CS_MM`, `DEFOCUS_A`, `AMPLITUDE_CONTRAST`, `CTF_B_FACTOR_A2`, plus dose and detector keys in `physics` mode); unknown keys are errors too. *Change:* start from `data/in_tem/default.tem`.
- **Output files** — volumes are written by `render` and named by voxel size: `tomo_NNN_den.mrc`, `tomo_NNN_lbl.mrc`, `tomo_NNN_mics_snr<X>.mrc` and `tomo_NNN_rec_snr<X>.mrc` are `tomo_NNN_den_10A.mrc`, `tomo_NNN_lbl_10A.mrc`, `tomo_NNN_mics_10A.mrc` and `tomo_NNN_rec_10A.mrc`. *Change:* list the volumes you need in `render.outputs`; `mics` and `rec` need `density` with them.
- **Ground truth** — the Parquet motif table replaces `labels_table.csv`: its label registry, in the Parquet schema metadata (key `polnet.label_registry`), maps each label to its model. *Change:* read `tomo_NNN_motifs.parquet`, or run with `--export-csv` to get `tomo_NNN_motif_list.csv`.
- **Curvatubes without a GPU** — a curvatubes membrane on a machine without CUDA stops the run with `MbUnavailableError` (1.x logs an error and writes the tomogram without the membrane). *Change:* run on a machine with a CUDA GPU, or choose another `MB_TYPE`.
- **Docker** — the image `polnet_docker` is two images, `polnet:cpu` and `polnet:gpu`; the working directory of the container is `/work` (`/app` in 1.x) and a container without arguments prints the help. *Change:* build with `docker/create_docker.sh cpu` or `gpu`, mount the output directory at `/work/results`, and give the `polnet` subcommand. See "Docker" below.
- **Python API** — the names under "Python API: removed or renamed" are gone or take other arguments. *Change:* render through `polnet render` in place of `SynthTomo.simulate_tem`, and pass the arguments of `NetHelixFiberB` by keyword.
- **Results and run time** — the same config and seed do not reproduce 1.x tomograms: membranes are atomistic and packed by default (slower, above all without a GPU) and densities are in volts.
- **Dependencies** — new: `pyarrow`, `gemmi` and the optional `polnet[gpu]` (`warp-lang>=1.18,<2`). IMOD is needed only for the `rec` output. The `gui` extra does not exist. *Change:* install again with `pip install .`, or `pip install ".[gpu]"` for the GPU backend.

### Simulation and rendering

- **Two decoupled stages** — `polnet simulate` builds the sample once and saves it as a scene; `polnet render` turns a saved scene into volumes, tilt series and reconstructions at the sampling set in `render.v_size`, as many times as needed; `polnet run` chains both.
- **Recommended sampling** — 5–10 A per voxel. Other values are accepted, but the simulated microscope physics is not reliable outside this range.
- **Density in volts** — densities are the electrostatic potential in volts, computed from the atoms of each template; templates are atomic models listed in `data/templates/registry.yaml`, and `render.supersample` reduces aliasing.
- **Reproducibility on one machine** — with the same seed and backend (CPU or GPU), `simulate` reproduces the scene exactly; CPU and GPU scenes differ. Two `render` runs of the same scene give identical volumes on the GPU, and on the CPU with one thread (`OMP_NUM_THREADS=1`); on the CPU with several threads they differ at the level of floating-point rounding. Two `.mrc` files never compare equal as files, because the header label carries the time of writing: compare the data.
- **Reproducibility across machines** — measured on one scene at 10 A with its tilt series and reconstruction. With the tested versions, the CPU with one thread gives identical results on two machines, one of them inside the CPU Docker image, and one RTX 5090 gives the same results as with torch 2.15.0 and warp-lang 1.20.0. The comparisons between GPUs were made with those two newer versions on both machines: two GPUs of the same model (RTX 4090) give identical results, and so does a render at 2.5 A on two GPUs against one; between an RTX 4090 and an RTX 5090 the labels and instances are identical, while 36 % of the density voxels differ by up to 0.1 % of the maximum, 0.45 % of the micrograph pixels by up to 19 % and 23 % of the reconstruction voxels by up to 12 %. Two GPU models were not compared with the tested versions.

### Membranes

- **Atomistic lipid membranes** — every membrane is a POPC bilayer whose lipids are placed on the surface from a static ensemble of 200 CHARMM36 conformers (Zenodo `10.5281/zenodo.1198158`, CC BY 4.0) (Gallego Nicolás J. D. et al., in prep.).
- **Lipid packing** — lipids are packed by default to reduce steric overlaps; `MB_LIPID_PACKING = off` places them without packing, as a comparison mode.
- **One membrane per `.mbs` file** — the sample stage draws one membrane from each file listed under `sample.membranes`. A draw whose surface does not cross the volume, such as a sphere drawn larger than the volume, is rejected and drawn again; after ten rejected draws the run stops with an error that names the file and the key to set (`MB_MAX_RAD` for a sphere). `MB_OCC_RG` and `MB_OVER_TOL` are read but have no effect, and a value other than the default gives a warning. In Python, `SyntheticSample.add_set_lipid_membranes` takes the file that the error names in its optional argument `mbs_path`.

### Filaments

- **Microtubules** — `mt` builds a lattice of atomic tubulin dimers with configurable protofilaments (11 to 16, with the start number and the supertwist derived from the count), curl, bend, disorder and ragged ends.
- **Actin** — atomic subunits on worm-like-chain centrelines with Arp2/3 branches; `ACT_PATHS_FILE` places filaments along paths imported from a `.vtp` file.
- **Microtubule decorations and defects** — `MT_DECORATIONS` places proteins on the outer surface, `MT_LUMEN` adds particles in the lumen, and `MT_HOLE_RATE` and `MT_HOLE_SIZE` open holes in the lattice.

### Proteins

- **Atomic templates** — `.pns` and `.pms` files name a registry code in `MMER_ID`; one file serves every voxel size.
- **Four more protein templates, 212 to 364 kDa** — the registry gains `pdb_1dgf` (catalase), `pdb_7jws` (aldehyde dehydrogenase 1A1), `pdb_5uqc` (CRMP2) and `pdb_1ohh` (F1-ATPase with IF1). The mass is that of the biological assembly, from the structure weight RCSB gives, ligands included. They are the particles of the microtubule lumen: `data/in_flms/mt.flms` and `data/in_flms/mt_short.flms` name them in the `codes` of `MT_LUMEN`. At 11 protofilaments fewer of them fit (see the note on luminal particles in `docs/user_guide/configuration.md`).
- **Membrane proteins in lipid membranes** — `.pms` proteins are placed by the membrane's distance field (`PMER_SIDE`, `PMER_DEPTH_A`) and remove the lipids they displace (`PMER_CLASH_A`); labels inside the membrane follow the protein. A membrane that crosses the volume only inside the `sample.voi_offset` border keeps its lipids and gets no membrane proteins, with a warning that names it.

### Solvent

- **Continuum ice** — the render fills the space outside the atoms with ice at `ice_density_g_cm3` (`0` disables it), optionally textured (`ice_texture_amplitude`).
- **Solvent in membranes** — with `band_occupancy: core` (default) water stays between the head groups and out of the hydrophobic core; gaps left by displaced lipids take ice, and `band_core_fill` fills core voids with hydrocarbon.

### TEM simulation

- **Acquisition model `polnet.tem`** — tilt series simulated with Fourier-slice projection, CTF, dose damage, ice attenuation, detector DQE and MTF, electron counting and misalignment. `NOISE_MODE` selects this physical model (`"physics"`, as in `default.tem`) or an SNR-driven one (`"gaussian"`).
- **Limits of the contrast model** — contrast is linear in the projected potential (weak-phase approximation); pixels where it falls below −1 (thick, dense features seen edge-on) are clipped to zero, and every affected view is reported in the log.
- **Tilt geometry** — `TILT_SCHEME` (`dose_symmetric`, `unidirectional`, `bidirectional`), single-view series, `TILT_OFFSET_DEG` and `TILT_ANGLE_JITTER_DEG`.
- **Dose and ice options** — `EXPOSURE_FILTER` (dose weighting), an ice-thickness wedge and ripple (`THICKNESS_*`) and `PHASE_CONTRAST_SCALE`.
- **Reconstruction options** — `RECON_RADIAL` sets the radial filter of the back-projection, `RECON_SIRT_ITERS` gives a SIRT-like reconstruction and `RECON_CTF_FLIP` applies phase flipping (IMOD `ctfphaseflip`) before reconstructing.

### Output formats

- **Scene files** — `simulate` writes `tomo_NNN_motifs.parquet` (one row per placed rigid body, lipids included; schema 3.2), `tomo_NNN_sidecar.json`, a distance-field file per membrane (`tomo_NNN_band_<entity>.mrc`) and the `.vtp` meshes.
- **Render files** — `render` writes the `render.outputs` asked for (`density`, `labels`, `instances`, `mics`, `rec`), named by voxel size (`tomo_NNN_den_10A.mrc`), and a parameter record `tomo_NNN_render_10A.json`.
- **Label volumes** — a voxel is labelled when the occupancy of its object reaches `render.label_occupancy` (default 0.5; `--label-occupancy` on the command line).

### Scale and performance

- **GPU acceleration** — lipid packing and the membrane distance field run on a GPU through Warp (`polnet[gpu]`); `MB_LIPID_PACKING_BACKEND = auto` (default) uses the GPU if Warp and CUDA are available, the CPU otherwise.
- **Packing on the CPU** — without a GPU, membranes above a configurable number of lipids (`MB_LIPID_PACKING_MAX_LIPIDS`) are left unpacked with a warning, because CPU packing is slow; the default is a run-time trade-off documented in `configuration.md`.
- **Tiling for large tomograms** — membranes too large for the GPU are packed block by block (`MB_LIPID_TILING`), `CT_UPSCALE` extends curvatubes to large volumes and the render works in tiles (`render.tile_budget_gb`).
- **Several GPUs** — `render.device` takes a list of CUDA devices (`cuda:0,cuda:1`), and `auto` uses every visible one; the volumes are identical to those of one GPU. In a 32-tile render at 2.5 A, two GPUs are 1.14 times faster than one.

### Docker

- **Two images from one Dockerfile** — `docker/create_docker.sh cpu` builds `polnet:cpu` (CPU-only PyTorch) and `docker/create_docker.sh gpu` builds `polnet:gpu` (CUDA PyTorch and Warp), both on `python:3.12-slim-bookworm` with IMOD 5.1.13. No prebuilt image is published.
- **Layout of the container** — the working directory is `/work`, with the example configs and data in `/work/config` and `/work/data`; outputs go to the volume `/work/results`, and the template cache and Warp's kernel cache to the volume `/cache`. The entrypoint is the `polnet` command and the container runs as a non-root user.
- **GPU flag** — a GPU container needs `--gpus all` with the NVIDIA Container Toolkit. When Docker is the snap package it needs `--runtime=nvidia --gpus all`, and the toolkit must not be installed next to the snap; `run_docker.sh --gpus --runtime nvidia`, or `POLNET_DOCKER_RUNTIME=nvidia`, does this.
- **Pinned versions** — every Python package of an image is pinned by `docker/constraints-cpu.txt` or `docker/constraints-gpu.txt`, at the versions under "Tested versions", and the IMOD installer by version and SHA-256; `docker/update_constraints.sh` regenerates a constraints file.
- **Helper scripts** — `run_docker.sh` takes `--cache`, `--runtime` and `--cmd` (`simulate`, `render` or `run`) besides the 1.x flags, and `docker/smoke_test.sh cpu` or `gpu` checks an image.

### Command line

- **Subcommands** — `polnet simulate`, `render` and `run`, with render overrides (`--v-size`, `--outputs`, `--device`); `polnet -h` lists every argument and a malformed command line exits with status 2.
- **Render checked first** — `polnet run` checks the `render` section, the render device, the `.tem` file and IMOD before the sample stage: a render that cannot start stops the run at once, not when the sample is built.
- **Unknown keys** — a key that PolNet does not know in `folders:`, `global:` or `sample:`, or in a `.pns`, `.pms`, `.mbs` or `.flms` file, gives a warning that names the file and the key, with the likely spelling (`sed (did you mean seed?)`); the run goes on, and the warning is given once per run. Under `render:` an unknown key or a value that is not a number is an error that names the key.
- **Renders of an earlier scene** — `polnet simulate` and `polnet run` warn when the output folder holds renders of an earlier scene that the command does not write again (volumes, render records and `tem_<v>A/` folders): they are left as they are and may no longer match the new scene.

### Removed

- **Pre-computed density maps** — `data/templates/mrcs_*`, `mb_mrcs_*` and the per-voxel-size folders `data/in_10A/`, `in_5A/`, `in_8A/`.
- **1.x models** — the density-layer membranes and the filament units `MTUnit` and `FiberUnitSDimer` with the network `NetHelixFiber`. IMOD `xyzproj` and `alterheader` are not called.
- **GUI** — the `gui` extra is removed from `pyproject.toml`. PolNet 2.0 has no graphical interface, scripts or notebooks, as in 1.1.
- **`6rd4` and `5ide` in the examples** — the example configurations do not use these two membrane proteins; their templates stay in the registry (`pdb_6rd4`, `pdb_mb_5ide`).

### Python API: removed or renamed

- **Removed classes** — `MTUnit`, `FiberUnitSDimer`, `NetHelixFiber` and `polnet.tem.tem.TEM`; the placeholders `Pm` and `Pn` with `PmGen.generate`, `PnGen.generate`, `PmError` and `PnError`.
- **Removed methods** — `SynthTomo.simulate_tem`, `FlmsParamGen.gen_length`, `Monomer.bound_in_bounds`, `Network.get_gtruth`, `Network.gen_vtp_points_tomo` and `Network.count_proteins`.
- **`polnet.utils.lio.numpy_to_vti`** — removed: it stores the scalars in the wrong axis order. Use `polnet.utils.utils.numpy_to_vti`.
- **`NetHelixFiberB`** — the constructor has no `l_length`, `mz_len_f` or `unit_diam` argument and takes `arp_surf`.
- **`polnet.utils`** — the functions and constants of `polnet.utils.utils` are also names of `polnet.utils` (`polnet.utils.lin_map`).

### Fixed

- **Occupancy** — the occupancy target counts the volume each monomer encloses, not the measured volume of its open surface: the same `PMER_OCC` or `HX_PMER_OCC` does not place the same number of monomers as in 1.x.
- **Seeded curvatubes** — `global.seed` also seeds `torch`, which the `averm0` and `L2` flows draw from.
- **`SAWLC`** — it accepts its default seed position and any tuple or list as `p0`.
- **Ellipsoid membranes** — `EllipGen` raises `MbError` when a semi-axis does not exceed half the membrane thickness, so the draw is repeated, as for the sphere and the toroid.
- **`Network.insert_density_svol`** — it raises `TypeError` for an array that is not 3-D.
- **Error messages** — `lio.save_vtp`, `lio.save_vti` and `utils.gen_bounded_exp` raise their exception with a message.
- **Configuration file errors** — a YAML syntax error, an empty file or a section written as a list gives one line that names the file and, where there is one, the line (1.x ends in a Python traceback).
- **Errors that name the file** — a missing section, a `folders` section without `output`, a required key missing from a model file (`<file>: required key MMER_ISO is missing.`, where 1.x prints `'MMER_ISO'` alone) and a model file listed under the wrong key of `sample:` give an error that names the file. `output:` left empty is reported like a missing `output` (a traceback in 1.x).
- **Configuration file in its own output folder** — a command can be started from a configuration file that lies in the folder `folders.output` names, such as the copy an earlier run left there (`shutil.SameFileError` in 1.x).
- **Curvatubes in a volume with an odd side** — with `CT_SIGMA_BLUR` set (its default is 1.0) and `CT_UPSCALE` at 1, its default, an odd number of voxels on an axis of `sample.voi_shape` stops the run at the start of the membrane with an error that names `sample.voi_shape` and `CT_SIGMA_BLUR`, not inside the solver with a message about tensor sizes.
- **`PmGen`** — it accepts `mmer_center` as a tuple or a list.

### Tested versions

- **Python** — 3.10, 3.11 and 3.12. Python 3.12 is the reference environment: the whole test suite passes on it. On 3.10 and 3.11 the fast test set passed on the code of the release candidate of 10 December 2026, before the last fixes of the release, which were tested on 3.12 only (see [installation.md](docs/user_guide/installation.md#tested-versions)).
- **Packages** — on Python 3.12: torch 2.14.0 (CUDA 13.0 build), warp-lang 1.18.0, numpy 2.5.3, vtk 9.7.0 and mrcfile 1.5.4. The Docker images pin these versions.
- **IMOD** — 4.11.25 and 5.1.13.
- **Test suite** — 2460 tests: 2415 in the default set, of which a run passes 2413 and skips 2, and 45 in the slow set (`pytest -m slow`).

## [1.1.2] - 2026-07-13

### Fixed

- **Micrograph misalignment artifact** — shifted micrographs no longer zero-fill the vacated edges (`mode="nearest"` instead of `mode="constant"`), removing the black-border artifact that back-projected into reconstructed tomograms. The shift magnitude formula is also corrected to scale with `(mx - mn)` across tilt angle, apply Gaussian noise with standard deviation `mx / n_sigma_divider`, clip to a strict minimum, and displace in a uniformly random 2D direction. The `default.tem` template's `MALIGN_SG` default is updated to `6.4` to match the new `n_sigma_divider` parameter.

## [1.1.0] - 2026-02-25

### Added

- **Curvatubes membrane generator** — GPU-accelerated phase-field membrane generation via the vendored `cvtub` library (Anna Song, MIT). Registered as the `"curvatubes"` membrane type. Supports Helfrich + polynomial curvature parameterisation with conserved and non-conserved gradient flows.
- **YAML configuration system** — replaced Python-script configs with declarative YAML files (`config/all_features.yaml`, `config/curvatubes.yaml`).
- **CLI entry point** (`polnet`) — new command-line interface with `-v`/`-vv` verbosity, `--seed`, `--ntomos`, and `--log-dir` options.
- **Centralised logging** — rotating file handler + console handler via `logging_conf.py`; replaces all ad-hoc `print()` statements across the codebase.
- **Per-monomer ground-truth export** — `motif_list.csv` with type, label, code, polymer index, position (x/y/z), and orientation quaternion (q1–q4) per monomer.
- **Global labels table** — `labels_table.csv` shared across all tomograms for consistent multi-tomogram labelling.
- **Membrane factory pattern** — decorator-based `MbFactory` registry for pluggable membrane generators.
- **Sphinx API documentation** — full autodoc RST coverage for all modules with Google-style docstring support via Napoleon.
- **Vendored `cvtub` package** under `src/external/cvtub/` with MIT license preserved. Header comments in every file identify the origin and license.
- **NOTICE file** for Apache-2.0 third-party attribution compliance.
- **Docker workflow** — rewritten `create_docker.sh` and `run_docker.sh` with volume-mount support for config, data, and output directories. IMOD 4.11.25 is downloaded automatically at build time.

### Changed

- **Complete package restructure** — flat module layout replaced with hierarchical sub-packages under `src/polnet/`: `sample/membranes/`, `sample/filaments/`, `sample/pns/`, `sample/pms/`, `sample/polymers/`, `tem/`, `utils/`.
- **Membrane generators refactored** — `MbGen` abstract base class with `_build()` + `generate_set()` separation; concrete generators (sphere, ellipsoid, toroid, curvatubes) inherit shared occupancy-loop logic.
- **`Mb` data class** — standalone membrane data holder with validation, properties, and `insert_density_svol()` method.
- **`SynthTomo` lifecycle** — clean keyword-only constructor with type validation; explicit `generate_sample()` → `simulate_tem()` → `save()` pipeline.
- **`SyntheticSample`** now tracks entity IDs, label registry, motifs, and per-type structure/voxel counts.
- **Config file parsers** (`MbFile`, `FlmsFile`, `PnFile`, `PmFile`, `TEMFile`) use `ast.literal_eval` for safe value parsing.
- **Getter methods → `@property`** throughout the codebase.
- **Docker image** rebuilt on `python:3.11-bookworm` (Debian 12) with IMOD 4.11.25 (downloaded at build time). Uses entrypoint wrapper to source IMOD environment. The IMOD installer filename is preserved during download (it derives its version from its own name).

### Fixed

- All `print()` calls replaced with structured `logging` calls.
- All bare `assert` statements replaced with proper exceptions (`ValueError`, `TypeError`, `RuntimeError`, etc.).
- VTK `SetValue` `TypeError` when writing integer arrays.
- **Comprehensive GPU VRAM cleanup** in curvatubes integration — 9 leak sources identified and fixed (nn.Modules, optimizer state, global tensors, autograd graph, closure reference cycles).
- MRC files opened in read-only mode where appropriate.
- Import organisation standardised (stdlib → third-party → local).

### Not Yet Migrated

- **Legacy scripts** (`scripts/`) — the v1.0.0 Python scripts have not been updated to use the new v1.1.0 API and YAML configuration system. They will be adapted in a future release.
- **Jupyter notebooks** (`gui/`) — the interactive notebooks for dataset generation, membrane alignment, model creation, and atomic-to-density conversion still depend on the v1.0.0 flat module layout and will not work with the current package structure. Updated notebooks will be provided in a future release.

## [1.0.0] - 2025-07-29

### Added

- Initial release of Polnet, a comprehensive tool for generating synthetic cryo-electron tomograms
- Core simulation capabilities for biological structures:
  - **Membranes**: Simulation of cellular membranes with spherical, ellipsoidal, and toroidal geometries
  - **Filaments**: Simulation of cytoskeletal structures including actin filaments and microtubules with helicoidal geometry
  - **Protein Complexes**: Simulation of globular protein clusters using Self-Avoiding Walk on Lattice (SAWLC) networks
  - **Membrane Proteins**: Simulation of membrane-bound protein complexes
- **Data Generation Pipeline**:
  - Configurable tomogram dimensions and voxel sizes
  - Adjustable occupancy and density parameters
  - Support for multiple biological structures in single tomograms
- **Output Formats**:
  - Ground truth density maps (`.mrc` format)
  - Segmentation label maps (`.mrc` format)  
  - 3D polydata models (`.vtp` format) for visualization
  - Simulated micrograph tilt-series for realistic cryo-ET data
- **TEM Simulation**:
  - Configurable tilt angles and detector parameters
  - Signal-to-noise ratio controls
  - Misalignment simulation for realistic data

### Technical Details

- Python-based implementation with scientific computing stack
- Support for Docker containerization
