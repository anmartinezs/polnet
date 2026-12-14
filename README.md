# PolNet

[![made-with-python](https://img.shields.io/badge/Made%20with-Python-1f425f.svg)](https://www.python.org/)
[![License](https://img.shields.io/badge/License-Apache_2.0-blue.svg)](https://github.com/anmartinezs/polnet/blob/main/LICENSE)
[![Maintenance](https://img.shields.io/badge/Maintained%3F-yes-green.svg)](https://github.com/anmartinezs)

Python package for generating synthetic datasets of the cellular context for Cryo-Electron Tomography.

## Overview

PolNet simulates the cellular context found in cryo-electron tomograms.
The pipeline is split into two main stages:

1. **Sample simulation** (`polnet simulate`) — places membranes,
   filaments, cytosolic proteins, and membrane-bound proteins in a
   volume of interest (VOI) and writes a motif table of what was
   placed, independent of any voxel size.
2. **Rendering** (`polnet render`) — reads that motif table and
   projects it into density, label and instance volumes at a
   chosen voxel size, then optionally simulates the acquisition
   (tilt series with CTF, dose-dependent damage, Beer-Lambert
   attenuation, electron counting, misalignment) and, with IMOD,
   reconstructs the tomogram.
   IMOD is needed only for the `rec` output.

`polnet run` chains the two stages. All simulation parameters are
controlled through a single YAML configuration file.

## Quick start

PolNet needs Python >= 3.10.
[IMOD](https://bio3d.colorado.edu/imod/doc/guide.html) on `$PATH`
is needed only for the render stage's `rec` output.
The tested versions of Python, of the packages and of IMOD are in
[installation.md](docs/user_guide/installation.md#tested-versions).

```console
git clone https://github.com/anmartinezs/polnet.git
cd polnet
conda create -n polnet python=3.12 pip
conda activate polnet
pip install ".[gpu]"    # with an NVIDIA GPU; without one: pip install .
polnet run config/all_features.yaml -v
```

To check an installation in about a minute,
run `polnet run config/minimal_vesicle.yaml -v` first.
The six example configurations are listed in
[usage.md](docs/user_guide/usage.md#example-configurations).

Without conda, replace the two `conda` lines with a virtual environment:

```console
python3 -m venv .venv
source .venv/bin/activate
pip install ".[gpu]"    # with an NVIDIA GPU; without one: pip install .
```

The `gpu` extra installs [Warp](https://github.com/NVIDIA/warp),
the GPU backend of the lipid packing.
Without it the lipid packing runs on the CPU:
the example takes about 32 min instead of about 7,
and membranes over 100 000 lipids are left unpacked, so the scene differs.
The environment takes about 7 GB of disk, plus about 3 GB of pip cache.
For a machine without a GPU, see
[Without a GPU](docs/user_guide/installation.md#without-a-gpu).

The run writes one `TomoNNN` folder per tomogram under the output
directory named in the config;
see [output.md](docs/user_guide/output.md) for the file list.

### What the first example costs

Measured on a host with 24 threads and one RTX 5090;
for the second column the GPU is hidden from the run:

| | NVIDIA GPU, `gpu` extra installed | No GPU |
| --- | --- | --- |
| Time | about 7 min | about 34 min |
| Peak RAM | 4-5 GiB | about 6 GiB |
| Peak GPU memory used by PolNet | about 4 GiB | none |
| Disk written | about 450 MB | about 450 MB |

The `-v` flag prints the progress of the run.
Without it the console shows warnings only:
for this example it stays silent for the whole run on the GPU,
and for the first 4.5 min on the CPU.
In other scenes VTK can print one red `ERR|` line
when an actin network gets no Arp2/3 branch;
it does not affect the result
(see [Known issues](docs/user_guide/known_issues.md#results)).
[installation.md](docs/user_guide/installation.md#system-requirements)
has the full table and a larger scene.

### A second run

Each example configuration writes to one fixed folder,
`results/all_features` for this one.
Before running an example a second time, change `folders.output`,
or copy the configuration file and change it in the copy.
A second `simulate` into a folder that already holds a scene
leaves files of the earlier run there;
see [output.md](docs/user_guide/output.md#sample-stage-polnet-simulate).

## Documentation

User guides live in [docs/user_guide/](docs/user_guide/):

- [Installation](docs/user_guide/installation.md): requirements,
  tested versions, conda and venv installs, the `gpu` extra,
  a machine without a GPU, system requirements, verification.
- [Usage](docs/user_guide/usage.md): the `simulate`, `render` and
  `run` subcommands and their flags, and the example configurations.
- [Configuration](docs/user_guide/configuration.md): YAML sections,
  render keys, filament and membrane schemas, curvatubes
  performance notes.
- [Configuration keys](docs/user_guide/config_keys.md): every key
  of the YAML sections and the model files, whether it is required,
  its default and unit, generated from the code; also as
  [docs/default_settings.pdf](docs/default_settings.pdf).
- [Templates](docs/user_guide/templates.md): the template registry,
  local frames and cache.
- [Molecules table](docs/user_guide/molecules_table.md): the PDB
  models behind the shipped templates.
- [Output](docs/user_guide/output.md): the per-tomogram output
  files and their formats, and what makes a run reproducible.
- [Docker](docs/user_guide/docker.md): building and running the
  container image.
- [Development](docs/user_guide/development.md): environment,
  tests, lipid backend selection, code layout, contributing,
  building the API documentation.
- [Third-party code](docs/user_guide/third_party.md): vendored
  packages and adapted code, their licenses and modifications, and
  the external program IMOD.
- [Known issues](docs/user_guide/known_issues.md): what does not
  work as one would expect in this release, who is affected
  and what to do.
- [Credits and how to cite](docs/user_guide/credits.md): the article
  to cite, and the data, the programs and the methods PolNet builds on.
- [Changelog](CHANGELOG.md): what changed in 2.0.0, and what a 1.x
  user must change.

The API reference is built with Sphinx from docs/source/;
see [development.md](docs/user_guide/development.md).

## Tests

Install the dev and gpu extras:

```console
pip install -e ".[dev,gpu]"
```

- `dev` brings `pytest-xdist`, which the default options need
  (without it, `pytest` stops on their `-n 8`).
- `gpu` brings `warp-lang`, the GPU backend of the lipid packing.
  Without it, or without a CUDA device, the packing runs on the CPU,
  and the fast set takes several times longer
  (run times in [development.md](docs/user_guide/development.md#tests)).
  The membranes of `config/all_features.yaml` are larger:
  on the CPU they take 4.5, 5.3 and 18.3 min and are left unpacked,
  against 28 s, 35 s and 1 min 40 s, packed, on the GPU
  (24 threads, RTX 5090; see
  [Without a GPU](docs/user_guide/installation.md#without-a-gpu)).
  The first line of a `pytest` run names the backend it will use,
  and a `pytest` run on the CPU repeats the warning at its end.
  A `polnet` run names the backend of each membrane in `polnet.log`,
  and on the console with `-v`
  (`Lipid packing: MB_LIPID_PACKING_BACKEND = auto resolves to the GPU backend.`);
  it repeats nothing at its end.

Then:

| Command | What runs |
| --- | --- |
| `pytest` | quick: the fast set (everything not marked `slow`), on 8 parallel workers |
| `pytest -m slow` | the slow set only |
| `pytest -m "slow or not slow"` | complete: both sets |
| `pytest -n 0` | the fast set, serial (add `-m ...` as above) |

The fast set always holds the core of the lipid engine: the packing invariants (GPU backend, full
size; not on a machine without CUDA, see below), the packing's determinism whatever the threads (on
a small sphere), the GPU/CPU parity of the packing, the placement and the distance field, the lipid
membrane through the sample and the tomogram; and the render engine's integration tests
(`tests/integration/test_render_engine.py`). The slow set holds the costly cases of those checks
(the CPU backend's packing invariants, the determinism on a larger sphere), the tiling's end-to-end
runs, and the other tests outside that core that cost 10 s or more of a parallel run, whose workers
share the GPU: the supersampled render, the render's consistency across voxel sizes,
`pipeline.render_tomos` end to end, the membrane proteins at the sample level, the sample's reset
and the actin branch geometry. No test is skipped by the split: the two sets add up to the whole
suite.

**There is no CI: the slow set only runs when someone runs it.** Run `pytest -m slow` by hand
before merging a change to the packing, the tiling or the render (`src/polnet/sample/membranes/`,
`src/polnet/render/`, `src/polnet/tem/`), or to the actin network.
The run times of both sets are in
[development.md](docs/user_guide/development.md#tests).

The plain commands above are the fastest way to run each set:
nothing has to be set by hand.
numpy and torch start one thread per core in every process,
which under 8 workers is eight times the cores of the machine,
so `tests/conftest.py` gives each worker its share of the cores
(`OMP_NUM_THREADS`, `OPENBLAS_NUM_THREADS` and `MKL_NUM_THREADS`
set to cores / workers, before numpy and torch are imported).
Without that share the fast set runs several times slower.
A variable that is already set in the shell is left alone,
and a serial run (`-n 0`) keeps every core.
More workers do not help: most of the suite places lipids or renders
on the one GPU.

On a machine **without CUDA**, the fast run does **not** check the packing invariants (the GPU test is
skipped and the CPU invariant lives in `slow`). Run `pytest -m slow` to cover them.

On a fresh clone, make the first run of each set serial (`pytest -n 0`, then `pytest -n 0 -m slow`):
the template cache (`data/templates/cache/`) is filled on first use, without atomic writes;
two workers building one entry at once may fail.

The options live in `[tool.pytest.ini_options]` of `pyproject.toml`.

## Citations

If you use PolNet, please cite the original article
(also in [CITATION.cff](CITATION.cff)).
Cite the other works when you use what they describe.

Original article:

 - Martinez-Sanchez A., Lamm L., Jasnin M. & Phelippeau H. (2024)
   "Simulating the cellular context in synthetic datasets for
   cryo-electron tomography" *IEEE Transactions on Medical Imaging*
   43(11), 3742-3754.
   [10.1109/TMI.2024.3398401](https://doi.org/10.1109/TMI.2024.3398401)

Realistic membranes extension:

 - Seghiri, R., Gallego Nicolás, J. D., Brandt, R., Meroño, M. A.,
   Lefevre, P., Hajarolasvadi, N., Baum, D., Heebner, J.,
   Phelippeau, H., Doux, P., & Martinez-Sanchez, A. (2026).
   TomoSegNet: Augmented membrane segmentation for cryo-electron
   tomography by simulating the cellular context. bioRxiv.
   [10.64898/2026.01.15.699326](https://doi.org/10.64898/2026.01.15.699326)

Curvatubes article (third party code):

 - Song, A. (2021). Generation of Tubular and Membranous Shape
   Textures with Curvature Functionals.
   *Journal of Mathematical Imaging and Vision* 64(1), 17–40.
   [10.1007/s10851-021-01049-9](https://doi.org/10.1007/s10851-021-01049-9)

## Credits

PolNet contains data and code from other projects and calls one
external program, IMOD.
[Credits and how to cite](docs/user_guide/credits.md) names them,
with the reference each one asks for:
the POPC lipid ensemble (CC BY 4.0), the Protein Data Bank templates,
OPM, IMOD, Curvatubes, NVIDIA Warp, the electron scattering factors,
PeptideBuilder and tem-tomo.

- [NOTICE](NOTICE): the third-party code and data, with their licences.
- [data/templates/PROVENANCE.md](data/templates/PROVENANCE.md):
  the PDB entry, the primary citation and the changes of every
  protein and filament template.
- [data/templates/membranes/PROVENANCE.md](data/templates/membranes/PROVENANCE.md):
  the source, the licence and the changes of the lipid structures.

PolNet 2.0 was developed with the assistance of generative AI tools; see [Use of AI tools](docs/user_guide/credits.md#use-of-ai-tools).

## Help and contributing

Report problems and ask questions in the
[issues](https://github.com/anmartinezs/polnet/issues)
of github.com/anmartinezs/polnet.
Propose changes by pull request;
see [Development](docs/user_guide/development.md#contributing)
for the code style and the tests to run first.
