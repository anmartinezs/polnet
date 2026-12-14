# Development

## Environment

PolNet needs Python >= 3.10. Install it in editable mode with the
development and GPU extras:

```console
pip install -e ".[dev,gpu]"
```

| Extra | Contents |
|-------|----------|
| `dev` | black, pylint, mypy, pre-commit, pytest, pytest-cov, pytest-xdist |
| `gpu` | warp-lang (>= 1.18, < 2): the GPU backend of the lipid packing and of its distance field |
| `docs` | sphinx, sphinx-rtd-theme |
| `all` | dev + docs (not gpu) |

The core dependencies (`[project.dependencies]` of `pyproject.toml`)
are numpy, scipy, mrcfile, vtk, pandas, scikit-image, PyYAML, torch,
nibabel, pyarrow and gemmi.

Two things run on a GPU, each with a CPU route:

- **The lipid packing and its distance field** use
  [Warp](https://github.com/NVIDIA/warp) (the `gpu` extra) and a CUDA
  device. Warp is imported lazily, when a membrane's backend is
  resolved, so the package runs without the extra;
  see [Lipid backend selection](#lipid-backend-selection).
- **The render** uses torch, a core dependency. `render.device`
  (`auto` by default) takes every visible CUDA device, or the CPU when
  there is none.

IMOD's `tilt` on `PATH` is needed only for the render's `rec` output
(and `ctfphaseflip` when the `.tem` file sets `RECON_CTF_FLIP`).

## Tests

The suite is run with pytest from the repository root.
The options live in `[tool.pytest.ini_options]` of `pyproject.toml`:
the default run is the fast set on eight parallel workers
(`-m 'not slow' -n 8 --dist loadscope`), which is why the `dev` extra
(pytest-xdist) is needed.

| Command | What runs |
|---------|-----------|
| `pytest` | the fast set: everything not marked `slow`, on 8 workers |
| `pytest -m slow` | the slow set only |
| `pytest -m "slow or not slow"` | both sets |
| `pytest -n 0` | the fast set, serial (add `-m ...` as above) |
| `pytest --cov=polnet --cov-report=term-missing` | the fast set with coverage |

The suite holds 2460 tests, 2415 in the fast set and 45 in the slow
set, under `tests/unit/` and `tests/integration/`;
shared fixtures are in `tests/conftest.py`.

**What the default run leaves out.** The slow set (marker `slow`)
holds the costly cases of checks the fast set also makes (the CPU
backend's packing invariants, the determinism on a larger sphere),
the tiling's end-to-end runs, and the tests outside the lipid core
that cost 10 s or more of a parallel run. There is no CI, so the slow
set runs only when someone runs it: run `pytest -m slow` by hand
before merging a change to the packing, the tiling or the render
(`src/polnet/sample/membranes/`, `src/polnet/render/`,
`src/polnet/tem/`), or to the actin network.

**CPU and GPU.** The first line of a `pytest` run names the lipid
backend it will use
(`lipid packing: GPU backend (warp-lang and CUDA found)`),
and a `pytest` run on the CPU repeats the warning at its end.
A `polnet` run is different: it names the backend of each membrane in
`polnet.log`, and on the console with `-v`
(`Lipid packing: MB_LIPID_PACKING_BACKEND = auto resolves to the GPU backend.`),
and repeats nothing at its end.
Without the `gpu` extra, or without a CUDA device, the packing runs
on the CPU: each lipid membrane of the suite takes about a minute
instead of a second. On a machine without CUDA the fast set does
not check the packing invariants (the GPU test is skipped and
the CPU invariant is in the slow set); `pytest -m slow` covers them.

**Run times.** Measured on the final code of 2.0.0 (2026-12-11):

| Host | Fast set | Slow set |
|------|----------|----------|
| 24 threads, one RTX 5090 | 3 min 51 s | 3 min 54 s |

With the lipid packing on the CPU the fast set takes several times
longer. It was measured once, with earlier code, on a 48-thread host
on 2026-11-23: 18 min 48 s.

Nothing has to be set by hand: `tests/conftest.py` gives each parallel
worker its share of the cores (`OMP_NUM_THREADS`,
`OPENBLAS_NUM_THREADS` and `MKL_NUM_THREADS` set to cores / workers,
unless already set in the shell). More workers do not help: most of
the suite places lipids or renders on the one GPU.

**Fresh clone.** Make the first run of each set serial
(`pytest -n 0`, then `pytest -n 0 -m slow`). The template cache
(`data/templates/cache/`) is filled on first use, without atomic
writes; two workers building one entry at once may fail.

## Lipid backend selection

The backend of an atomistic lipid membrane is chosen per membrane by
keys of its `.mbs` file. There are no environment variables:
`src/polnet` reads none.

| Key | Default | Meaning |
|-----|---------|---------|
| `MB_LIPID_PACKING` | on | The lipid packing (conformer selection in context, then rigid-body relaxation). `off` is the comparison mode: one random conformer and azimuth per site, no steric check. |
| `MB_LIPID_PACKING_BACKEND` | `auto` | `auto`, `cpu` or `gpu`. `auto` is the GPU when Warp is installed, a CUDA device answers and a probe kernel runs on it; the CPU otherwise, with the reason in the log at INFO. |
| `MB_LIPID_FIELD_BACKEND` | follows the packing's backend | Backend of the membrane's distance field: `auto`, `cpu` or `gpu`. In the comparison mode the default is `cpu`. The field is the same bit for bit on both backends. |
| `MB_LIPID_PACKING_MAX_LIPIDS` | 100 000 (CPU), 3 000 000 (GPU) | A larger membrane is left unpacked; the default is that of the backend that runs. `0` lifts the cap. |
| `MB_LIPID_TILING` | `auto` | Placement by blocks (slabs with a halo). `auto` tiles a GPU-packed membrane whose estimated lipid count exceeds the packing cap; `on` always tiles and needs the GPU packing; `off` never tiles. |
| `MB_LIPID_TILE_LIPIDS` | 2 500 000 | Own lipids per block the plan aims at. |
| `MB_LIPID_TILE_HALO_A` | 60 | Halo on each side of a slab, in A. |
| `MB_LIPID_TILE_AXIS` | `auto` | Slab axis: `auto` (the grid's longest), `x`, `y` or `z`. |
| `MB_LIPID_TILE_ROUND_ITERATIONS` | 20 | Iterations a block runs before its ghosts are refreshed. |
| `MB_LIPID_TILE_ORDER` | `sequential` | Order of the blocks within a round: `sequential` or `redblack` (even blocks, then odd ones). |
| `MB_LIPID_TILE_SEAM_DITHER` | 60 | Half width in A of the seam dither of the selection by blocks; `0` turns it off. |
| `MB_LIPID_TILE_SEAM_ITERATIONS` | 0 | Iterations of the optional seam pass; `0` is no seam pass. |
| `MB_LIPID_TILE_SEAM_HALF_WIDTH_A` | 100 | Half width in A of the seam pass. |

An explicit `gpu` that cannot run falls back to the CPU with a
warning; a run never aborts for lack of a device, except
`MB_LIPID_TILING = on`, which is refused without the GPU packing.
An unknown `MB_LIPID_TILE*` key is refused with a `ValueError` that
lists the known ones, and so is an unknown `MB_LIPID_PACKING_*` key
while the packing is on; with `MB_LIPID_PACKING = off` the packing
keys are not read, and an unknown one passes without a message.

What ran is recorded in the label registry that the motif table
carries in its Parquet metadata (key `polnet.label_registry`; see
[output.md](output.md#the-motif-table)): `lipid.packing.backend_used` for the
packing and `lipid.geometry.construction.backend` for the field.

The remaining `MB_LIPID_PACKING_*` keys tune the packing itself, not
the backend. They are described, with the tiling, in
[configuration.md](configuration.md) ("Lipid packing" and "Placement
by blocks"); `data/in_mbs/vesicle_r100.mbs` is the annotated example.

## Code layout

```
polnet/                     Project root
├── src/polnet/             The package
│   ├── cli.py              Command line: simulate | render | run
│   ├── pipeline.py         gen_tomos and render_tomos, called by the CLI
│   ├── tomogram.py         SynthTomo: one tomogram's sample stage and its files
│   ├── config_keys.py      The known keys of the YAML sections and model files
│   ├── logging_conf.py     Logger setup (console + rotating file)
│   ├── sample/             Sample stage: what is placed, and where
│   │   ├── sample.py       SyntheticSample: the VOI, the motifs, the VTPs
│   │   ├── membranes/      Membranes: shape generators and the lipid engine
│   │   ├── filaments/      Microtubules (mt/), actin (actin/)
│   │   ├── polymers/       Base classes: Monomer, Polymer, Network
│   │   ├── pns/            Cytosolic proteins (.pns)
│   │   └── pms/            Membrane-bound proteins (.pms)
│   ├── motifs/             The motif table (Parquet) and the JSON sidecars
│   ├── templates/          Template registry, atom loader, cache
│   ├── render/             Render stage: motif table -> density, labels, instances
│   │   ├── engine.py       render_tomogram: tiles, devices, outputs, record
│   │   ├── config.py       RenderConfig: the render section, validated
│   │   ├── density.py      One tile: posed atoms -> one Fourier pass
│   │   ├── kernels.py      Per-element Fourier kernels
│   │   ├── labels.py       Entity and instance volumes of one tile
│   │   ├── solvent.py      Ice level, occupancy, texture field
│   │   ├── tiles.py        Tile planning and row selection
│   │   ├── writer.py       Memory-mapped MRC writer
│   │   ├── fsc.py          Fourier shell correlation between two densities
│   │   └── tem_stage.py    run_tem: hands the density to polnet.tem
│   ├── tem/                Acquisition: .tem file, projector, CTF, physics,
│   │                       detector, IMOD reconstruction
│   └── utils/              Shared helpers: affine, lio (I/O), poly, utils
├── src/external/           Vendored third-party code (see third_party.md)
│   └── cvtub/              curvatubes (MIT, Anna Song)
├── tests/                  unit/ and integration/, fixtures in conftest.py
├── config/                 Example YAML configurations
├── data/                   Input files, resolved against folders.input
│   ├── in_mbs/ in_flms/    Membrane (.mbs) and filament (.flms) files
│   ├── in_pns/ in_pms/     Cytosolic (.pns) and membrane (.pms) protein files
│   ├── in_tem/             Microscope files (.tem)
│   └── templates/          registry.yaml, cif/, pdbs/, membranes/ (the lipid
│                           conformer ensemble) and cache/ (not tracked)
├── docker/                 Dockerfile and its build and run scripts
└── docs/
    ├── user_guide/         User guides (this folder)
    ├── source/             Sphinx sources of the API reference
    └── build/              Sphinx output (not tracked)
```

Within `sample/membranes/` the modules fall into three groups:

- **Shape generators**: `mb.py` (the `Mb` holder and the `MbGen`
  base), `mb_sphere.py`, `mb_ellipsoid.py`, `mb_toroid.py`,
  `mb_curvatubes.py`, with `mb_factory.py` and `mb_file.py`
  (the `.mbs` loader).
- **The lipid engine**: `lipids.py` (the adapter between the engine
  and the sample stage), `lipid.py` (the molecule and the ensemble
  reader), `surfaces.py`, `field.py` and `field_gpu.py` (the signed
  distance field), `sampling.py` (insertion points), `placement.py`
  (posing lipids on a field), `selection.py`, `packing.py`,
  `overlap.py` and `packing_gpu.py` (the packing, CPU and GPU),
  `tiling.py` and `tiled.py` (placement by blocks). The Warp kernels
  are in `_field_warp.py` and `_packing_warp.py`.
- **Around the engine**: `displacement.py` (lipids displaced by
  membrane proteins), `protein_frame.py` (the membrane-protein frame
  on a distance field) and `scene_export.py` (the CSV scene export).

The API reference built with Sphinx has one page per module, with
every function and class; see
[Building the API documentation](#building-the-api-documentation).

## Contributing

- **Formatting**: black, line length 79 (`[tool.black]` of
  `pyproject.toml`). The `dev` extra installs a 26 release of black
  (`black>=26,<27`), because black changes its style with the first
  release of each year.
- **Linting**: pylint, line length 79, with the settings under
  `[tool.pylint.*]` of `pyproject.toml`.
- **Docstrings**: Google style, in English (`Args:`, `Returns:`,
  `Raises:`). A module docstring opens with a one-line summary and
  carries no author field: authorship is recorded, by component, in
  `AUTHORS.md` at the repository root. Sphinx reads docstrings as
  reStructuredText, so markup that is not valid there shows up as a
  warning of the documentation build.
- **Tests**: run `pytest` before proposing a change, and
  `pytest -m slow` as well for a change to the packing, the tiling or
  the render (see [Tests](#tests)). Nothing runs them automatically.

`black --check .` at the repository root passes: `src/polnet` and
`tests/` are formatted, except the paths `[tool.black]` leaves out
(its `extend-exclude`): `docs/`, `data/` and `src/external/`, and two
directories the repository does not hold, where a clone may keep local
scripts: `scripts/` and `tools/`.

black also skips what `.gitignore` lists (`.venv/`, `results/`). The
exclusions apply when black walks a directory: a file named on the
command line is formatted even if it is excluded.

black does not wrap docstrings, string literals or comments, so lines
over 79 columns remain in them; pylint reports those lines
(`line-too-long`).

The `dev` extra installs pre-commit, and the repository ships no hook
configuration for it.

## Building the API documentation

The API reference is generated with
[Sphinx](https://www.sphinx-doc.org/) from the docstrings:

```console
pip install -e ".[docs]"
cd docs
make html                                # Linux / macOS
make html SPHINXOPTS="-W --keep-going"   # the same, warnings as errors
# make.bat html                          # Windows
```

The site is written to `docs/build/html/index.html`.

The pages are not kept in the repository. `docs/source/api.rst` names
the `polnet` package and `sphinx.ext.autosummary` walks it on every
build, writing one page per module under `docs/source/api/` (not
tracked) from the template
`docs/source/_templates/autosummary/module.rst`. A new or renamed
module therefore needs no change under `docs/`. A package's page shows
its docstring and the table of its modules; a function or class that a
package re-exports is documented once, in the module that defines it.

The build needs the package installed but not the `gpu` extra:
Warp is mocked (`autodoc_mock_imports` in `docs/source/conf.py`).
`polnet.__main__`, the launcher behind `python -m polnet`, has no page
because importing it runs the command line.
