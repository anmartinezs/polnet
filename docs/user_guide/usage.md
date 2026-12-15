# Usage

## CLI reference

Three subcommands,
each taking a YAML config as its positional argument:

```
polnet simulate <config.yaml> [options]
polnet render <config.yaml> [options]
polnet run <config.yaml> [options]
```

`simulate` runs the sample stage only (membranes, filaments, proteins)
and writes the motif table, sidecar and VTPs.
`render` reads a prior `simulate` run's `TomoNNN` directories
and writes density, labels, instances, micrographs and/or reconstruction.
`run` is `simulate` followed by `render` for every generated tomogram.

`polnet -h` lists the arguments of all three subcommands,
`polnet <command> -h` those of one.
A command line that does not follow the form above
prints the usage line and the error to stderr and exits 2.

Shared flags,
valid on all three subcommands:

| Flag | Description |
|------|-------------|
| `<config.yaml>` | Path to the YAML configuration file (required). |
| `-v` / `-vv` | Increase console verbosity: `-v` for INFO, `-vv` for DEBUG. Default is WARNING. |
| `-o`, `--log-dir <dir>` | Directory for log files. Defaults to the output folder from the config. |

`--version` is not one of them: only `polnet --version`, with no
subcommand, prints the version and exits.
After a subcommand it is a usage error (exit 2).

`polnet simulate` also takes:

| Flag | Description |
|------|-------------|
| `-s`, `--seed <int>` | Override the random seed from the config. |
| `-n`, `--ntomos <int>` | Override the number of tomograms to generate. Tomogram 1 does not depend on it; see [Reproducibility](output.md#reproducibility). |
| `--export-csv` | Also write the tab-separated `tomo_NNN_motif_list.csv` text export (off by default). |

`polnet render` also takes:

| Flag | Description |
|------|-------------|
| `--tomo <int>` | Render only the `TomoNNN` with this index. Default: every tomogram directory under `folders.output`. |
| `--v-size <float>` | Override the render voxel size from the config, in A. |
| `--outputs <list>` | Comma-separated override of the requested outputs, e.g. `density,labels`. |
| `--device <str>` | Override the render device: `cpu`, `cuda`, `cuda:0,cuda:1`, or `auto`. |
| `--label-occupancy <float>` | Override the occupancy threshold a voxel must meet to be labelled, in `(0, 1]`. |
| `--supersample <int>` | Override `render.supersample`: render each density tile on a grid this many times finer per axis, then Fourier-crop back to `v_size` (cost grows with its cube). |
| `--supersample-taper <float>` | Override `render.supersample_taper`: start of the taper as a fraction of the coarse Nyquist. |

`polnet run` takes the union of the `simulate` and `render` flags above,
minus `--tomo` (it always renders every tomogram it just generated).

## Examples

```console
# Sample stage only: membranes, filaments, proteins
polnet simulate config/all_features.yaml

# Render a prior simulate run at 5 A, density and labels only
polnet render config/all_features.yaml --v-size 5 --outputs density,labels

# Sample stage followed by the render stage, custom seed, 5 tomograms
polnet run config/all_features.yaml -s 12345 -n 5

# Verbose output, custom log directory, text export of the motif table
polnet simulate config/all_features.yaml -v --log-dir /tmp/polnet_logs --export-csv
```

## Example configurations

The folder `config/` holds six configurations.
Each writes to its own folder, `results/<name>`;
run one from the root of the repository
with `polnet run config/<name>.yaml -v`.

| Configuration | Scene | What it needs, and its run time |
|---------------|-------|---------------------------------|
| `minimal_vesicle.yaml` | One atomistic POPC vesicle (r = 100 A), rendered at 5 A. The smallest run: a first test of an installation. | 8 s with Warp and a CUDA device, 52 s without. |
| `all_features.yaml` | The quick start: three lipid membranes (sphere, ellipsoid, toroid), microtubules, actin, 20 cytosolic and 7 membrane proteins; density and labels at 10 A. | About 7 min with a GPU and the `gpu` extra, about 34 min without a GPU ([System requirements](installation.md#system-requirements)). |
| `proteoliposome_scene.yaml` | A vesicle (r = 200 A) with three membrane proteins, actin, microtubules and three cytosolic proteins, rendered at 5 A with a tilt series and its reconstruction. | IMOD, for the reconstruction (`rec`). |
| `proteoliposome_scene_unpacked.yaml` | The same scene with the lipid packing off: the reference for comparisons of packed and unpacked membranes. | IMOD, as above. |
| `curved_membrane_patch.yaml` | An atomistic POPC bilayer on a small curvatubes surface (1280 x 1280 x 640 A), membrane only, rendered at 5 A. | A CUDA GPU: curvatubes membranes need one. |
| `tubular_membrane_network.yaml` | A curvatubes tubular membrane network that fills a 2000 x 2000 x 1000 A volume (about 0.3 M lipids), with ribosomes, the 20S proteasome and two membrane proteins; rendered at 10 A. | A CUDA GPU. About 2.5 min and 3 GB of GPU memory on an RTX 5090. |
