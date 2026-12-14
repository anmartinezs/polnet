# Output

A run writes into `<folders.root>/<folders.output>`.
`folders.root` set to `null` (or left out) means the directory
`polnet` is invoked from; an absolute `folders.output` is used as it is.
`polnet simulate` creates the output directory when it is missing;
`polnet render` needs it to exist.

Each tomogram has its own sub-folder, `Tomo001`, `Tomo002`, …
(1-based, three digits). The sample stage (`polnet simulate`) writes
the motif table, the sidecar, the band fields and the VTPs;
the render stage (`polnet render`) reads them and writes the requested
MRC volumes, one set per render voxel size. `polnet run` does both.

```
results/                              # <folders.root>/<folders.output>
├── my_config.yaml                    # Copy of the config, with the command line
├── polnet.log                        # Run log
└── Tomo001/                          # Per-tomogram dir (Tomo001, Tomo002, …)
    ├── tomo_001_motifs.parquet       # Motif table: one row per placed rigid body
    ├── tomo_001_sidecar.json         # Seed, extent, template hashes, membranes
    ├── tomo_001_band_001.mrc         # Distance field of lipid membrane 1
    ├── tomo_001_poly_den.vtp         # Surfaces of the placed objects
    ├── tomo_001_poly_skel.vtp        # Skeletons / centrelines
    ├── tomo_001_mbs.vtp              # Lipid-membrane mid-surface meshes
    ├── tomo_001_motif_list.csv       # Text export (only with --export-csv)
    ├── tomo_001_den_10A.mrc          # Density volume, v_size = 10
    ├── tomo_001_lbl_10A.mrc          # Label volume
    ├── tomo_001_inst_10A.mrc         # Instance-id volume
    ├── tomo_001_mics_10A.mrc         # Simulated tilt series
    ├── tomo_001_rec_10A.mrc          # Reconstructed tomogram
    ├── tomo_001_render_10A.json      # Render record: parameters and provenance
    └── tem_10A/                      # TEM working directory
        ├── signal_mics.mrc           # Noise-free contrast stack (physics mode)
        ├── contrast_mics.mrc         # Contrast stack fed to IMOD
        ├── tangs.tlt                 # Tilt angles, sorted ascending
        └── tilt.log                  # IMOD tilt stdout and stderr
```

In the file names, `001` is the tomogram index and `10A` the render
voxel size in A, written without trailing zeros
(`5A`, `7.5A`, `10A`).

## Run-level files

| File | Written by | Description |
|------|------------|-------------|
| `<config>.yaml` | every subcommand | Copy of the YAML config under its own file name, with a comment block appended that records the command line of the run. A later subcommand on the same output directory replaces the copy. |
| `polnet.log` | every subcommand | Log of the run at DEBUG level, whatever the console verbosity; rotated at 5 MB, five backups kept. Written to the output directory, or to `-o/--log-dir` when given. |

## Sample stage (`polnet simulate`)

Give every `simulate` run a new output directory. Simulating again into
a directory that already holds a scene replaces the scene files and
leaves the render outputs of the earlier scene (volumes, render records
and TEM working directories) in place, where they no longer match the
new scene. `polnet simulate` gives a warning that lists them, and goes
on. `polnet run` lists those it does not write again: the renders at
another voxel size, and the outputs that `render.outputs` leaves out.
Nothing is deleted.

| File | Format | Written | Description |
|------|--------|---------|-------------|
| `*_motifs.parquet` | Parquet (zstd) | always | The motif table, polnet's record of the scene: one row per placed rigid body. See [The motif table](#the-motif-table). |
| `*_sidecar.json` | JSON | always | Schema version, polnet version and git commit, seed, box extent, the hash of every template used and the membrane list. See [The sidecar](#the-sidecar). |
| `*_band_<entity>.mrc` | MRC, float32 | one per atomistic lipid membrane | The membrane's signed distance field on the construction grid (`sample.v_size`), negative inside; `<entity>` is the membrane's entity label, three digits. The sidecar names the file under the membrane's `geometry.field`, and the render reads it. |
| `*_poly_den.vtp` | VTK PolyData | when the sample holds at least one object | Triangle-mesh surfaces of the placed objects. The `Entity` and `Type` arrays (on cells and on points) carry each object's entity label and type. `Type` is the kind of structure, one value for all the entities of a kind: 1 membrane, 2 actin, 3 microtubule, 4 cytosolic protein, 5 membrane protein, 6 Arp2/3 complex, 7 microtubule decoration, 8 luminal particle of a microtubule. It is not the label of the label volume. |
| `*_poly_skel.vtp` | VTK PolyData | when the sample holds at least one object | Skeletons and centrelines (filament backbones, polymer chains); a component given no skeleton, such as a membrane, contributes its surface. Same `Entity` and `Type` arrays. The Arp2/3 complexes, the microtubule decorations and the luminal particles are given an empty skeleton: they are not in this file. |
| `*_mbs.vtp` | VTK PolyData | when the sample holds a membrane | Mid-surface meshes of the atomistic lipid membranes (their lipids are motif-table rows, `kind = lipid`). |
| `*_motif_list.csv` | tab-separated text | only with `--export-csv` | Text export of the motif table, written from the Parquet file read back: one header line, then one row per motif sorted by `(label, polymer, monomer)`, with the columns `type`, `label`, `code`, `polymer`, `monomer`, `x`, `y`, `z`, `q1`..`q4` (`type` and `code` joined from the label registry, floats at 8 significant digits). |

### The motif table

`*_motifs.parquet` holds ten columns:

| Column | Type | Meaning |
|--------|------|---------|
| `label` | int32 | Entity label, the key into the label registry (labels start at 1). |
| `polymer` | int32 | Instance within the entity. |
| `monomer` | int32 | Index along the polymer. |
| `x`, `y`, `z` | float32 | Position in A, in the frame of the volume of interest: where the template's local origin is placed. |
| `q1`..`q4` | float32 | Unit quaternion `(w, x, y, z)`, an active rotation: the template is rotated in its local frame, then translated to `(x, y, z)`. |

Rows are sorted by `(z, y, x)` before the positions are stored as
float32: `z` never decreases along the table, but among rows whose
stored `z` is equal, `y` may be out of order.
The row index plus one is the id the instance volume stores for that
motif.

**From a position to a voxel.** Voxel `(i, j, k)` of a rendered volume
is centred at `(i, j, k) * v_size` A, and the MRC origin is 0:
the voxel of a position is `index = round(x / v_size)` on each axis,
with `v_size` the render voxel size and no half-voxel shift.

**Membrane proteins.** The position of a membrane protein is the
local origin of its template, which lies at the bilayer centre, not at
the centre of the protein. The voxel there may carry the membrane's
label and instance id 0, not the protein's own: the pore of a channel
stays below `label_occupancy` and keeps the membrane label. With
`pdb_mb_4pe5` at 10 A the centre voxel has the protein's label in 2 of
11 copies; in the other 9 the nearest voxel with that label is within
one voxel. Do not read the label of a membrane protein at its centre
voxel alone: look at the voxels around it.

The label registry travels in the file's schema metadata
(key `polnet.label_registry`), next to the schema version
(key `polnet.schema_version`, `3.2`): one JSON entry per entity with
`label`, `type`, `code` and `kind`.
An entry of `kind = rigid` names its `template`.
An entry of `kind = lipid` is an atomistic lipid membrane whose rows
are its lipids: `polymer` is the leaflet (0 outer, 1 inner),
`monomer` the 1-based conformer, `(x, y, z)` the phosphorus and the
quaternion the conformer's rotation about it. The entry carries
`templates` (one registry code per conformer, indexed by `monomer - 1`),
`band` and a `lipid` block with the placement's provenance
(species, ensemble file and its SHA-256, area per lipid, leaflet
counts, the distance-field construction and, for a packed membrane,
the packing parameters, the backend that ran and the overlap
statistics before and after).

A motif table whose schema version is not the current one is refused
on read; it is regenerated with `polnet simulate`, not converted.

To read the table from Python:

```python
from polnet.motifs import table as motif_table

motifs, label_registry = motif_table.read_parquet(
    "results/all_features/Tomo001/tomo_001_motifs.parquet"
)
```

`motifs` is a structured numpy array with the ten columns above
(positions and quaternions as float64) and `label_registry` the list
of entity entries.

### The sidecar

`*_sidecar.json` holds:

| Key | Content |
|-----|---------|
| `schema_version` | The motif schema version (`3.2`). |
| `polnet` | `version` and `git_sha` of the polnet that wrote the sample. |
| `seed` | The run's seed (`global.seed`), the same in every tomogram of the run; see [Reproducibility](#reproducibility). |
| `extent_A` | Box size in A, `sample.voi_shape` times `sample.v_size`. |
| `templates` | Each template code used, mapped to its registry entry hash: a digest of the entry as `registry.yaml` gives it and of its source file, leaving out the `provenance` keys that only describe the entry (notes, citations, origin, and the like). The renderer refuses a sidecar whose hashes differ from the registry's, which means that an entry changed after the scene was simulated; running `polnet simulate` again with the same configuration and seed regenerates the scene. |
| `membranes` | One entry per membrane: `entity`, `kind`, `d_max_A`, `n_components`, `geometry` (for a distance-field membrane: the band file under `field`, its `spacing_A`, `origin_A`, `shape_vox`, how it was built and on which backend), `label_box_A` and `vtp`. |

## Render stage (`polnet render`)

`render.outputs` picks the volumes, a subset of `density`, `labels`,
`instances`, `mics` and `rec` (default: `density` alone).
`mics` and `rec` need `density` requested with them and `render.tem`
set to a `.tem` file. The render record is always written.

| File | Format | Written | Description |
|------|--------|---------|-------------|
| `*_den_<v>A.mrc` | MRC mode 2 (float32) | `density` | Noise-free 3-D electrostatic potential in volts at render voxel size `<v>` A. The header label records the unit, the ice level and the slab thickness (`polnet render: unit=V ice=4.526 slab_A=360 h=fold`). |
| `*_lbl_<v>A.mrc` | MRC mode 6 (uint16) | `labels` | Label volume: each voxel carries the entity label of the object that occupies it (0 = background). |
| `*_inst_<v>A.mrc` | MRC mode 2 (float32) | `instances` | Instance-id volume: each voxel carries the motif-table row index plus one of the instance that occupies it (0 = background). The render refuses the output for a table of more than 2^24 rows, the largest id float32 stores exactly. |
| `*_mics_<v>A.mrc` | MRC mode 2 (float32) | `mics` | Tilt series, one image per tilt in ascending tilt order: electron counts per pixel when the `.tem` sets `NOISE_MODE = "physics"`, the CTF-filtered noisy image (arbitrary units) in `gaussian` mode. The header label records the mode and the unit. |
| `*_rec_<v>A.mrc` | MRC mode 2 (float32) | `rec` | Reconstruction of the tilt series' contrast stack by IMOD `tilt` (weighted back-projection), in the frame of the density, the labels and the motifs; matter is negative against the ice. Needs IMOD's `tilt` on `PATH`. The header label records the reconstruction options. |
| `*_render_<v>A.json` | JSON | always | The render record. See [The render record](#the-render-record). |

The `rec` output is reconstructed with IMOD;
the references its authors give are in [Credits](credits.md#imod).

The volumes are stored with x as the fastest axis and the voxel size
in the header. `polnet.utils.lio.load_mrc` returns an array indexed
`(x, y, z)`; `mrcfile` itself returns `(z, y, x)`.

```python
from polnet.utils import lio

density = lio.load_mrc("results/all_features/Tomo001/tomo_001_den_10A.mrc")
```

**Rendering again.** `render` replaces the volumes and the render
record of the same voxel size; those of another voxel size stay.
The file names carry only the voxel size, so a second render at the
same `v_size` with other settings (another `label_occupancy`, other
outputs) overwrites the first: copy the files of the first render
elsewhere before, or render into a copy of the output folder.
Before it writes anything it checks the render device (the value of
`render.device`, and that the CUDA devices it names exist), the input
files (the band files, and the `.tem` file when `render.tem` is set)
and, when `rec` is requested, that IMOD's `tilt` is on `PATH`
(`ctfphaseflip` too with `RECON_CTF_FLIP = True`). A render that fails
one of these checks leaves the existing files as they were. Once the
checks pass, the old render record is removed and the volumes are
written. If the render is interrupted after that point, its volumes are
incomplete and there is no render record for that voxel size: run the
render again.

**Comparing two renders.** Two `render` runs of the same scene give
identical volumes on the GPU, and on the CPU with one thread
(`OMP_NUM_THREADS=1`). On the CPU with several threads the volumes differ
at the level of floating-point rounding. Compare the data, not the files:
every `.mrc` file (the band files of `simulate` included) has a header
label with the time it was written, so two files differ byte for byte
even when their data are identical.

```python
import numpy as np

same = np.array_equal(lio.load_mrc(path_a), lio.load_mrc(path_b))
```

### The render record

`*_render_<v>A.json` holds the `render` section as it was applied
(the config values after the command-line overrides) and:

| Key | Content |
|-----|---------|
| `schema_version` | The motif schema version the render read. |
| `polnet` | `version` and `git_sha` of the polnet that rendered. |
| `unit`, `ice_level`, `slab_thickness_A` | The density's unit (`"V"`), the ice level in volts (4.53 V at 0.93 g/cm³) and the slab thickness along z. |
| `box_shape_voxels`, `halo_voxels`, `tile_edge`, `chunk_atoms`, `n_tiles` | The render box and its tile plan. |
| `devices`, `peak_device_bytes` | The devices that rendered and the peak memory the render engine allocated on each. The process holds more on the device (4.3 GB against 1.5 GiB recorded, in one run at 10 A). |
| `output_files` | The file name of every output written, by output name. |
| `bands` | One entry per lipid membrane: `entity`, `d_max_A`, the geometry type and `n_components`. |
| `tem`, `tem_sha256` | The `.tem` file's name and SHA-256, or `null` without one. |

When the acquisition stage ran (`mics` or `rec` requested) the record
also holds `snr`, `noise_mode`, `tilt_angles` (stage angles),
`specimen_angles` (the angles of the reconstruction),
`true_specimen_angles`, `thickness_map`, `exposure_filter`,
`tem_params` (the validated `.tem` values) and `tem_commands`
(the IMOD command lines that were run, one argv list each).

### The TEM working directory

`tem_<v>A/` exists when `mics` or `rec` is requested.

| File | Written | Description |
|------|---------|-------------|
| `signal_mics.mrc` | `physics` mode | Noise-free contrast stack: the CTF-filtered weak-phase contrast before electron counting and the detector's transfer function, in ascending tilt order, not misaligned. |
| `contrast_mics.mrc` | `rec` | The contrast stack handed to IMOD: `(counts - I0) / I0` in `physics` mode, `I0` being the view's mean count through clean ice; each view minus its own mean in `gaussian` mode. |
| `tangs.tlt` | `rec` | The reconstruction's tilt angles in degrees, one per line, ascending. |
| `tilt.log` | `rec` | Standard output and error of IMOD `tilt`. |
| `series.defocus`, `flipped_mics.mrc`, `ctfphaseflip.log` | `rec` with `RECON_CTF_FLIP = True` | The one-row IMOD defocus file, the phase-flipped stack that `tilt` then reconstructs, and the log of IMOD `ctfphaseflip`. |

## Reproducibility

**The same seed gives the same data.** Two runs of one configuration
with the same `global.seed`, on the same machine and with the same
lipid backend, write the same scene: the motif tables are identical
byte for byte. Rendered on the GPU, their volumes hold identical data,
the noisy tilt series and the reconstruction included; the `.mrc`
files differ only in the time stamp of the header label
(see [Comparing two renders](#render-stage-polnet-render)).
A run without a seed is not reproducible.

**On the CPU, identical volumes need one thread.** A render on the CPU
gives bit-identical data only with one thread: set `OMP_NUM_THREADS=1`
for the `render` (or the `run`) that has to be reproduced exactly.
With the default number of threads two renders of the same scene
differ at the level of floating-point rounding. In two such runs of
one scene at 5 A, 10 % of the density voxels differed, by up to 2e-6 V
in a volume whose values span 20 V (1e-7 of that range), and the
noise-free contrast stack `signal_mics.mrc` by up to 1.2e-7; the
labels, the instances, the tilt series and the reconstruction of the
two runs were identical.

```bash
OMP_NUM_THREADS=1 polnet render scene.yaml
```

**Several tomograms.** The random generators are seeded once per run
and not again between tomograms. Tomogram 1 is therefore the same
whatever `ntomos` is, and tomogram `k` depends on the tomograms before
it: to make it again, run with the same seed and at least `k`
tomograms. Every sidecar of the run records the same `seed`.

**Changing any parameter changes the random draws of everything placed
after it.** The objects are placed in a fixed order (membranes,
filaments, cytosolic proteins, membrane proteins, each list in the
order of the configuration), from one random stream. With the same
seed, a change of one object changes the stream for the objects that
follow, so they move too, and their number may change:

- halving `PMER_OCC` of one cytosolic species moves every species
  placed after it;
- switching the lipid packing of a membrane off gives other filaments
  and proteins.

To compare two settings, compare the objects that the change is about,
not the whole scenes.

## Lipid scene export

`polnet.sample.membranes.scene_export.write_scene` writes a lipid
placement as a pair of files. No subcommand calls it: it is a Python
function for handing a placement to another program, and the scene
`polnet` itself reads back is the motif table.

| File | Format | Description |
|------|--------|-------------|
| `<name>.csv` | comma-separated text | A `#` comment block, a header line, then one row per lipid sorted by ascending Z: `X`, `Y`, `Z` (the phosphorus position, A), `q1`..`q4` (unit quaternion, scalar-first `[w, x, y, z]` unless the caller asks for scalar-last; an active rotation of the conformer about its phosphorus, with `w >= 0`) and `ref` (the 1-based MODEL number of the lipid's conformer in the ensemble PDB). Floats are written at shortest round-trip precision. |
| `<name>.json` | JSON | The sidecar: `format` (`polnet-lipid-scene`), `version` (`1`), `provisional`, and the blocks `units`, `csv`, `anchor`, `quaternion`, `ensemble`, `reconstruction` and, for a whole bilayer, `bilayer` (offset, sampling plane, leaflet counts and areas). |

The sidecar is the normative description of what was written:
it states the quaternion convention actually used, names the ensemble
PDB the `ref` column indexes and gives the formula that rebuilds
every lipid,
`placed_positions = anchor + (template_positions - template_P) @ R.T`.
The ensemble PDB is part of the scene: without it the atoms cannot be
rebuilt. The CSV carries no leaflet column.

This export is provisional (`"provisional": true` in the sidecar):
its column set, its quaternion convention and its two-file layout may
change, and `version` changes with them.
