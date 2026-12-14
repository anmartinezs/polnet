# Configuration keys

Every key that the PolNet 2.0 configuration files accept, by place: the
sections of the YAML file and the model files (`.pns`, `.pms`, `.mbs`,
`.flms`, `.tem`). The page is generated from the code of PolNet
2.0.0: the tables of `src/polnet/config_keys.py`, the fields of
`RenderConfig` (`src/polnet/render/config.py`) and the schema of
`src/polnet/tem/tem_file.py`. What the keys do, with examples, is in
[Configuration](configuration.md). The same content is in
[`docs/default_settings.pdf`](../default_settings.pdf); this page is the
one kept up to date.

The columns:

- *Required*: `yes`; or the case in which the key is required; empty
  when the key is optional.
- *Default*: the value the code uses when the key is absent. In
  italics, a value the code computes. Empty: no default (the key is
  required, or *Meaning* says what its absence means).
- *Unit*: when the name of the key or the code fixes it. `A` is the
  angstrom.
- *1.x*: `yes` for a key that PolNet 1.x also read. The key is still
  accepted, but its value may have to change: see
  [Breaking changes: migrating from 1.x](../../CHANGELOG.md#breaking-changes-migrating-from-1x)
  in the changelog.
- *Meaning*: one line. Empty: see [Configuration](configuration.md),
  linked under each heading.

Two keys of an `.mbs` file, `MB_OCC_RG` and `MB_OVER_TOL`, have **no
effect in a run**: they are read, and a value other than the default
gives a warning.

## YAML file

### Top level

The sections of the file. `polnet render` needs `folders` and `render`; `simulate` needs `folders`, `global` and `sample`; `run` needs all four.

See [Configuration](configuration.md).

| Key | Required | Default | Unit | 1.x | Meaning |
|---|---|---|---|---|---|
| `metadata` |  |  |  | yes | Free keys (version, author, date); not checked. |
| `folders` | yes |  |  | yes | Paths of the run. |
| `global` | simulate, run |  |  | yes | Number of tomograms and seed. Optional for `render`. |
| `sample` | simulate, run |  |  | yes | Volume, voxel size and model files of the sample stage. |
| `render` | render, run |  |  |  | Settings of the render stage. |
| `tem` |  |  |  |  | Not accepted: a non-empty top-level `tem` stops `simulate` and `run` (the 1.x place of the `.tem` file); the file goes in `render.tem`. `render` ignores it. |

### `folders`

See [Configuration](configuration.md).

| Key | Required | Default | Unit | 1.x | Meaning |
|---|---|---|---|---|---|
| `root` |  | `null` |  | yes | Base directory of the run; `null` is the directory `polnet` is started from. |
| `input` | yes |  |  | yes | Directory of the model files, relative to `root`. |
| `output` | yes |  |  | yes | Directory the run writes to, relative to `root`, or absolute. |

### `global`

See [Configuration](configuration.md).

| Key | Required | Default | Unit | 1.x | Meaning |
|---|---|---|---|---|---|
| `ntomos` | simulate, run |  |  | yes | Number of tomograms. |
| `seed` |  |  |  | yes | Random seed; without it the run is not reproducible. |

### `sample`

The model files are placed in this order of lists and, within a list, in the order given.

See [Configuration](configuration.md).

| Key | Required | Default | Unit | 1.x | Meaning |
|---|---|---|---|---|---|
| `voi_shape` | yes |  | voxels | yes | Size of the volume, `[x, y, z]`. |
| `voi_offset` | yes |  | voxels | yes | Margin kept free of objects on each side of each axis. |
| `v_size` | yes |  | A | yes | Voxel size of the sample stage (placement, collisions); write it with a decimal point. |
| `membranes` |  | `[]` |  | yes | List of `.mbs` files, relative to `folders.input`. |
| `filaments` |  | `[]` |  | yes | List of `.flms` files. |
| `pns` |  | `[]` |  | yes | List of `.pns` files. |
| `pms` |  | `[]` |  | yes | List of `.pms` files. |

### `render`

An unknown key here is an error.

See [Configuration](configuration.md#render-configuration-render).

| Key | Required | Default | Unit | 1.x | Meaning |
|---|---|---|---|---|---|
| `v_size` | yes |  | A |  | Render voxel size; 5-10 A recommended. |
| `outputs` |  | `[density]` |  |  | Subset of `density`, `labels`, `instances`, `mics`, `rec`. |
| `density_model` |  | `scattering` |  |  | `scattering`, the only value. |
| `resolution_A` |  | `10.0` | A |  | Anchor resolution of the Gaussian kernel width. |
| `gaussian_sigma_factor` |  | `0.225` |  |  | `sigma_A = factor * resolution_A`. |
| `b_factor_A2` |  | `0.0` | A^2 |  | Extra Debye-Waller damping on top of the resolution anchor. |
| `ice_density_g_cm3` |  | `0.93` | g/cm^3 |  | Bulk ice density; `0` disables the solvent. |
| `ice_texture_amplitude` |  | `0.0` | fraction of the ice level |  | Ice texture amplitude; `0` disables it. |
| `ice_texture_length_A` |  | `3.0` | A |  | Ice texture correlation length. |
| `label_occupancy` |  | `0.5` |  |  | Occupancy a voxel must reach to be labelled. |
| `band_occupancy` |  | `core` |  |  | Solvent exclusion in a lipid membrane's band: `core` or `full`. |
| `band_core_A` |  | `15.0` | A |  | Half-width of the hydrophobic core of the band. |
| `fold_hydrogens` |  | `true` |  |  | Deposit each heavy atom's bonded hydrogens into the potential. |
| `band_core_fill` |  | `false` |  |  | Fill what the lipid atoms leave empty in the band core with hydrocarbon. |
| `band_core_fill_density_g_cm3` |  | `0.72` | g/cm^3 |  | Density of that hydrocarbon continuum, as CH2. |
| `supersample` |  | `1` |  |  | Render on a grid this many times finer per axis, then crop back to `v_size`. |
| `supersample_taper` |  | `0.7` | fraction of the coarse Nyquist |  | Start of the raised-cosine taper; used only with `supersample > 1`. |
| `device` |  | `auto` |  |  | `cpu`, `cuda`, `cuda:0,cuda:1` or `auto`. |
| `tile_budget_gb` |  | `4.0` | GB |  | Memory budget per tile. |
| `tem` | with `mics` or `rec` | `null` |  |  | Path to the `.tem` file. |

## Model files

Plain `KEY = value` text, values read with `ast.literal_eval`. A file lacking a required key stops the run with an error that names the file and the key; an unknown key is ignored with a warning, except in a `.tem` file, where it is an error.

### `.pns`: cytosolic proteins

See [Configuration](configuration.md#cytosolic-protein-configuration-pns).

| Key | Required | Default | Unit | 1.x | Meaning |
|---|---|---|---|---|---|
| `MMER_ID` | yes |  |  | yes | Template registry code of the protein. |
| `MMER_ISO` | yes |  |  | yes | Isosurface threshold of the collision footprint, on the `[0, 1]` normalised footprint. |
| `PMER_L` | yes |  | footprint diameters | yes | Link length of a chain. |
| `PMER_L_MAX` | yes |  | A | yes | Maximum length of a chain. |
| `PMER_OCC` | yes |  | percent | yes | Target occupancy (`.pns`: of the free volume; `.pms`: of the membrane area); scalar or `(lo, hi)`. |
| `PMER_OVER_TOL` |  | `0.0` | fraction, `[0, 1]` | yes | Allowed overlap fraction. |

### `.pms`: membrane proteins

The keys of a `.pns` and five of its own.

See [Configuration](configuration.md#membrane-protein-configuration-pms).

| Key | Required | Default | Unit | 1.x | Meaning |
|---|---|---|---|---|---|
| `MMER_ID` | yes |  |  | yes | Template registry code of the protein. |
| `MMER_ISO` | yes |  |  | yes | Isosurface threshold of the collision footprint, on the `[0, 1]` normalised footprint. |
| `PMER_L` | yes |  | footprint diameters | yes | Link length of a chain. |
| `PMER_L_MAX` | yes |  | A | yes | Maximum length of a chain. |
| `PMER_OCC` | yes |  | percent | yes | Target occupancy (`.pns`: of the free volume; `.pms`: of the membrane area); scalar or `(lo, hi)`. |
| `PMER_OVER_TOL` |  | `0.0` | fraction, `[0, 1]` | yes | Allowed overlap fraction. |
| `PMER_SIDE` |  |  |  |  | `outer` or `inner`: the membrane side the template's `+z` points to; absent, from `PMER_REVERSE_NORMALS` (`outer` when both are absent). |
| `PMER_REVERSE_NORMALS` |  |  |  | yes | Boolean spelling of the side: `True` is `outer`. |
| `PMER_DEPTH_A` |  | `0.0` | A |  | Anchor height along the template's `+z` above the mid-surface; lipid membranes only. |
| `PMER_REMOVE_LIPIDS` |  | `True` |  |  | Whether the proteins remove the lipids they displace; lipid membranes only. |
| `PMER_CLASH_A` |  | `3.0` | A |  | Lipid-protein heavy-atom distance below which a lipid is displaced, or `vdw`; lipid membranes only. |

### `.mbs`: membranes, every `MB_TYPE`

See [Configuration](configuration.md#membrane-shape-keys-mbs).

| Key | Required | Default | Unit | 1.x | Meaning |
|---|---|---|---|---|---|
| `MB_TYPE` | yes |  |  | yes | Shape generator: `sphere`, `ellipsoid`, `toroid`, `curvatubes`, or `lipid_sphere` (read as `sphere`). |
| `MB_THICK_RG` |  | `(25.0, 35.0)` | A | yes | `(min, max)` range of the bilayer thickness of the shape generator. |
| `MB_OCC_RG` |  | `(0.001, 0.003)` | fraction of the VOI's voxels | yes | **No effect in a run**: used only by the generators' occupancy loop, which the pipeline does not run; a value other than the default gives a warning. |
| `MB_OVER_TOL` |  | `0.0` | fraction of a membrane's voxels | yes | **No effect in a run**, as `MB_OCC_RG`; a value other than the default gives a warning. |
| `MB_LIPID_ENSEMBLE` | yes |  |  |  | Conformer ensemble PDB file, relative to `folders.input`; makes the membrane atomistic. |
| `MB_LIPID_CODE` |  | `popc_c` |  |  | Prefix of the registry codes of the conformer templates. |
| `MB_LIPID_N_CONFORMERS` |  | `200` |  |  | Number of conformers; must be the size of the ensemble. |
| `MB_LIPID_SPECIES` |  | `POPC` |  |  |  |
| `MB_LIPID_OFFSET_A` |  | `19.55` | A |  | Level `d = +/-` offset on which the phosphorus of each leaflet is placed. |
| `MB_LIPID_DEPTH_A` |  | `15.133` | A |  |  |
| `MB_LIPID_AREA_A2` |  | `64.0` | A^2 |  | Area per lipid. |
| `MB_LIPID_MESH_EDGE_A` |  | `2.0` | A |  | Edge of the subdivided mesh the distance field is built from. |
| `MB_LIPID_MESH_BOUND_A` |  | `60.0` | A |  | Distance at which the distance field saturates. |
| `MB_LIPID_FIELD_BACKEND` |  | *that of `MB_LIPID_PACKING_BACKEND`; `cpu` with `MB_LIPID_PACKING = off`* |  |  | Backend of the distance field: `auto`, `cpu` or `gpu`. |
| `MB_LIPID_PACKING` |  | `True` |  |  | Lipid packing; `off` is the comparison mode (the plain placement). |

#### Lipid packing

Read while `MB_LIPID_PACKING` is on; an unknown `MB_LIPID_PACKING_*` key is then an error.

See [Configuration](configuration.md#membrane-shape-keys-mbs).

| Key | Required | Default | Unit | 1.x | Meaning |
|---|---|---|---|---|---|
| `MB_LIPID_PACKING_K` |  | `100` |  |  | Candidate conformer-azimuth pairs per site. |
| `MB_LIPID_PACKING_CONTEXT_A` |  | `45.0` | A |  | Radius of the placed lipids a candidate is scored against. |
| `MB_LIPID_PACKING_SCHEDULE` |  | `((4.0, 60), (3.5, 60), (3.0, 180))` |  |  | Cut-off in A and iterations of each relaxation stage. |
| `MB_LIPID_PACKING_TILT_MAX_DEG` |  | `20.0` | degrees |  | Bound of the tilt in the relaxation. |
| `MB_LIPID_PACKING_SWAP_EVERY` |  | `30` | iterations |  | Iterations between conformer-swap sweeps; `0` disables them. |
| `MB_LIPID_PACKING_SWAP_FRAC` |  | `0.15` | fraction |  | Share of the worst lipids a sweep tries. |
| `MB_LIPID_PACKING_NORMAL_A` |  | `2.0` | A |  | Freedom of the phosphorus along the normal; `0` pins it. |
| `MB_LIPID_PACKING_MAX_LIPIDS` |  | *that of the backend that runs: 100 000 (`cpu`), 3 000 000 (`gpu`)* |  |  | Above this count the membrane is not packed; `0` lifts the cap. |
| `MB_LIPID_PACKING_SWAP_BATCH` |  | `24` |  |  | Read only by the GPU backend's `batches` sweep scheme. |
| `MB_LIPID_PACKING_WORKERS` |  | `-1` |  |  | Threads of the pair search and the sweeps; `-1` is every core. |
| `MB_LIPID_PACKING_BACKEND` |  | `auto` |  |  | Backend of both packing steps: `auto`, `cpu` or `gpu`. |

#### Placement by blocks

An unknown `MB_LIPID_TILE*` key is an error.

See [Configuration](configuration.md#membrane-shape-keys-mbs).

| Key | Required | Default | Unit | 1.x | Meaning |
|---|---|---|---|---|---|
| `MB_LIPID_TILING` |  | `auto` |  |  | Placement by blocks: `auto`, `on` or `off`. |
| `MB_LIPID_TILE_LIPIDS` |  | `2500000` |  |  | Own lipids per block the plan aims at. |
| `MB_LIPID_TILE_HALO_A` |  | `60.0` | A |  | Halo on each side of a slab. |
| `MB_LIPID_TILE_AXIS` |  | `auto` |  |  | Slab axis: `x`, `y`, `z`, or `auto` (the longest). |
| `MB_LIPID_TILE_ROUND_ITERATIONS` |  | `20` | iterations |  | Iterations a block runs before its halo is refreshed. |
| `MB_LIPID_TILE_SEAM_ITERATIONS` |  | `0` | iterations |  | Iterations of the seam pass; `0` is off. |
| `MB_LIPID_TILE_SEAM_HALF_WIDTH_A` |  | `100.0` | A |  | Half width of the strips of the seam pass. |
| `MB_LIPID_TILE_ORDER` |  | `sequential` |  |  | Order of the blocks in a round: `sequential` or `redblack`. |
| `MB_LIPID_TILE_SEAM_DITHER` |  | `60.0` | A |  | Width of the seam dither of the selection; `0` is off. |

### `.mbs`: `sphere`, `ellipsoid`, `toroid`

`lipid_sphere` reads the keys of `sphere`. The column *Types* gives the `MB_TYPE` values that read the key.

See [Configuration](configuration.md#membrane-shape-keys-mbs).

| Key | Required | Default | Unit | 1.x | Types | Meaning |
|---|---|---|---|---|---|---|
| `MB_MIN_RAD` |  | `75.0` | A | yes | `sphere`, `toroid` | Lower bound of the radius draw(s). |
| `MB_MAX_RAD` |  | *`sqrt(3) * max(voi_shape) * v_size`* | A | yes | `sphere`, `toroid` | Upper bound of the radius draw(s); set it (see Configuration). |
| `MB_MIN_AXIS` |  | `75.0` | A | yes | `ellipsoid` | Smallest semi-axis drawn. |
| `MB_MAX_AXIS` |  | *`sqrt(3) * max(voi_shape) * v_size`* | A | yes | `ellipsoid` | Largest semi-axis drawn. |
| `MB_MAX_ECC` |  | `0.75` |  | yes | `ellipsoid` | Largest eccentricity of the shorter semi-axes against the longest. |
| `MB_CENTER_A` |  |  | A |  | `sphere`, `ellipsoid`, `toroid` | Fixed centre `(x, y, z)`; absent, drawn in the volume. |
| `MB_RADIUS_A` |  |  | A |  | `sphere` | Fixed radius of the mid-surface; absent, drawn. |
| `MB_AXES_A` |  |  | A |  | `ellipsoid` | Fixed semi-axes `(a, b, c)`; absent, drawn. |
| `MB_RADII_A` |  |  | A |  | `toroid` | Fixed `(major, minor)` radii; absent, drawn. |
| `MB_ROT_Q` |  |  |  |  | `ellipsoid`, `toroid` | Fixed rotation, a quaternion `(w, x, y, z)`; absent, drawn. |

### `.mbs`: `curvatubes`

See [Configuration](configuration.md#membrane-shape-keys-mbs).

| Key | Required | Default | Unit | 1.x | Meaning |
|---|---|---|---|---|---|
| `CT_PARAMETERIZATION` |  | `polynomial` |  | yes | `polynomial` (the six coefficients) or `helfrich` (from `CT_KAPPA_B`, `CT_KAPPA_G`, `CT_H0`). |
| `CT_KAPPA_B` | with `helfrich` |  |  | yes | `helfrich`: one of the three values the coefficients are derived from. |
| `CT_KAPPA_G` |  | `0.0` |  | yes | `helfrich`: one of the three values the coefficients are derived from. |
| `CT_H0` |  | `0.0` |  | yes | `helfrich`: one of the three values the coefficients are derived from. |
| `CT_A20` |  | `1.0` |  | yes | Coefficient `a20` of the functional (`polynomial`). |
| `CT_A11` |  | `0.0` |  | yes | Coefficient `a11`. |
| `CT_A02` |  | `1.0` |  | yes | Coefficient `a02`. |
| `CT_B10` |  | `0.0` |  | yes | Coefficient `b10`. |
| `CT_B01` |  | `0.0` |  | yes | Coefficient `b01`. |
| `CT_C` |  | `0.0` |  | yes | The constant `c`. |
| `CT_M0` |  | `-0.5` |  | yes | Target average mass level of the phase field, from `-1` to `1`. |
| `CT_EPS` |  | `0.15` |  | yes | Width of the diffuse interface of the phase field. |
| `CT_DELTA_X` |  | `0.03` | mathematical length per pixel | yes | Length of one pixel of the solver's grid. |
| `CT_XI` |  | `1e-06` |  | yes | Regularisation parameter of the solver. |
| `CT_FLOW_TYPE` |  | `averm0` |  | yes | Gradient flow: `L2`, `averm0` or `cons`. |
| `CT_MODE` |  | `periodic` |  | yes | Boundary conditions: `periodic` or `replicate`. |
| `CT_OPTIM_METHOD` |  | `adam` |  | yes | Optimiser: `adam` or `bfgs`. |
| `CT_MAXEVAL` |  | `5000` |  | yes | Maximum number of energy evaluations. |
| `CT_LR` |  | `0.05` |  | yes | Learning rate of the optimiser. |
| `CT_SIGMA_BLUR` |  | `1.0` | pixels | yes | Sigma of the Gaussian blur of the phase field. |
| `CT_BETAS` |  | `(0.9, 0.999)` |  | yes |  |
| `CT_EPS_ADAM` |  | `1e-08` |  | yes |  |
| `CT_WEIGHT_DECAY` |  | `0.0` |  | yes |  |
| `CT_AMSGRAD` |  | `False` |  | yes |  |
| `CT_BFGS_MAX_ITER` |  | `20` |  | yes |  |
| `CT_HISTORY_SIZE` |  | `100` |  | yes |  |
| `CT_LINE_SEARCH_FN` |  | `strong_wolfe` |  | yes |  |
| `CT_DISPLAY_IT_NB` |  | `500` |  | yes |  |
| `CT_FILL_CURVE_NB` |  | `10` |  | yes |  |
| `CT_INFORM_EVERY` |  | `500` |  | yes | Log progress every N evaluations; `0` disables it. |
| `CT_INIT_PROP` |  | *`(1 + CT_M0) / 2`* |  | yes |  |
| `CT_UPSCALE` |  | `1.0` |  |  | Solve on a grid this many times smaller per axis and interpolate it up to the volume. |

### `.flms`: filaments, every `FLMS_TYPE`

See [Configuration](configuration.md#filament-configuration-schemas).

| Key | Required | Default | Unit | 1.x | Meaning |
|---|---|---|---|---|---|
| `FLMS_TYPE` | yes |  |  | yes | Generator: `mt` or `actin`. |
| `HX_PMER_OCC` | yes |  | percent of the VOI volume | yes | Target occupancy; scalar or `(lo, hi)`. Ignored, with a warning, with `ACT_PATHS_FILE`. |

### `.flms`: `FLMS_TYPE = actin`

See [Configuration](configuration.md#filament-configuration-schemas).

| Key | Required | Default | Unit | 1.x | Meaning |
|---|---|---|---|---|---|
| `ACT_MONOMER_CODE` | yes |  |  |  | Registry code of the actin subunit. |
| `ACT_MMER_ISO` | yes |  |  |  | Isosurface threshold of the subunit's footprint. |
| `ACT_SURF_DEC` |  | `0.9` |  |  | Polygon decimation ratio of the subunit's surface. |
| `ACT_ARP_CODE` | yes |  |  |  | Registry code of the Arp2/3 branch junction. |
| `ACT_ARP_MMER_ISO` | yes |  |  |  | Isosurface threshold of the Arp2/3 footprint. |
| `ACT_ARP_SURF_DEC` |  | `0.9` |  |  | Polygon decimation ratio of the Arp2/3 surface. |
| `ACT_ARP_TILT_STD_DEG` |  | `7.0` | degrees |  | Standard deviation of the tilt of the Arp2/3 complex and its daughter against the mother. |
| `ACT_TWIST_DEG` | yes |  | degrees |  | Signed twist per subunit. |
| `HX_MZ_LEN` | yes |  | A | yes | Axial rise per subunit, also the step of the centreline. |
| `HX_MIN_P_LEN` | yes |  | A | yes | Persistence length; its minimum when `HX_P_LEN_SCALE > 0`. |
| `HX_P_LEN_SCALE` |  | `0.0` | A |  | Scale of the exponential spread of the persistence length above `HX_MIN_P_LEN`. |
| `HX_MIN_NMMER` |  |  | subunits | yes | Fewest subunits a filament needs to be kept. |
| `HX_MAX_TRIES` |  | `1000` |  |  | Placement attempts of the random build. |
| `A_BPROP` | unless `ACT_PATHS_FILE` |  |  | yes | Branching probability, `[0, 1]`. |
| `A_MAX_P_BRANCH` | unless `ACT_PATHS_FILE` |  |  | yes | Maximum branches per filament; `0` disables branching. |
| `ACT_OVER_TOL_INTER` |  | `0.0` | fraction |  | Allowed overlap with other filaments. |
| `ACT_OVER_TOL_VOI` |  | `0.0` | fraction |  | Allowed overlap against the volume of interest. |
| `ACT_PATHS_FILE` |  |  |  |  | VTK polydata of filament paths, relative to `folders.input`; absent, random chains. |

### `.flms`: `FLMS_TYPE = mt`

See [Configuration](configuration.md#filament-configuration-schemas).

| Key | Required | Default | Unit | 1.x | Meaning |
|---|---|---|---|---|---|
| `MT_DIMER_CODE` | yes |  |  |  | Registry code of the alpha/beta tubulin dimer. |
| `MT_MMER_ISO` | yes |  |  |  | Isosurface threshold of the dimer's footprint, on the `[0, 1]` normalised footprint. |
| `MT_SURF_DEC` |  | `0.9` |  |  | Polygon decimation ratio, `0`-`1`. |
| `MT_N_PF` | yes |  |  |  | Number of protofilaments, each in `[11, 16]`; scalar or `(lo, hi)`. |
| `MT_N_DIMERS` | yes |  |  |  | Dimers per protofilament; scalar or `(lo, hi)`. |
| `MT_MON_LEN` | yes |  | A |  | Monomer longitudinal length; the dimer step is twice it. |
| `MT_MON_WIDTH` | yes |  | A |  | Monomer lateral width; with `MT_N_PF` it sets the radius. |
| `MT_CURL_PROB` |  | `0.0` |  |  | Probability that a microtubule curls at all. |
| `MT_CURL_FRACTION` |  | `0.0` |  |  | Fraction of each protofilament's arc that is curled. |
| `MT_CURL_KAPPA` |  | `0.0` | 1/A |  | Curl magnitude. |
| `MT_CURL_RAMP_FRAC` |  | `0.5` |  |  | Ramp length as a fraction of the curled segment. |
| `MT_BEND_PROB` |  | `0.0` |  |  | Probability of a whole-lattice planar bend. |
| `MT_BEND_KAPPA` |  | `0.0` | 1/A |  | Bend curvature. |
| `MT_BEND_ONSET_FRAC` |  | `0.0` |  |  | Fraction of the nominal arc at which the bend ramp begins. |
| `MT_BEND_RAMP_FRAC` |  | `1.0` |  |  | Fraction of the nominal arc over which the curvature ramps up. |
| `MT_JITTER_TRANS` |  | `(0.5, 2.0)` | A |  | Per-dimer translation jitter standard deviation, drawn per microtubule. |
| `MT_JITTER_ROT` |  | `(0.5, 2.0)` | degrees |  | Per-dimer rotation jitter standard deviation, drawn per microtubule. |
| `MT_END_SPREAD` |  | `(0, 4)` | dimers |  | Plus-end raggedness. |
| `MT_HOLE_RATE` |  | `1.0` | per micron of axis |  | Expected lattice holes; `0` disables them. |
| `MT_HOLE_SIZE` |  | `((1, 2), (1, 3))` |  |  | Hole footprint `((pf_lo, pf_hi), (dimer_lo, dimer_hi))`. |
| `MT_OVER_TOL` |  | `0.0` | fraction, `[0, 1]` |  | Allowed overlap fraction. |
| `MT_MAX_TRIES` |  | `200` |  |  | Placement attempts before the builder stops. |
| `MT_DECORATIONS` |  |  |  |  | Outer-surface decoration species; absent, none. |
| `MT_LUMEN` |  |  |  |  | Luminal particles; absent, none. |

### `.tem`: the TEM simulation

Named by `render.tem`. *Required* names the `NOISE_MODE` values that need the key; the key of the other mode may stay in the file. An unknown key is an error.

See [Configuration](configuration.md#the-tem-file).

| Key | Required | Default | Unit | 1.x | Meaning |
|---|---|---|---|---|---|
| `TILT_ANGS_RG` | yes |  | degrees | yes | Tilt range, inclusive; equal bounds simulate a single view. |
| `TILT_ANGS_STEP` | yes |  | degrees | yes | Tilt step. |
| `NOISE_MODE` | yes |  |  |  | `physics` or `gaussian`. |
| `VOLTAGE_KV` | yes |  | kV |  | Acceleration voltage. |
| `CS_MM` | yes |  | mm |  | Spherical aberration. |
| `DEFOCUS_A` | yes |  | A |  | Defocus; positive is underfocus. |
| `AMPLITUDE_CONTRAST` | yes |  |  |  | Amplitude contrast, `[0, 1)`. |
| `MALIGN_MIN` | yes |  | pixels | yes |  |
| `MALIGN_MAX` | yes |  | pixels | yes | `0` disables misalignment. |
| `MALIGN_SG` | yes |  |  | yes |  |
| `DOSE_E_PER_A2` | `physics` |  | e/A^2 |  | Total dose over the tilt series. |
| `MEAN_FREE_PATH_NM` | `physics` |  | nm |  |  |
| `DQE` | `physics` |  |  |  | Detector quantum efficiency, at most `1`. |
| `MTF_SIGMA_PX` | `physics` |  | pixels |  | Sigma of the Gaussian MTF, applied before the Poisson counting. |
| `CONTRAST_DOSE_E_A2` | `physics` |  | e/A^2 |  | Amplitude e-folding dose of the frequency-independent contrast loss. |
| `CTF_B_FACTOR_A2` | `physics`, `gaussian` |  | A^2 |  | Static CTF envelope. |
| `DETECTOR_SNR` | `gaussian` |  |  | yes | Variance ratio; scalar or `[lo, hi]`. |
| `TILT_SCHEME` |  | `dose_symmetric` |  |  | `dose_symmetric`, `unidirectional` or `bidirectional`. |
| `PHASE_SHIFT_DEG` |  | `0` | degrees |  |  |
| `PHASE_CONTRAST_SCALE` |  | `1.0` |  |  | Multiplies the projected excess potential (`physics` only). |
| `TILT_OFFSET_DEG` |  | `0` | degrees |  | Specimen angle = stage angle minus this offset. |
| `TILT_ANGLE_JITTER_DEG` |  | `0` | degrees |  | Standard deviation of a per-view error of the specimen angle. |
| `EXPOSURE_FILTER` |  | `none` |  |  | `none` or `grant_grigorieff` (`physics` only). |
| `THICKNESS_WEDGE_NM_PER_UM` |  | `0` | nm per um |  | Magnitude of a linear ice wedge; scalar or `[lo, hi]`. |
| `THICKNESS_WEDGE_DIR_DEG` |  | `0` | degrees |  | Direction of the wedge in the specimen `xy` plane. |
| `THICKNESS_RIPPLE_SD_NM` |  | `0` | nm |  | Standard deviation of a smooth random ice ripple. |
| `THICKNESS_RIPPLE_LENGTH_NM` |  | `300` | nm |  | Half width of the ripple's autocorrelation. |
| `CTF_STRIP_COUNT` |  | `6` |  |  | Strips of the CTF; `1` applies one CTF to the whole image. |
| `CTF_STRIP_OVERLAP` |  | `3` | pixels |  |  |
| `RECON_RADIAL` |  | `(0.35, 0.035)` | cycles/pixel |  | `(cutoff, falloff)` of IMOD `tilt -RADIAL`. |
| `RECON_SIRT_ITERS` |  | `0` |  |  | `N > 0` adds `tilt -FakeSIRTiterations N`. |
| `RECON_CTF_FLIP` |  | `False` |  |  | Run IMOD `ctfphaseflip` on the stack before `tilt`. |
| `CTF_FLIP_DEFOCUS_TOL_NM` |  | `50` | nm |  | `ctfphaseflip -DefocusTol`. |
| `CTF_FLIP_INTERP_WIDTH_PX` |  | `15` | pixels |  | `ctfphaseflip -InterpolationWidth`. |
| `RECON_POST_FILTER` |  | `None` |  |  | Must be `None`: no post-filter is applied. |
| `BIN_FACTOR` |  | `1` |  |  | Reserved: accepted (an int, at least `1`) but not used. |

## Keys refused or with their own message

Keys that are not read in 2.0 and are not reported as unknown: each has its own error or warning, which names it. *1.x* as above.

| File | Key | 1.x | What happens |
|---|---|---|---|
| `.pns` | `MMER_SVOL` | yes | Error: the density comes from the template registry; `MMER_ID` is the registry code. |
| `.pms` | `MMER_SVOL` | yes | Error, as in a `.pns`. |
| `.pms` | `MMER_CENTER` | yes | Error on a lipid membrane; read only on the mesh path. |
| `.pms` | `MB_Z_HEIGHT` | yes | Ignored, with a warning, on a lipid membrane; read only on the mesh path. |
| `.mbs` | `MB_DEN_CF_RG` | yes | Error: no stage reads a membrane density profile. |
| `.mbs` | `MB_LAYER_S_RG` | yes | Error: no stage reads a membrane density profile. |
| `.flms` (`actin`) | `HX_MMER_RAD` | yes | Error; the message says what replaces the key. |
| `.flms` (`actin`) | `HX_PMER_L` | yes | Error; the message says what replaces the key. |
| `.flms` (`actin`) | `ACT_DIMER_MRC` |  | Error; the message says what replaces the key. |
| `.flms` (`actin`) | `ACT_BR_ANGLE` |  | Error; the message says what replaces the key. |
| `.flms` (`actin`) | `ACT_BR_OFFSET` |  | Error; the message says what replaces the key. |
| `.flms` (`actin`) | `ACT_MONOMER_MRC` |  | Error; the message says what replaces the key. |
| `.flms` (`actin`) | `ACT_ARP_MRC` |  | Error; the message says what replaces the key. |
| `.flms` (`actin`) | `ACT_PDB_TO_LOCAL` |  | Error; the message says what replaces the key. |
| `.flms` (`actin`) | `HX_DEN_CF_RG` | yes | Error; the message says what replaces the key. |
| `.flms` (`actin`) | `HX_HP_LEN` | yes | Error; the message says what replaces the key. |
| `.flms` (`actin`) | `HX_OVER_TOL` | yes | Error; the message says what replaces the key. |
| `.flms` (`actin`) | `ACT_LINK_LEN` |  | Error; the message says what replaces the key. |
| `.flms` (`actin`) | `HX_MZ_LEN_F` | yes | Error; the message says what replaces the key. |
| `.flms` (`actin`) | `ACT_BR_ANGLE_STD` |  | Error; the message says what replaces the key. |
| `.flms` (`mt`) | `MT_RAD` | yes | Error; the message says what replaces the key. |
| `.flms` (`mt`) | `MT_NUNITS` | yes | Error; the message says what replaces the key. |
| `.flms` (`mt`) | `MT_ST_HAND` |  | Error; the message says what replaces the key. |
| `.flms` (`mt`) | `MT_DIMER_MRC` |  | Error; the message says what replaces the key. |
| `.flms` (`mt`) | `MT_PDB_TO_LOCAL` |  | Error; the message says what replaces the key. |
| `.flms` (`mt`) | `HX_DEN_CF_RG` | yes | Error; the message says what replaces the key. |
| `.flms` (`mt`) | `MT_START` |  | Error; the message says what replaces the key. |
| `.flms` (`mt`) | `MT_ST_PITCH` |  | Error; the message says what replaces the key. |
