# Configuration

The pipeline is driven by a YAML file.
[Configuration keys](config_keys.md) lists every key it and the model
files accept, with whether it is required and its default.
An example is provided at `config/all_features.yaml`.
The top-level sections are:

```yaml
metadata:       # Version, date (informational).
folders:        # root, input, and output paths.
global:         # ntomos, seed.
sample:         # VOI shape, voxel size, membranes, filaments, pns, pms.
render:         # Render-stage settings: voxel size, outputs, device, TEM file.
```

All structural model files (`.mbs`, `.flms`, `.pns`, `.pms`)
referenced in the config are resolved relative to the
`folders.input` directory, which is itself relative to `folders.root`
(the directory `polnet` is started from when `root` is `null`).
Default models are included in `data/`.
The `.tem` file is named by `render.tem`.
A non-empty top-level `tem:` section stops `simulate` and `run`
when the sample stage starts, with an error that says to move it
under `render.tem`; `render` ignores it without a warning.

| Key | Description |
|-----|-------------|
| `folders.root` | Base directory of the run; `null` is the directory `polnet` is started from. |
| `folders.input` | Directory of the model files, relative to `root`. |
| `folders.output` | Directory the run writes to, relative to `root`, or absolute. See [output.md](output.md). |
| `global.ntomos` | Number of tomograms. |
| `global.seed` | Random seed; without it the run is not reproducible. See [Reproducibility](output.md#reproducibility). |
| `sample.voi_shape` | Size of the volume in voxels of `sample.v_size`, `[x, y, z]`. |
| `sample.voi_offset` | Margin in voxels, on each side of each axis, that is kept free of objects: with `voi_shape: [400, 400, 200]` and `voi_offset: [4, 4, 4]` the objects go into 392 x 392 x 192 voxels. |
| `sample.v_size` | Voxel size of the sample stage in A, used for placement and collisions. Write it with a decimal point (`10.0`). The render has its own, `render.v_size`. |
| `sample.membranes`, `filaments`, `pns`, `pms` | Lists of model files, placed in this order of stages and, within a stage, in the order listed. |

## Which keys are checked

An unknown key under `render:`, or in a `.tem` file, is an error: the
run stops with a message that names the key (under `render:`, with the
likely spelling when one is close). `polnet run` makes this check
before the sample stage.

In `folders:`, `global:` and `sample:`, and in the `.pns`, `.pms`,
`.mbs` and `.flms` files, a missing required key, such as
`sample.voi_shape`, stops the run with a one-line error; for a key of
a model file the error names the file. A key that is not known is
ignored, with a warning that names the file and the key:

```text
[10:15:02] WARNING: scene.yaml: unknown key(s) ignored in the 'global' section: sed (did you mean seed?). Check the spelling.
```

The run goes on, and the warning is given once per run. A misspelled
optional key therefore keeps its default: `sed: 42` in place of
`seed: 42` under `global:` leaves the seed unset, and the run is not
reproducible. The keys of the `metadata:` section are free and are not
checked.

Two exceptions in the `.mbs` files: an unknown `MB_LIPID_TILE*` key is
an error that names it, and so is an unknown `MB_LIPID_PACKING_*` key
while the lipid packing is on; with `MB_LIPID_PACKING = off` an unknown
`MB_LIPID_PACKING_*` key gives no warning, because those keys have no
effect then.

To check, look for `unknown key(s) ignored` in `polnet.log` in the
output folder. The line `Setting random seed to 42 for reproducibility.`
(in the log, or on the console with `-v`) gives the seed the run uses;
`Setting random seed to None` means that none was read.

## Render configuration (`render:`)

| Key | Default | Description |
|-----|---------|-------------|
| `v_size` | *(required)* | Render voxel size in A. Recommended 5–10 A; other values are accepted, but the simulated microscope physics is not reliable outside this range. |
| `outputs` | `[density]` | Subset of `density`, `labels`, `instances`, `mics`, `rec`. |
| `density_model` | `scattering` | The only value. Per-element electron scattering factor of Peng et al. (1996; see [Credits](credits.md#electron-scattering-factors)) under the resolution-anchored Gaussian; the volume is the electrostatic potential in volts. |
| `resolution_A` | `10.0` | Anchor resolution for the Gaussian kernel width. |
| `gaussian_sigma_factor` | `0.225` | `sigma_A = factor * resolution_A`. |
| `b_factor_A2` | `0.0` | Optional extra Debye-Waller damping, in A^2, on top of the resolution anchor; default off. |
| `ice_density_g_cm3` | `0.93` | Bulk ice density in g/cm^3; `0` disables the solvent entirely. |
| `ice_texture_amplitude` | `0.0` | Ice texture amplitude, as a fraction of the ice level; `0` disables it. |
| `ice_texture_length_A` | `3.0` | Ice texture correlation length in A. |
| `band_occupancy` | `core` | Solvent exclusion inside an atomistic lipid membrane's band `|d| <= d_max`: `core` (only `|d| <= band_core_A`; the head groups keep their atom-derived occupancy, with water in the gaps) or `full` (whole band; leaves the head groups without water, darker than ice, kept as a comparison mode). The label is the whole band in both modes. |
| `band_core_A` | `15.0` | Half-width of the hydrophobic core for `band_occupancy: core`, in A. |
| `band_core_fill` | `false` | Opt-in (the render-side pair of the lipid packing): what the lipid atoms leave empty in the band core `|d| <= band_core_A` is hydrocarbon, not vacuum. The core is floored at `V_hc`, the potential of liquid hydrocarbon at `band_core_fill_density_g_cm3` with the atoms' own scattering factors: each core voxel receives `V_hc * (1 - occ / occ_hc)` clipped to `[0, V_hc]`, `occ` being the atoms' smoothed van der Waals occupancy and `occ_hc` the continuum's own (0.70 at the default density), so a void gets `V_hc` and a core packed at the hydrocarbon's density gets nothing. The solvent exclusion, the labels, the head groups, the footprint of the lipids a membrane protein displaced (which holds ice) and everything outside the core are untouched; with `false` nothing is added, and a void in the core stays vacuum. Works with `supersample`: at `supersample > 1` the fill is evaluated on the fine grid and tapered and Fourier-cropped with the atoms and the ice. |
| `band_core_fill_density_g_cm3` | `0.72` | Density of that hydrocarbon continuum as CH2, in g/cm^3 (`V_hc` = 5.28 V with the hydrogens folded, 3.71 V without). The fill is a floor, so the default is the density of the core's least dense region, the terminal methyls at the mid-plane of the native CHARMM36 POPC bilayer (the conformer ensemble's 200 lipids re-wrapped into their 79.75 A NMRlipids box hold 0.0308 heavy atoms per A^3 over `|z| <= 2.5` A, 3.85 per 5 A voxel); the chain plateau is 0.87 and the core average 0.85 (4.56 per voxel; liquid hexadecane 0.77, the fluid methylene volume of Nagle & Tristram-Nagle 2000 0.83). At the mid-plane density a gap is filled to the darkest level a packed core shows and the head-core-head profile keeps its trough; at the core average (6.23 V) the whole core is floored at its plateau, above the band-edge peaks (6.6 V on the h4 sphere), and the bimodal profile is lost. |
| `label_occupancy` | `0.5` | Occupancy threshold a voxel must meet to be labelled; a lower value labels more voxels. |
| `fold_hydrogens` | `true` | Deposit each heavy atom's bonded hydrogens into the potential (an extra hydrogen scattering term at the heavy atom). The collision footprints never fold. |
| `device` | `auto` | `cpu`, `cuda`, `cuda:0,cuda:1`, or `auto` (every visible CUDA device). |
| `tile_budget_gb` | `4.0` | Per-tile memory budget in gigabytes. |
| `supersample` | `1` | Integer `>= 1`. Render each density tile on a grid `supersample` times finer per axis, taper and Fourier-crop it back to `v_size`; cost is `supersample^3` in time and tile count. See Supersampling below. |
| `supersample_taper` | `0.7` | Start of the isotropic raised-cosine taper, as a fraction of the coarse Nyquist; `1.0` is a brick-wall crop that seams the tiles (comparison only). Only used when `supersample > 1`. |
| `tem` | `None` | Path to a `.tem` file; required when `mics` or `rec` is requested. |

### Supersampling

Set `supersample: 2` whenever the render voxel is coarser than about
twice the kernel FWHM, that is above about 5 A with the default anchor
(`sigma_A = 2.25 A`).
Without it the nearest-voxel deposit folds structure above Nyquist into
the band, and at 10.8 A the zero-tilt power spectrum is four-fold
anisotropic (1.4 axis-over-diagonal near Nyquist, against 1.0 in real
data).
The atom density, the occupancy clamp and the ice fill are computed on
the fine grid, and the total density is band-limited and cropped before
the texture and the labels; outputs, file names and `v_size` do not
change, and the collision masks are never supersampled.
The cost is `supersample^3` in time and in tile count (the tile planner
divides the grid budget by `supersample^3`), and the tile halo grows by
`2.5 * v_size / (1 - supersample_taper)` A (11 voxels at 10.8 A and
`supersample: 2`, against 4 without supersampling).
`supersample: 2` is enough at 10.8 A; `3` costs 27x for no visible gain.
The render record carries both keys, and the MRC label gets
` s=<n> t=<taper>` when `supersample > 1`.

## The `.tem` file

A `.tem` file is plain `KEY = value` text
(`ast.literal_eval`, `#` comments),
loaded by `TEMFile.load` and checked by
`validate_tem_params`, which fills the optional keys with
their defaults and lower-cases `NOISE_MODE`.
A key required by the selected `NOISE_MODE` that is missing
raises `KeyError`; a key of the other mode may stay in the
file and is ignored, so switching mode is one edit; a key not
listed below raises `ValueError` naming it.
`data/in_tem/default.tem` ships every key, both modes.

**Required in every mode:**

| Key | Default | Unit |
|-----|---------|------|
| `TILT_ANGS_RG` | `(-60, 60)` | degrees, inclusive; equal bounds simulate a single view |
| `TILT_ANGS_STEP` | `3` | degrees |
| `NOISE_MODE` | `"physics"` | `"physics"` or `"gaussian"` |
| `VOLTAGE_KV` | `300` | kV |
| `CS_MM` | `2.7` | mm |
| `DEFOCUS_A` | `40000` | A, positive is underfocus |
| `AMPLITUDE_CONTRAST` | `0.07` | dimensionless, `[0, 1)` |
| `MALIGN_MIN` | `1` | pixels |
| `MALIGN_MAX` | `1.5` | pixels; `0` disables misalignment |
| `MALIGN_SG` | `6.4` | dimensionless (`n_sigma` divisor) |

**Required in `physics` mode:**

| Key | Default | Unit |
|-----|---------|------|
| `DOSE_E_PER_A2` | `120` | e/A^2, total over the tilt series |
| `MEAN_FREE_PATH_NM` | `350` | nm |
| `DQE` | `0.85` | dimensionless, at most `1` |
| `MTF_SIGMA_PX` | `0.6` | pixels; Gaussian MTF exp(-2 pi^2 sigma^2 k^2) in Fourier space, applied to the expected intensity before Poisson counting (blurred signal, white noise) |
| `CONTRAST_DOSE_E_A2` | `430` | e/A^2; amplitude e-folding dose of the frequency-independent contrast loss in the dose envelope exp(-dose/(2 Ne(k))) exp(-dose/D0), Ne the Grant and Grigorieff critical exposure |
| `CTF_B_FACTOR_A2` | `40` | A^2; static CTF envelope, also required in `gaussian` mode |

**Required in `gaussian` mode:**

| Key | Default | Unit |
|-----|---------|------|
| `DETECTOR_SNR` | `[1.0, 2.0]` | dimensionless variance ratio; scalar or `[lo, hi]` |
| `CTF_B_FACTOR_A2` | `40` | A^2 |

**Optional, with default:**

| Key | Default | Unit |
|-----|---------|------|
| `TILT_SCHEME` | `"dose_symmetric"` | `"dose_symmetric"` (0, then alternating +/- steps), `"unidirectional"` (`tilt_min` to `tilt_max`) or `"bidirectional"` (from zero down to `tilt_min`, then up to `tilt_max`) |
| `PHASE_SHIFT_DEG` | `0` | degrees |
| `PHASE_CONTRAST_SCALE` | `1.0` | dimensionless, positive; multiplies the projected excess potential before the phase object (`physics` mode only) |
| `TILT_OFFSET_DEG` | `0` | degrees, absolute value below `90`; the projection, the CTF tilt, the thickness term and the reconstruction's tilt file use the specimen angle `stage - TILT_OFFSET_DEG`; the scheme, the dose, the misalignment and the recorded `tilt_angles` keep the stage angle, and the record's `specimen_angles` holds the reconstruction angles |
| `TILT_ANGLE_JITTER_DEG` | `0` | degrees, at least `0` and below `10`; per-view normal error of the specimen angle used by the projection, the CTF tilt and the thickness term; the reconstruction's tilt file keeps the nominal specimen angles; the record adds `true_specimen_angles`; no generator draw when `0` |
| `THICKNESS_WEDGE_NM_PER_UM` | `0` | nm per um, at least `0`; magnitude of a linear ice wedge in the clean-ice count of `physics` mode; scalar or `[lo, hi]` drawn once per tomogram; see [Thickness map](#thickness-map) |
| `THICKNESS_WEDGE_DIR_DEG` | `0` | degrees, any value (reduced modulo `360`); direction of the wedge in the specimen `xy` plane, `0` along `+x` (across the tilt axis), `90` along `+y` (the tilt axis); scalar or `[lo, hi]` |
| `THICKNESS_RIPPLE_SD_NM` | `0` | nm, at least `0`; standard deviation of a smooth random ice ripple; scalar or `[lo, hi]` |
| `THICKNESS_RIPPLE_LENGTH_NM` | `300` | nm, above `0`; half width of the ripple's autocorrelation; scalar or `[lo, hi]` |
| `EXPOSURE_FILTER` | `"none"` | `"none"` or `"grant_grigorieff"`; `physics` mode only; applies to each counted view the dose-averaged exposure filter of frame alignment (Grant and Grigorieff 2015, 300 kV), over the view's dose interval in the acquisition order; signal and noise are filtered alike, so the Poisson floor falls with the dose; `signal_mics.mrc` is not filtered; the record adds `exposure_filter` with the per-view weights at Nyquist and at 1/30 A; see [Exposure filter](#exposure-filter) |
| `CTF_STRIP_COUNT` | `6` | count, at least `1`; `1` applies one CTF to the whole image |
| `CTF_STRIP_OVERLAP` | `3` | pixels, at least `0` |
| `RECON_RADIAL` | `(0.35, 0.035)` | cycles/pixel, `(cutoff, falloff)` with `0 < cutoff <= 0.5`, `falloff >= 0`; drives `tilt -RADIAL` (IMOD's default WBP filter) |
| `RECON_SIRT_ITERS` | `0` | count, at least `0`; `N > 0` adds `tilt -FakeSIRTiterations N` (`30` is the "SIRT-like" reconstruction) |
| `RECON_CTF_FLIP` | `False` | bool; run IMOD `ctfphaseflip` on the contrast stack before `tilt` |
| `CTF_FLIP_DEFOCUS_TOL_NM` | `50` | nm, positive int; `ctfphaseflip -DefocusTol` (IMOD `ctfcorrection.com` value) |
| `CTF_FLIP_INTERP_WIDTH_PX` | `15` | pixels, positive int; `ctfphaseflip -InterpolationWidth` (IMOD `ctfcorrection.com` value) |
| `RECON_POST_FILTER` | `None` | must be `None`: no post-filter is applied to the reconstruction |
| `BIN_FACTOR` | `1` | reserved: an int, at least `1`, is accepted but not used; the outputs are never binned |

### Exposure filter

Deposited tilt series come out of frame alignment
with the frames weighted by their accumulated dose
(the MotionCor2 exposure filter).
That lowers the high-frequency power of each view
and, because it acts on the recorded image,
its Poisson floor as well.
The damage envelope of the simulator (`CONTRAST_DOSE_E_A2`)
models the loss of signal only, so the simulated floor stays white.

`EXPOSURE_FILTER = "grant_grigorieff"` multiplies each counted view
in Fourier space by

    W(k) = 2 Nc(k) / (D_b - D_a)
           * (exp(-D_a / (2 Nc(k))) - exp(-D_b / (2 Nc(k))))

with `Nc(k) = 0.245 k^-1.665 + 2.81` e/A2 (`k` in 1/A)
and `D_a`, `D_b` the accumulated doses before and after the view
in the acquisition order of `TILT_SCHEME`
(`DOSE_E_PER_A2` split evenly over the views).
The voltage dependence of the original paper is ignored.
`gaussian` mode ignores the key.

### Thickness map

In `physics` mode the clean-ice count of a view can follow
a map of the ice thickness instead of the render record's one number:
`T(x, y) = T_slab + W(x, y) + R(x, y)`,
in the specimen frame.
`W` is a linear wedge and `R` a smooth random ripple,
both zero-mean over the box,
so the mean count of a view stays the scalar one
up to a term below one part in a thousand for a 20 nm ripple.
Each view samples the map along its own rays,
`L(u, y) = T(u / cos(theta), y) / cos(theta)`,
with `theta` the true specimen angle;
columns beyond the box at high tilt take the edge value.
The map is amplitude only:
the contrast, the CTF, the dose envelope and the projection
do not see it, and `gaussian` mode ignores the four keys.
The stack is normalised before IMOD by the per-view mean of the count,
not by the count field, so the reconstruction receives the ramp.
A map whose minimum falls below `0.2` of the slab
is refused at acquisition time, with the minimum in the message.
The keys are in nm: a log-count gradient measured on a real stack
becomes a wedge through the `.tem` file's own `MEAN_FREE_PATH_NM`.
With the defaults the stack is bit-identical to one without the keys.
The record gains a `thickness_map` entry
with the resolved values, the field minimum, maximum and mean in A,
and the mean count of each view.

## Filament configuration schemas

Each `.flms` file is a plain `key = value` text file
(values are parsed with `ast.literal_eval`;
lines starting with `#` and inline `#` comments are ignored).
The `FLMS_TYPE` key selects the generator:

- `FLMS_TYPE = mt` — microtubule (whole-lattice, see
  [`data/in_flms/mt.flms`](../../data/in_flms/mt.flms)).
- `FLMS_TYPE = actin` — actin filament, optionally branched
  (see [`data/in_flms/actin.flms`](../../data/in_flms/actin.flms)).

**Microtubule keys (`FLMS_TYPE = mt`):**

| Key | Required | Description |
|-----|:---:|-------------|
| `MT_DIMER_CODE` | ✓ | Template registry code for the α/β tubulin dimer (see [Templates](templates.md)). The template's local frame is the full dimer, centroid-centered, with axes `+x` radial, `+y` tangential, `+z` along the protofilament. Shipped default `6dpv_dimer_tails`: one dimer cut from a patch of the 6DPV lattice, frame derived from its neighbours in the patch (`6dpv_dimer`), plus one representative conformer of the disordered C-terminal tails (alpha 438-451, beta 427-445 by `label_seq`) grown onto it, which restores density the cryo-EM reconstruction does not resolve. `6dpv_dimer` remains available as a tail-less alternative. |
| `MT_MMER_ISO` | ✓ | Isosurface threshold used to extract the VTK stamping surface, on the `[0, 1]` normalised footprint. |
| `MT_SURF_DEC` |   | VTK polygon decimation ratio, `0`–`1` (default `0.9`). |
| `MT_N_PF` | ✓ | Number of protofilaments. Accepts a scalar or `(lo, hi)` range sampled uniformly per MT; each value must lie in `[11, 16]`. |
| `MT_MON_LEN` | ✓ | Monomer longitudinal length `a` in A. Scalar only. Measured value 40.9 (6DPV, 7SJ7); the dimer step is 2a. |
| `MT_MON_WIDTH` | ✓ | Monomer lateral width `w` in A. Scalar only. The cylinder radius is emergent: `r = w / (2·sin(π/N))`. Measured value 53.2 (6DPV, neighbour chord 53.26 A, circle-implied 53.14 A). |
| `MT_N_DIMERS` | ✓ | Dimers per protofilament. Accepts a scalar or `(lo, hi)` range sampled uniformly per MT; all PFs of a given MT share the drawn value. Axial length is `MT_N_DIMERS · 2 · MT_MON_LEN`. |
| `MT_CURL_PROB` |   | Bernoulli probability in `[0, 1]` that an MT exhibits "banana-peel" curl at all (default `0.0`). |
| `MT_CURL_FRACTION` |   | Fraction of each PF's arc that is curled, scalar or `(lo, hi)` in `[0, 1]` (default `0.0`). `onset_arc = (1 − f) · total_arc`. |
| `MT_CURL_KAPPA` |   | Curl magnitude `kappa_max` in 1/A, scalar or `(lo, hi) ≥ 0` (default `0.0`). |
| `MT_CURL_RAMP_FRAC` |   | Ramp length as a fraction of the curled segment, scalar or `(lo, hi)` in `[0, 1]` (default `0.5`). |
| `MT_BEND_PROB` |   | Bernoulli probability in `[0, 1]` that an MT exhibits a whole-lattice planar bend (default `0.0`). Independent of `MT_CURL_PROB`. |
| `MT_BEND_KAPPA` |   | Bend curvature `kappa_max` in 1/A, scalar or `(lo, hi) ≥ 0` (default `0.0`); `1e-4` is a radius of curvature of 10 000 A. The bend direction is a per-MT uniform azimuth. |
| `MT_BEND_ONSET_FRAC` |   | Fraction of the nominal MT arc (the drawn `MT_N_DIMERS` length, before the `MT_END_SPREAD` shortfalls) at which the bend ramp begins, scalar or `(lo, hi)` in `[0, 1]` (default `0.0`, bends from the base). |
| `MT_BEND_RAMP_FRAC` |   | Fraction of the nominal MT arc over which the curvature ramps from 0 to `kappa_max`, scalar or `(lo, hi)` in `[0, 1]` (default `1.0`, a full-length smooth ramp). |
| `MT_JITTER_TRANS` |   | Per-dimer translation jitter standard deviation in A, scalar or `(lo, hi) ≥ 0` drawn once per MT (default `(0.5, 2.0)`); `(0, 0)` disables. |
| `MT_JITTER_ROT` |   | Per-dimer rotation jitter standard deviation in degrees about a random axis, scalar or `(lo, hi) ≥ 0` drawn once per MT (default `(0.5, 2.0)`); `(0, 0)` disables. |
| `MT_END_SPREAD` |   | Plus-end raggedness: a spread is drawn per MT from this int range (`≥ 0`), then each PF loses `randint(0, spread)` dimers at the plus end, never below one (default `(0, 4)`); `(0, 0)` gives blunt ends. |
| `MT_HOLE_RATE` |   | Expected lattice holes per micron of MT axis, `≥ 0` (default `1.0`); `0` disables. |
| `MT_HOLE_SIZE` |   | Hole footprint as `((pf_lo, pf_hi), (dimer_lo, dimer_hi))`, ints `≥ 1` (default `((1, 2), (1, 3))`); a hole wraps in the PF index and is clipped at the ends. |
| `MT_DECORATIONS` |   | Outer-surface decoration species, a tuple of per-species dicts (default `()`, no species). Each dict: `code` (registry template code, dimer frame), `site` (`"dimer"`, every lattice dimer, or `"vertex"`, the vertex shared with the next protofilament and the next dimer, seam and plus-end excluded), `prob` (Bernoulli probability `[0, 1]` that a given MT carries the species at all), `coverage` (`(lo, hi)` stationary occupancy, both in `[0, 1]`, zero-inclusive so a species can be drawn absent from a given MT even after `prob` passes), `run` (`(lo, hi)` mean run length in sites, `≥ 1`), and `gradient_A` (optional axial decay length in A towards the plus end; key absent or `None` means uniform occupancy, since a literal `inf` cannot appear in a `.flms` file). A dict's value may span several lines inside its brackets; the parser waits for the brackets to balance. |
| `MT_LUMEN` |   | Luminal particles, one dict (default absent, no particles). Keys: `codes` (tuple of registry template codes, any frame), `prob` (Bernoulli probability `[0, 1]` that a given MT carries luminal particles at all), `density` (`(lo, hi)` particles per 1000 A of axis, both `≥ 0`), and `min_gap_A` (centre-to-centre floor between particles, A, `≥ 0`). Each code placed is an entity of the motif table, with its own label in the label volume (its entry in the label registry, which the motif table carries in its Parquet metadata under `polnet.label_registry`: `type` `filament`, `code` the template code); `8` (`mt_lumen`) is the value of these particles in the `Type` array of `*_poly_den.vtp`, not a label (see [Output](output.md#sample-stage-polnet-simulate)). |
| `HX_PMER_OCC` | ✓ | Target occupancy as a percent of VOI volume. Accepts a scalar or `(lo, hi)` range sampled per build. |
| `MT_OVER_TOL` |   | Allowed overlap fraction, `[0, 1]` (default `0`). |
| `MT_MAX_TRIES` |   | Max placement attempts before the builder stops (default `200`). |

> **Per-MT sampling:** all range-valued keys are drawn fresh
> per placement attempt in `NetMT.build_network`.
> A single `PFCurl` is shared across every protofilament of a
> given MT;
> curl variation is between MTs, not within one.
> The whole-MT bend is likewise drawn once per MT from its own
> Bernoulli draw, independent of the curl draw, and the entire
> MT shares that single bend.
> The jitter standard deviations
> (`MT_JITTER_TRANS`, `MT_JITTER_ROT`) are also drawn per MT;
> each dimer then draws its own perturbation.
> The plus-end spread (`MT_END_SPREAD`) and the holes
> (`MT_HOLE_RATE`, `MT_HOLE_SIZE`) are likewise drawn per MT;
> the curl onset is then measured on each PF's own length.
> Once every MT of the build is placed, each
> `MT_DECORATIONS` species draws its own Bernoulli, coverage and
> run length per MT in turn, and, after that MT's decoration
> species, `MT_LUMEN` (when configured) draws its own per-MT
> Bernoulli and `density` in turn too.

> **Luminal particles of the shipped files:**
> `mt.flms` and `mt_short.flms` name four solid complexes
> of 212 to 364 kDa in `codes`:
> `pdb_1dgf`, `pdb_7jws`, `pdb_5uqc` and `pdb_1ohh`
> (see the [molecules table](molecules_table.md)).
> They are stand-ins chosen by mass,
> not proteins identified in the lumen.
> `density` is the density drawn, not the density placed:
> a candidate that collides with the wall of its microtubule
> or with an earlier particle is dropped and not drawn again.
> Measured on `mt.flms` at 10 A, with `prob` 1.0
> and 4 particles drawn per 1000 A
> (8 scenes per protofilament number, 150 to 228 particles in each group),
> the share of the drawn particles that is placed
> is 0.67 to 0.70 at 12 to 16 protofilaments and 0.42 at 11.
> At 11 protofilaments the lumen is narrower than every one of the four,
> which are then posed on the axis,
> and F1-ATPase (`pdb_1ohh`) rarely clears the wall:
> alone it is placed at 0.11 of the density drawn,
> against 0.53 to 0.61 for each of the other three.
> For a lumen that is filled at 11 protofilaments too,
> name smaller templates in `codes`
> (for example `pdb_3qm1`, `pdb_1s3x`, `pdb_3h84` and `pdb_3gl1`,
> 31 to 85 kDa, placed at 0.69 to 0.77 from 11 to 16 protofilaments).

> **Rejected keys:** `.flms` files carrying
> `MT_RAD`, `MT_NUNITS`, `MT_ST_HAND`, `MT_DIMER_MRC`,
> `MT_PDB_TO_LOCAL`, `MT_START` or `MT_ST_PITCH` are
> rejected at load time —
> the MT radius is emergent from `MT_MON_WIDTH` and
> `MT_N_PF`,
> the start number is derived from `MT_N_PF`
> (`MT_START`),
> supertwist handedness and pitch are derived from
> `MT_N_PF` by the lattice-closure rule
> (`MT_ST_PITCH`),
> the dimer density is a registry code (`MT_DIMER_CODE`),
> and an orientation fix belongs in the registry's
> `local_frame`.
> `HX_DEN_CF_RG` is also rejected:
> the sample stage builds no density volume.

**Actin keys (`FLMS_TYPE = actin`):** the repeat unit is a
PDB-derived density for a single actin subunit (not
spheres).
Density keys `ACT_MONOMER_CODE`, `ACT_MMER_ISO`,
`ACT_SURF_DEC` (registry codes and conventions as the
`MT_*` dimer keys — see [Templates](templates.md)).
Geometry `HX_MZ_LEN` (axial rise per subunit, ~27.8 A),
`ACT_TWIST_DEG` (signed twist per subunit, -166.62°;
the azimuth step and the axial period
are derived from it, not configured).
The centreline itself is a worm-like chain,
stepped once per subunit by `HX_MZ_LEN`,
with persistence length `HX_MIN_P_LEN`, in A;
with `HX_P_LEN_SCALE` > 0 (optional, default 0)
each filament draws `HX_MIN_P_LEN + Exp(HX_P_LEN_SCALE)` instead.
Network `HX_PMER_OCC`, `HX_MIN_P_LEN`, `ACT_OVER_TOL_INTER`,
`ACT_OVER_TOL_VOI`, `HX_MIN_NMMER`,
`HX_MAX_TRIES` (optional, default 1000, at least 1:
the placement attempts of the random build,
which stops there even if `HX_PMER_OCC` is not reached;
raise it for a large or dense box).
Branching `A_BPROP`, `A_MAX_P_BRANCH`, `ACT_ARP_TILT_STD_DEG`.
The Arp2/3 branch-junction density is its own registry
code, `ACT_ARP_CODE`, with `ACT_ARP_MMER_ISO` /
`ACT_ARP_SURF_DEC`;
the branch angle, seed offset and assembly pose are fitted
from PDB 7TPT and are not configurable.
See
[`data/in_flms/actin.flms`](../../data/in_flms/actin.flms)
for the annotated example;
the arguments are documented in the class docstring of
`NetHelixFiberB` in `src/polnet/sample/filaments/actin/network.py`.

**Actin along imported paths (`ACT_PATHS_FILE`).**
Instead of drawing worm-like chains from random seeds,
the generator can place one filament along each line
of a VTK polydata (`.vtp`),
for instance traces deposited with a tomogram.
The key is a path relative to the config's `input` folder
(or an absolute one).
The file holds one line cell per filament,
points in A in the sample box frame
(x, y, z as the VOI axes);
the generator applies no flip, scale or offset.
An optional point-data array `trace_id` is copied to the record.
Each line is resampled by arc length at `HX_MZ_LEN`
(the last partial step is dropped),
subunit `k` sits on resampled point `k`,
and the helical phase is continuous along the path.
A subunit that overlaps another filament or leaves the VOI is skipped
and the next one is tried,
so a filament does not end at the first crossing.
`A_BPROP` and `A_MAX_P_BRANCH` must be 0 or absent
(the traces carry no branch markers),
`HX_PMER_OCC` is accepted and ignored with a warning
(every path is placed),
and `HX_MIN_P_LEN` is still required but sizes nothing here.
Filaments with fewer than `HX_MIN_NMMER` placed subunits are discarded.
The summary of the build
(`paths_file`, `n_paths`, `n_placed`, `n_discarded_short`,
`n_skipped_inter`, `n_skipped_voi`, `occupancy_percent`, `trace_ids`)
is written under the key `actin_paths`
of the actin entry in the motif table's label registry.

> **Actin's overlap tolerance is split into three tests.**
> A subunit spans ~72 A along the axis but the step is
> 27.8 A, so consecutive units of the same fiber
> interdigitate. The intra-filament fraction is therefore
> DERIVED, not configured: the factory measures it from
> the template at build time (stamping neighbours one to
> three helical steps behind a candidate, measuring the
> largest vertex fraction found inside it, and adding one
> vertex's margin), and uses that floor directly, so a
> build cannot be silently emptied.
> The other two fractions, against other filaments
> (`ACT_OVER_TOL_INTER`) and against the volume of
> interest (`ACT_OVER_TOL_VOI`), are separate, optional
> keys and both default to 0.

> **Rejected keys:** `.flms` files carrying
> `HX_MMER_RAD` or `HX_PMER_L` (a two-sphere fiber
> unit), `ACT_DIMER_MRC` (a short-pitch dimer
> tile, which would tile at half the correct rise),
> `ACT_MONOMER_MRC` / `ACT_ARP_MRC` / `ACT_PDB_TO_LOCAL`
> (the registry codes and frames hold them),
> `ACT_BR_ANGLE` / `ACT_BR_OFFSET` (the branch geometry
> comes from the 7TPT fit), `HX_HP_LEN` (the axial period
> is derived from `ACT_TWIST_DEG`),
> `HX_OVER_TOL` (the three overlap tests each have their
> own fraction), `ACT_LINK_LEN` (the step is the rise
> itself), `HX_MZ_LEN_F` (the centreline is a worm-like chain),
> or `HX_DEN_CF_RG` (the sample stage builds no density
> volume) are rejected at load time —
> the actin repeat unit is a single-subunit density loaded
> via `ACT_MONOMER_CODE` and the chain step is set directly
> by `HX_MZ_LEN`.

> **Atomistic lipid membranes:** `MB_TYPE = lipid_sphere` (see
> [`data/in_mbs/vesicle_r100.mbs`](../../data/in_mbs/vesicle_r100.mbs))
> is handled by the lipid adapter `sample/membranes/lipids.py`, not
> by `MbFactory`: an analytic sphere (`MB_CENTER_A`, `MB_RADIUS_A`) is
> populated with the conformer ensemble named by `MB_LIPID_CODE` /
> `MB_LIPID_N_CONFORMERS` (registry templates, see [Templates](templates.md))
> and `MB_LIPID_ENSEMBLE` (the ensemble PDB under
> `data/templates/membranes/`), with the placement parameters
> `MB_LIPID_OFFSET_A`, `MB_LIPID_DEPTH_A`, `MB_LIPID_AREA_A2`. The
> lipid engine lives in-tree under `sample/membranes/` and needs no
> extra package. The generator's shape
> field is turned into the signed distance field the placement samples
> (marching cubes at level 0, midpoint subdivision to `MB_LIPID_MESH_EDGE_A`
> = 2 A, nearest sub-triangle centroid, saturated at `MB_LIPID_MESH_BOUND_A`
> = 60 A) on the CPU, or, with **`MB_LIPID_FIELD_BACKEND`** = `gpu` or
> `auto` (absent, it follows `MB_LIPID_PACKING_BACKEND`, `auto` by default,
> so a packed membrane builds its field where it packs: `auto` is the GPU
> when Warp and a CUDA device answer the probe, the CPU otherwise; a
> membrane in the comparison mode, `MB_LIPID_PACKING = off`, keeps the CPU
> field unless a backend is named), on the first CUDA device through
> Warp (`sample/membranes/field_gpu.py`, same optional dependency as the
> packing's GPU backend): **the same field bit for bit** -- the same mesh,
> the subdivision and the exact nearest-centroid search over a float64
> hash grid with the CPU's own roundings (no fused multiply-adds) -- so
> the placement, the parquet rows, the band `.mrc` and the sidecar are
> those of the CPU route, and the sidecar's `construction` block records
> `backend` only when the GPU was asked for (`gpu`, or `cpu` after a
> fall-back). Both routes settle the 84-94 % of nodes farther than the
> bound from the surface -- whose answer is the saturated value -- from a
> dilated coarse occupancy mask of the centroids, without a query (the
> same mask on both routes, as Warp kernels on the GPU), and search only
> the shell: the CPU with `cKDTree.query` under an upper bound, 350^3 (a
> 1 M-lipid sphere) in 72 s and 550^3 (2.7 M) in 197 s on 24 threads.
> Measured on the RTX 5090 against the CPU field node by node: identical
> on every node. With one engine for the whole grid (a `budget_bytes`
> argument of `mesh_signed_distance_field_gpu` that holds it), 350^3
> takes 4.3 s and 550^3 12.6 s, with 4.0 / 10.5 GB of device memory
> released afterwards and a host peak of 2.4 / 7.0 GiB; end to end with
> it and both packing steps on the GPU, 1 M lipids take 6 min 1 s and
> 2.7 M 16 min 17 s.
> With the default budget, which the pipeline uses (no `.mbs` key sets
> it), the GPU route never holds the whole surface on the device: it
> builds the field **by slabs** along the grid's longest axis
> (`sample/membranes/tiling.py`, `distance_field_by_slabs`), as few as
> keep each slab's engine within 4 GiB of device memory -- the
> mid-surface meshed piece by piece in the grid's own indices (the whole
> grid's triangles, bit for bit), every slab's hash grid holding only the
> centroids within reach of its nodes, the field assembled on the host --
> the same field bit for bit; a field that fits is one slab, the whole
> grid (350^3: one slab). 550^3 takes 3 slabs, 3.8 GiB against 9.9 GiB
> with one engine, in 15.0 s against 13.3 s. At the 1000 x 1000 x 500
> tomogram scale (5 x 10^8 nodes, 425 M centroids) one engine for the
> whole field takes 22.7 GiB of the device for its hash grid (23.3 GiB
> with the process's context), beyond a 24 GB card, and 40 s; by slabs
> the field takes 9 slabs of at most 3.7 GiB (4.3-4.7 GiB for the
> process), in 42 s.
> Falls back to the CPU with a warning when Warp, a CUDA device or a
> kernel for its architecture is missing, or should the device fail
> mid-way.

> **Lipid packing (the default):** every atomistic membrane is packed
> (`sample/membranes/packing.py`; `MB_LIPID_PACKING` absent, `True` or
> `on`). **`MB_LIPID_PACKING = off`** is the *comparison mode*: the plain
> placement (one random conformer and azimuth per site, no steric check),
> with its motif table, band `.mrc`, VTP and sidecar; it is the reference
> for comparing packed and unpacked output
> (`config/proteoliposome_scene_unpacked.yaml` against
> `config/proteoliposome_scene.yaml`; with the same seed the filaments and
> the proteins of the two runs differ too, because the random stream that
> places them changes, so compare the lipids). Packed, each site keeps the lowest-overlap of
> `MB_LIPID_PACKING_K` (100) candidate conformer-azimuth pairs drawn from
> the same seeded streams, scored against the lipids already placed within
> `MB_LIPID_PACKING_CONTEXT_A` (45 A); the bilayer is then relaxed as rigid
> bodies — spin, tilt bounded by `MB_LIPID_PACKING_TILT_MAX_DEG` (20),
> lateral slide with the phosphorus re-projected onto `d = ±MB_LIPID_OFFSET_A`
> by Newton steps on the distance field, and up to `MB_LIPID_PACKING_NORMAL_A`
> (2 A; `0` pins the phosphorus exactly) along the normal under a harmonic
> restraint — against a harmonic repulsion between heavy atoms of different
> lipids whose cut-off follows `MB_LIPID_PACKING_SCHEDULE`
> (`((4.0, 60), (3.5, 60), (3.0, 180))`: cut-off in A, iterations), with a
> conformer-swap sweep over the worst `MB_LIPID_PACKING_SWAP_FRAC` (0.15) of
> the lipids every `MB_LIPID_PACKING_SWAP_EVERY` (30; `0` disables)
> iterations; the swap candidates are coloured into independent sets
> (anchors too far apart to touch or see each other) scored on a pool of
> threads, a set seeing the state left by the previous ones, each
> candidate's poses pruned by an exact lower bound before the full score.
> `MB_LIPID_PACKING_WORKERS` (`-1`, every core) sets the thread count of
> the pair search and of the sweeps; lower it to share a machine, it
> changes the wall time only. `MB_LIPID_PACKING_SWAP_BATCH` (24) is read
> only by the GPU backend's `batches` sweep scheme.
> `MB_LIPID_PACKING_BACKEND` (`auto`) picks the backend of both packing
> steps. `auto`, the default, is `gpu` when Warp and a CUDA device answer
> a probe kernel and `cpu` otherwise, resolved once when the `.mbs` is read
> (the record's `params.backend` is the resolved one; the packed rows
> depend on the backend that ran, so a study fixes it -- the invariants
> below hold on both). `gpu` runs the selection in context (the sites scored level by
> level of their dependency order, so every site sees the context the
> CPU's sequence gives it and the choices are the CPU's own, bit for bit)
> and the whole relaxation -- pair forces over a hash grid, pose update,
> conformer swaps, statistics -- as NVIDIA Warp kernels on the first CUDA
> device
> (`sample/membranes/packing_gpu.py`; optional dependency, `pip install
> polnet[gpu]`, imported only then), falling back to the CPU with a warning
> when Warp, a CUDA device or a kernel for its architecture is missing; the
> record says which one ran (`backend_used`), how the sweeps grouped
> their candidates (`swap_scheme`: `colouring`, independent sets of
> candidates applied set by set, on both backends) and which backend chose
> the conformers
> (`selection_backend_used`). The relaxation's GPU bits are not the CPU
> bits (float32 pair arithmetic, its own sweep batching) but a run is
> deterministic for a seed, and the packing
> statistics (heavy atoms within 2 A, tilt, phosphate-to-phosphate
> distance D_PP) hold (r = 200 A and r = 100 A vesicles over five seeds); measured
> on the RTX 5090 against the CPU backend, the packing of the r = 200 A
> vesicle takes 4 s against 122, of 1 M lipids 114 s against 2.3 h, of
> 2.7 M 241 s against 6.5 h
> (about 8 GB of device memory per million lipids, 22.5 GB at 2.7 M on a
> 32 GB card: hence the GPU default of the cap below), and the selection
> in context of 1 M lipids 50 s against 42 min, of 2.7 M
> 136 s against 1 h 54 min (15 GB of device memory
> at 2.7 M, released before the relaxation). No random
> draw beyond the placement's own: the packed membrane is a deterministic
> function of `global.seed`; the scene file written is
> what reproduces a run. The count per
> leaflet, the area per lipid and the motif-table schema are those of the
> plain placement;
> the quaternion and the conformer index of each row are the packed ones.
> Two of the placement's idealisations are relaxed and recorded: the
> head-tail axis is within the tilt bound of `grad d` instead of on it
> (the MD reference tilts 23° on average), and the phosphorus may sit
> within the normal bound of its level set (the MD phosphate plane is
> 2.2 A rough), each leaflet's mean depth being recentred on the level
> set afterwards so D_PP keeps the species' value. The label-registry
> entry's `lipid` block carries a
> `packing` record (`params`, `before` / `after` statistics: heavy atoms
> within 2 / 3 A of another lipid, tilt mean / p95 / max, phosphorus depth
> sd / max, slide, conformer changes, iterations; the wall time goes to the
> log only, so two runs of one seed write one parquet; `applied =
> False` with a `reason` when the membrane exceeds
> `MB_LIPID_PACKING_MAX_LIPIDS`, whose default is the backend's that runs:
> 100 000 on the CPU -- about 3 ms per lipid for the selection and 8 ms
> per lipid for the relaxation on 12 cores -- and 3 000 000 on the GPU;
> `0` lifts the cap; the cap applied is recorded as `max_lipids_applied`).
> Measured on the r = 200 A
> vesicle (`config/proteoliposome_scene.yaml` vs the comparison mode
> `config/proteoliposome_scene_unpacked.yaml`): heavy
> atoms within 2 A of another lipid 0.4 % packed against 30.8 %
> unpacked, within 3 A 20 % against 58 %, heavy atoms per 5 A voxel at
> most 15 against 26.
> The packed band envelope is ~3 A wider (tilted heads).

> **Placement by blocks (tiling):** a tomogram-scale membrane (25 M
> lipids at 1000 x 1000 x 500 voxels) does not fit the GPU packing whole
> (~8 GB of device memory per million lipids, a 16 GB field with its
> gradient) nor the Poisson sampler's candidate graph (5 GB of host
> memory per million). **`MB_LIPID_TILING`** (`auto`) places such a
> membrane **by blocks** (`sample/membranes/tiling.py`, `tiled.py`): the
> VOI is cut into slabs along its longest axis, each with a 60 A halo
> (**`MB_LIPID_TILE_HALO_A`**; two lipids interact when their anchors are
> within `2 reach + r_c` = 55 A, the selection looks within 45 A), of
> about **`MB_LIPID_TILE_LIPIDS`** (2 500 000) own lipids each, along
> **`MB_LIPID_TILE_AXIS`** (`auto` = the longest; `x`, `y` or `z`). The
> Poisson-disk sampling runs slab by slab with the previous slab's points
> as a fixed prefix (the seams are sampled as the interior: points per
> slab at the slab's area exactly, nearest neighbours across a seam as
> inside); the selection in context runs slab by slab with the earlier
> slabs' lipids as fixed context, which is the production sequence on the
> block-major list of sites **bit for bit**: the slab-major list, the
> sites within **`MB_LIPID_TILE_SEAM_DITHER`** (60 A; `0` = off) of a
> seam first dealt at random to the slab below or above it -- the chance
> of the slab above ramping linearly from 0 at 60 A below the seam to 1
> at 60 A above -- and listed in a random order within each slab, each
> slab's context window widened by the dither's width (the seam dither:
> in slab-major order the side of a seam facing the slab already placed
> is chosen against more of its neighbours and ends more overlapped;
> dealt, both sides are chosen as the interior is; measured on the 1 M sphere in 4 slabs,
> the heavy atoms within 2 A in the first 10 A above a seam exceed those
> below by 29 % of the interior's after the selection and by 18-20 %
> after the packing with `MB_LIPID_TILE_SEAM_DITHER = 0`, and differ
> from them by -0.7 +/- 0.7 % and -0.8 / -0.3 +/- 2.1 % with the default
> 60 A, the conformers at the seams as inside, with the same packing
> statistics and cost at both settings); the rigid relaxation runs as a
> Gauss-Seidel sweep over the slabs in rounds of
> **`MB_LIPID_TILE_ROUND_ITERATIONS`** (20) iterations, each block's own
> lipids moving against the neighbours' lipids in its halo frozen as they
> stand, refreshed every round (with one round per stage the first 10 A
> about a seam end 12 % more overlapped than the interior; with rounds of
> 20 the seam profile is flat within its noise), the blocks of a round in
> the **`MB_LIPID_TILE_ORDER`** (`sequential`): `sequential` runs them in
> plan order (a block sees its lower neighbour as moved this round, its
> upper one as moved last round), `redblack` runs the even blocks, then
> the odd ones (a block sees both neighbours as moved by the other
> colour, so the blocks of a colour are independent of one another -- the
> order several devices would run them in; a phase whose blocks hold one
> another's lipids as ghosts, which a slab thicker than its halo never
> does, runs in series and is recorded; measured on plain spheres of 100 k
> and 1 M lipids in 4 and 8 slabs, red-black packs the seams as the
> sequential order does -- no peak in the first strata, the two orders
> within their noise stratum by stratum, the same packing statistics and cost),
> optionally a seam pass of
> **`MB_LIPID_TILE_SEAM_ITERATIONS`** (0 = off)
> iterations at the last cut-off over strips of `+/-`
> **`MB_LIPID_TILE_SEAM_HALF_WIDTH_A`** (100) about every seam with both
> sides live, then the leaflets recentred on the membrane's mean depths. `auto` tiles only a GPU-packed membrane whose
> estimated count (the leaflets' areas over the area per lipid) exceeds
> the packing cap (`MB_LIPID_PACKING_MAX_LIPIDS`, 3 000 000 on the GPU);
> `on` always tiles (needs the GPU packing: `MB_LIPID_PACKING` on with
> `MB_LIPID_PACKING_BACKEND = gpu`, or `auto` -- the default -- on a
> machine with a usable device); `off` never does. Within the cap or
> `off`, the global path runs unchanged, byte for byte. The label-registry
> entry's `lipid` block carries a `tiling` record: the plan (`axis`,
> `halo_a`, `n_blocks`, the blocks' own and ghost counts), the seam
> dither (`seam_dither`: the width applied, clipped to half the thinnest
> slab, and per leaflet the sites within it of a seam and those dealt to
> the slab they do not lie in), the per-stage
> energies, the `order` and the phases it ran in series
> (`colour_conflicts`), the seam pass and the **seam profile** -- the packed lipids'
> overlap, tilt and depth statistics in strata of distance to the nearest
> seam (0-10, 10-20, 20-30, 30-45, 45-60, 60-90, 90-150, > 150 A), the
> test that the seams are packed as the interior (wall times and device
> memory go to the log only). Measured on the 100 k sphere (4 slabs) the
> tiled run matches the global one on the packing statistics (heavy atoms
> within 2 A 0.39 % both, tilt mean 9.5 vs 9.5°, D_PP 39.10 both).

> **Membrane schema:** `.mbs` files carry no
> density profile;
> `MB_DEN_CF_RG` and `MB_LAYER_S_RG` are rejected at load
> time —
> the shape generators keep only the mask thickness `MB_THICK_RG`;
> the bilayer itself is the placed lipid ensemble.

## Membrane shape keys (`.mbs`)

The four shape generators, selected by `MB_TYPE` (`sphere`,
`ellipsoid`, `toroid`, `curvatubes`), read the keys below (see the
annotated file
[`data/in_mbs/curvatubes.mbs`](../../data/in_mbs/curvatubes.mbs)).
Every key is optional and takes the default shown.

| Key | Default | Unit | Description |
|-----|---------|------|-------------|
| `MB_OCC_RG` | `(0.001, 0.003)` | fraction of the VOI's voxels | `(min, max)` range of the target occupancy of the generator's occupancy loop. Both values must be non-negative and in ascending order. The pipeline draws one membrane from each `.mbs` file and does not run that loop: the key has no effect in a run, and a value other than the default gives a warning. |
| `MB_OVER_TOL` | `0.0` | fraction of a membrane's voxels | Share of a membrane that may fall outside the free VOI before the occupancy loop rejects the draw. Used by that loop only, as `MB_OCC_RG`: no effect in a run, and a warning for a value other than the default. |
| `MB_MIN_RAD` | `75.0` | A | `sphere`: lower bound of the uniform radius draw. `toroid`: lower bound of the two uniform radius draws, the larger of which is the major radius. |
| `MB_MAX_RAD` | `sqrt(3) * max(voi_shape) * v_size` | A | `sphere`: upper bound of the radius draw. `toroid`: upper bound of the two radius draws. The default is the diagonal of the cube on the longest side of the volume, so a sphere or a toroid can be drawn larger than the volume: see the note below. |
| `MB_MIN_AXIS` | `75.0` | A | `ellipsoid`: smallest semi-axis drawn. |
| `MB_MAX_AXIS` | `sqrt(3) * max(voi_shape) * v_size` | A | `ellipsoid`: largest semi-axis drawn. The semi-axes are drawn from an exponential distribution of scale 8 × `MB_MIN_AXIS`, kept between `MB_MIN_AXIS` and this bound. |
| `MB_MAX_ECC` | `0.75` | dimensionless | `ellipsoid`: largest eccentricity `sqrt(1 - (b / a)^2)` of each shorter semi-axis `b` against the longest `a`; the semi-axes are redrawn until both eccentricities are within it. |
| `MB_CENTER_A` | drawn | A, VOI frame | `sphere`, `ellipsoid`, `toroid`: fixed centre `(x, y, z)`. Without it the centre is drawn uniformly in the volume. |
| `MB_RADIUS_A` | drawn | A | `sphere`: fixed radius of the mid-surface. |
| `MB_AXES_A` | drawn | A | `ellipsoid`: fixed semi-axes `(a, b, c)`. They are not checked against `MB_MAX_ECC`. |
| `MB_RADII_A` | drawn | A | `toroid`: fixed `(major, minor)` radii. |
| `MB_ROT_Q` | drawn | — | `ellipsoid`, `toroid`: fixed rotation, a quaternion `(w, x, y, z)`. |

A fixed value replaces its draw after the draw is made:
a seeded run consumes the same random numbers whatever is fixed.

> **Set `MB_MAX_RAD` for a `sphere` or a `toroid`.** With the default
> upper bound the radii are drawn between `MB_MIN_RAD` and about 1.7
> times the longest side of the volume, so most spheres and toroids are
> far larger than the volume and leave only a sliver of membrane in it.
> A draw whose surface does not cross the volume at all (it holds the
> whole volume, or lies outside it) is rejected and drawn again; after
> ten rejected draws the run stops with an error that names the `.mbs`
> file and this key. Set `MB_MAX_RAD` to at most half the shortest side
> of the volume, in A
> (see [Known issues](known_issues.md#configuration-and-command-line)).
> An `ellipsoid` is less affected: its semi-axes are drawn from an
> exponential distribution of scale 8 × `MB_MIN_AXIS`, which
> `MB_MAX_AXIS` only caps; after ten rejected draws its error names
> `MB_MAX_AXIS`.

The `curvatubes` generator needs **an even number of voxels on every
axis of `sample.voi_shape`** when `CT_SIGMA_BLUR` is set and
`CT_UPSCALE` is 1, the defaults: with an odd axis the run stops at the
start of the membrane, with an error that names `sample.voi_shape` and
`CT_SIGMA_BLUR`
(see [Known issues](known_issues.md#configuration-and-command-line)).

The `curvatubes` generator minimises the curvature functional

```text
F(S) = integral { a20*k1^2 + a11*k1*k2 + a02*k2^2 + b10*k1 + b01*k2 + c } dH^2
```

of the principal curvatures `k1` and `k2`, by a phase-field
optimisation.
It is Curvatubes, by Anna Song (vendored, MIT licence; see
[third_party.md](third_party.md)). If you use it, cite
Song, A. (2021). Generation of Tubular and Membranous Shape Textures
with Curvature Functionals.
*Journal of Mathematical Imaging and Vision* 64(1), 17–40.
[10.1007/s10851-021-01049-9](https://doi.org/10.1007/s10851-021-01049-9);
for its use in PolNet, cite
[Seghiri, Gallego Nicolás et al. (2026)](https://doi.org/10.64898/2026.01.15.699326).
See [Credits and how to cite](credits.md).
Its keys are:

| Key | Default | Unit | Description |
|-----|---------|------|-------------|
| `CT_PARAMETERIZATION` | `polynomial` | — | Where the six coefficients come from. `polynomial` reads `CT_A20`, `CT_A11`, `CT_A02`, `CT_B10`, `CT_B01` and `CT_C`; `helfrich` derives them from `CT_KAPPA_B`, which it requires, `CT_KAPPA_G` and `CT_H0`. Any other value is an error. |
| `CT_A20` | `1.0` | — | Coefficient `a20` of the functional (`polynomial` only, as the five keys below). |
| `CT_A11` | `0.0` | — | Coefficient `a11`. |
| `CT_A02` | `1.0` | — | Coefficient `a02`. |
| `CT_B10` | `0.0` | — | Coefficient `b10`. |
| `CT_B01` | `0.0` | — | Coefficient `b01`. |
| `CT_C` | `0.0` | — | The constant `c`. |
| `CT_EPS` | `0.15` | — | Width of the diffuse interface of the phase field (epsilon). |
| `CT_DELTA_X` | `0.03` | mathematical length per pixel | Length of one pixel of the solver's grid. |
| `CT_XI` | `1e-6` | — | Regularisation parameter of the solver. |
| `CT_M0` | `-0.5` | — | Target average mass level of the phase field, from `-1` to `1`. With `CT_FLOW_TYPE = averm0` the solver is given no target (the mass is that of the initial condition), and the draw depends on `CT_M0` only through the default of `CT_INIT_PROP`, `(1 + CT_M0) / 2`. |
| `CT_FLOW_TYPE` | `averm0` | — | Gradient flow: `L2`, `averm0` or `cons`. |
| `CT_MODE` | `periodic` | — | Boundary conditions: `periodic` or `replicate`. |
| `CT_OPTIM_METHOD` | `adam` | — | Optimiser: `adam` or `bfgs`. |
| `CT_LR` | `0.05` | — | Learning rate of the optimiser. |
| `CT_SIGMA_BLUR` | `1.0` | pixels | Sigma of the Gaussian blur of the phase field. |

`CT_MAXEVAL`, `CT_INFORM_EVERY` and `CT_UPSCALE` are described in
[Curvatubes performance notes](#curvatubes-performance-notes).

## Cytosolic-protein configuration (`.pns`)

Each `.pns` file is a plain `key = value` text file (same parsing
as `.flms`) describing one cytosolic protein species
(see [`data/in_pns/4v4r.pns`](../../data/in_pns/4v4r.pns)).
The species are placed in the order of `sample.pns`,
after the membranes and the filaments and before the `.pms` proteins,
each in the volume the earlier objects leave free.

| Key | Required | Description |
|-----|:---:|-------------|
| `MMER_ID` | ✓ | Template registry code of the protein, such as `pdb_4v4r` (see [Templates](templates.md) and the [molecules table](molecules_table.md)). |
| `MMER_ISO` | ✓ | Isosurface threshold of the collision footprint, on the `[0, 1]` normalised footprint. |
| `PMER_L` | ✓ | Link length of a chain, in multiples of the diameter of the protein's surface: the distance from one protein of a chain to the next is drawn uniformly between `PMER_L` and `2 * PMER_L` diameters. Must be positive. |
| `PMER_L_MAX` | ✓ | Maximum length of a chain, in A: each chain draws its own maximum uniformly between 0 and this value. |
| `PMER_OCC` | ✓ | Target occupancy, in percent (`[0, 100]`) of the volume that is free when the species is placed: proteins are added until their summed volume reaches it. Scalar, or a `(lo, hi)` range from which one value is drawn per tomogram. |
| `PMER_OVER_TOL` |   | Allowed overlap fraction, `[0, 1]` (default `0`): the share of a protein's surface points that may fall on space already occupied or outside the volume. |

**The occupancy sets the number of copies.**
With a scalar `PMER_OCC` the proteins are added until the target is
reached, so their number follows from the occupancy, the volume of one
protein and the free volume, not from the random draws:
in a 400 x 400 x 200 voxel volume at 10 A with one vesicle,
`PMER_OCC = 0.5` gives 45 copies of `pdb_4cr2` and 29 of `pdb_4v4r`
with each of three seeds, and `0.25` gives 23 copies of `pdb_4cr2`.
The seed sets where they are.
Fewer copies are placed when the volume is too crowded:
the species stops after 101 consecutive seed positions are rejected.

**Proteins are placed in chains.**
A chain starts at a random free position and grows protein by protein
until it reaches its drawn maximum length, the occupancy target is
met, or no further protein fits.
With the shipped values (`PMER_L = 1.2`, `PMER_L_MAX = 3000`) the
chains of `pdb_4cr2` and `pdb_4v4r` hold 1 to 6 proteins.
In the motif table, `polymer` is the chain and `monomer` the position
along it.

A change of any key of one species changes the random draws of every
species placed after it: see
[Reproducibility](output.md#reproducibility).
The 1.x key `MMER_SVOL` is rejected.

## Membrane-protein configuration (`.pms`)

Each `.pms` file is a plain `key = value` text file (same parsing
as `.flms`) describing one membrane-bound protein species, placed
after every membrane, filament and cytosolic protein (see
[`data/in_pms/mb_5tqq.pms`](../../data/in_pms/mb_5tqq.pms)).
The protein's **transmembrane axis and depth come from the template
registry**, not from the `.pms`: the entry named by `MMER_ID` must
carry a `membrane` block (normal `+z`, bilayer centre at the local
origin, `half_thickness_A`; see [Templates](templates.md)).

When the sample holds an **atomistic lipid membrane**, the proteins
are placed on it by its distance field `d` (the *field path*): each
anchor lies on the level set `d = s * PMER_DEPTH_A`, the template's
`+z` goes to `s * grad d` (`s = +1` for `outer`, `-1` for `inner`),
and the membrane domain the VOI check skips is the band
`|d| <= d_max`. Once every `.pms` is placed, the lipids the proteins
displace are removed, whole, from the motif table, and in the
render the band's label and its solvent exclusion cede to the
protein, where the protein's occupancy reaches `label_occupancy`;
a voxel inside the protein that stays below it, such as a channel
pore at the bilayer centre, keeps the membrane label. Otherwise the proteins go on the membrane meshes (the mesh path).

| Key | Required | Description |
|-----|:---:|-------------|
| `MMER_ID` | ✓ | Template registry code of the protein (its entry must carry a `membrane` block). |
| `MMER_ISO` | ✓ | Isosurface threshold of the collision footprint, on the `[0, 1]` normalised footprint. |
| `PMER_L` | ✓ | Polymer step, in multiples of the footprint diameter. |
| `PMER_L_MAX` | ✓ | Maximum polymer length (A). |
| `PMER_OCC` | ✓ | Target occupancy, percent of the membrane surface area covered by the proteins' footprints. Scalar or `(lo, hi)` range sampled per build. On a lipid membrane the area is that of the mid-surface inside the placement domain (the volume without its `sample.voi_offset` border); a membrane with no area there gets no proteins, with a warning. |
| `PMER_OVER_TOL` |   | Allowed overlap fraction, `[0, 1]` (default `0`): the share of a protein's surface points, those in the membrane not counted, that may fall on space already occupied or outside the volume. A value outside `[0, 1]` is an error. |
| `PMER_SIDE` |   | `outer` or `inner`: the membrane side the template's `+z` points to. Default derived from `PMER_REVERSE_NORMALS` (`True` → `outer`, `False` → `inner`); giving both and contradicting them is an error. |
| `PMER_REVERSE_NORMALS` |   | Boolean spelling of the side (default `True`, i.e. `outer`). |
| `PMER_DEPTH_A` |   | Anchor height along the template's `+z` above the mid-surface, A (default `0.0`). Field path only; a non-zero value on the mesh path is an error. |
| `PMER_CLASH_A` |   | Lipid-protein heavy-atom distance below which a lipid counts as displaced and is removed, whole (default `3.0` A). `vdw` uses the pair's Bondi radii instead: `r_lipid + r_protein - 0.4`. Field path only. |
| `PMER_REMOVE_LIPIDS` |   | Whether this species' proteins remove the lipids they displace (default `True`; `False` keeps them, for A/B comparisons). Field path only. |
| `MB_Z_HEIGHT` |   | Mesh path only: top of the membrane domain in footprint voxels (default from the registry's `half_thickness_A`); ignored with a warning on the field path. |

> `MMER_CENTER` is **refused on the field path**: it would move the
> collision footprint but not the motif row, which the render poses
> at the template's local origin (the bilayer centre). Use
> `PMER_DEPTH_A` to raise the protein along its `+z` axis instead.
> The 1.x key `MMER_SVOL` is rejected on both paths.

The displaced lipids are booked in the motif table's label registry,
in the entry of the lipid membrane (`lipid.n_removed_by_proteins`, `lipid.removed_by`,
with `n_outer` / `n_inner` / `n_rows` net of the removal) and in the
sidecar's `membranes` entry (`n_removed_by_proteins`, `proteins`);
each protein entry's `membrane` block records `entity`, `side`,
`depth_A`, `d_max_A`, `remove_lipids` and `clash_A`.

## Curvatubes performance notes

The curvatubes membrane generator runs a GPU-accelerated
phase-field optimisation that can be **very slow** for large
tomogram shapes.
Generation times for a single membrane on a `300×300×300`
grid are typically in the range of
**30 minutes to several hours**,
depending on the GPU, `CT_MAXEVAL`, and the curvature
coefficients.
A detailed analysis of computation time vs. tomogram shape
is provided in
[Seghiri, Gallego Nicolás et al. (2026)](https://doi.org/10.64898/2026.01.15.699326).

**GPU VRAM** is another limiting factor.
The optimisation allocates multiple full-volume tensors
(phase field, gradient, Hessian, FFT filters, optimizer
state) on the GPU simultaneously.
Empirical measurements on $S \times S \times 250$ volumes
follow the quadratic relationship:

$$\text{VRAM (MB)} \approx 0.05664 \cdot S^{2}$$

| Tomogram shape ($S \times S \times 250$) | Predicted VRAM |
|------------------------------------------|----------------|
| $S = 128$  | ~0.9 GB  |
| $S = 200$  | ~2.2 GB  |
| $S = 300$  | ~5.0 GB  |
| $S = 400$  | ~8.8 GB  |
| $S = 500$  | ~13.8 GB |
| $S = 600$  | ~19.9 GB |

If VRAM is insufficient, PyTorch will raise an
`OutOfMemoryError`.
You can control the trade-off between quality and resource
consumption with:

- **`CT_MAXEVAL`** — maximum number of energy evaluations
  (recommended: 6000).
- **`CT_INFORM_EVERY`** — log progress every N evaluations
  (recommended: 500; set to 0 to disable).
- **`CT_UPSCALE`** (`1.0`) — the shape route of a VOI the solver cannot
  hold (it needs ~294 B per node: a 450^3 grid fills a 32 GB card, a
  1000 x 1000 x 500 one does not fit): solve the phase field on a grid
  `CT_UPSCALE` times smaller on every axis (`ceil(shape / factor)`, the
  VOI's own proportion) and interpolate it up to the VOI trilinearly by
  the **same factor on x, y and z** (pixel-centre mapping), cropping the
  surplus about the centre. The texture is stretched by the factor (its
  radii of curvature and area per volume scale with it; the fine
  calibration of the biological curvature is a later step), never
  sheared, and its iso-surfaces are as smooth as the solver's (measured
  on the 300^3 texture at x3.33: no kink at the coarse cells' faces
  beyond the solver's own). Recorded in the geometry block as `upscale`
  and `solve_shape`. The vendored curvatubes package is not touched: the
  route lives in the adapter (`sample/membranes/mb_curvatubes.py`).

All three are set in the `.mbs` configuration file
(see `data/in_mbs/curvatubes.mbs` for an annotated example).
