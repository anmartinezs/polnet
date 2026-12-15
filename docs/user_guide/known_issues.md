# Known issues

What does not work as one would expect in PolNet 2.0.
Each entry gives the symptom, who is affected and what to do.

## Configuration and command line

**Misspelled keys outside `render:` give a warning, not an error.**

- *Symptom:* a key that PolNet does not know, in `folders:`, `global:`
  or `sample:`, or in a `.pns`, `.pms`, `.mbs` or `.flms` file, is
  ignored and the default applies. The run goes on, with one warning
  that names the file and the key:
  `scene.yaml: unknown key(s) ignored in the 'global' section: sed (did you mean seed?). Check the spelling.`
  With `sed: 42` in place of `seed: 42` the run has no seed. The
  warning is given once per run, on the console and in `polnet.log`.
  Two exceptions in a `.mbs` file: an unknown `MB_LIPID_TILE*` key is
  an error that names the key; an unknown `MB_LIPID_PACKING_*` key is
  such an error with the packing on, and gives no warning when
  `MB_LIPID_PACKING = off`, because those keys have no effect then.
- *Affected:* anyone who edits a configuration by hand and does not
  read the warnings.
- *What to do:* look for `unknown key(s) ignored` in `polnet.log`
  before a long run. See
  [Which keys are checked](configuration.md#which-keys-are-checked).

**A failed run leaves its configuration copy in the output folder.**

- *Symptom:* a run that stops on a configuration error has already
  written `<config>.yaml` (and `polnet.log`) into the output folder,
  next to the files of an earlier run if there is one.
- *Affected:* runs that fail, into a folder that other runs share.
- *What to do:* delete the copy, or ignore it. The files of the earlier
  run are not changed.

**Simulating into an existing folder leaves files of the earlier run.**

- *Symptom:* after a second `simulate` into the same folder, the render
  outputs of the first scene are still there and no longer match the
  new scene. `polnet simulate` and `polnet run` give a warning that
  lists them (`... holds render outputs of an earlier scene ...`) and
  go on; nothing is deleted. `polnet run` lists the renders it does
  not write again: those at another voxel size, and the outputs that
  its `render.outputs` leaves out.
- *Affected:* anyone who runs an example twice: each example
  configuration writes to one fixed folder.
- *What to do:* give every `simulate` a new `folders.output`, or render
  the listed outputs again. See
  [Sample stage](output.md#sample-stage-polnet-simulate).

**A missing model file is reported when its stage starts.**

- *Symptom:* the model files are opened stage by stage, in the order
  membranes, filaments, `pns`, `pms`. A file that does not exist, or
  that is listed under the wrong key, stops the run only after the
  earlier stages have run:
  `Pipeline failed: Protein file .../in_pms/mb_5tq.pms does not exist.`
  or
  `Pipeline failed: .../in_pms/mb_5tqq.pms does not have the .pns extension; the files listed under 'pns' of the 'sample' section must have it.`
- *Affected:* configurations with a misspelled or misplaced path under
  `sample.membranes`, `filaments`, `pns` or `pms`.
- *What to do:* check that every listed file exists under
  `folders.input`, and is listed under the key of its extension,
  before a long run.

**Without `MB_MAX_RAD` most spheres and toroids are far larger than
the volume.**

- *Symptom:* the membrane of a `sphere` or `toroid` file is a sheet or
  a sliver of a very large sphere or torus, not a vesicle. In
  `polnet.log`, and on the console with `-v`,
  lines such as
  `Lipid membrane (sphere): draw rejected (1 of at most 10), its surface does not cross the volume; drawing again.`
  A draw that holds the whole volume, or lies outside it, is drawn
  again; after ten rejected draws the run stops with an error that
  names the `.mbs` file and `MB_MAX_RAD`.
- *Affected:* membranes of `MB_TYPE = sphere` or `toroid` without
  `MB_MAX_RAD`, such as `data/in_mbs/sphere.mbs` and
  `data/in_mbs/toroid.mbs`: the default upper bound of the radii is
  about 1.7 times the longest side of the volume. In the volume of
  `config/all_features.yaml` (3000 x 3000 x 2500 A) the radii are
  drawn up to about 5200 A; about three sphere draws in ten and one
  toroid draw in six are rejected. An `ellipsoid` is less affected:
  its semi-axes are drawn from an exponential distribution of scale
  8 × `MB_MIN_AXIS` (600 A in `data/in_mbs/ellipsoid.mbs`), which
  `MB_MAX_AXIS` only caps.
- *What to do:* set `MB_MAX_RAD`, in A, in the `.mbs` file, to at most
  half the shortest side of the volume. See
  [Membrane shape keys](configuration.md#membrane-shape-keys-mbs).

**A membrane that crosses the volume only in its border gets no
membrane proteins.**

- *Symptom:* a warning
  `Lipid membrane 2 (ellipsoid, .../ellipsoid.mbs): its mid-surface has no area inside the placement domain (the volume without its sample.voi_offset border), so no membrane proteins were placed on it; the membrane is kept.`
  The membrane keeps its lipids; the `.pms` proteins go on the other
  membranes only.
- *Affected:* a membrane drawn so that it crosses the volume only
  inside the `sample.voi_offset` border, in a scene with `.pms` files:
  about one seed in a hundred of `config/all_features.yaml` (seeds 2
  and 86 among the first 200).
- *What to do:* use another seed, or fix the position of the membrane
  with `MB_CENTER_A`.

**A Curvatubes membrane needs even sizes.**

- *Symptom:* `Pipeline failed: curvatubes membranes need an even number of voxels on every axis of sample.voi_shape while CT_SIGMA_BLUR is set (its default is 1.0), got [51, 51, 51]. ...`,
  at the start of the membrane stage.
- *Affected:* a `curvatubes` membrane in a volume with an odd number of
  voxels on any axis of `sample.voi_shape`, with `CT_SIGMA_BLUR` set
  and `CT_UPSCALE` at 1, the defaults. The shipped examples have even
  sizes.
- *What to do:* give every axis of `voi_shape` an even number of voxels.

**Some messages name a key that is not in the file.**

- *Symptom:* `occ must be in [0, 100].`;
  `v_size must be a positive float` for `v_size: 10`.
- *Affected:* model files with an occupancy out of range, and
  `sample.v_size` written without a decimal point.
- *What to do:* `occ` is `PMER_OCC` or `HX_PMER_OCC`. Write
  `sample.v_size` with a decimal point (`10.0`); `render.v_size`
  accepts `10`.

**`render` on a folder without a scene does nothing.**

- *Symptom:* `polnet render` ends with exit status 0 and writes no
  volume.
- *Affected:* a `render` whose `folders.output` holds no `TomoNNN`
  folder, for example with a wrong path.
- *What to do:* check `folders.output`, and run `polnet simulate` first.

**`RECON_POST_FILTER` accepts only `None`.**

- *Symptom:* a `.tem` file with any other value is refused:
  `RECON_POST_FILTER is not supported: the reconstruction has no post-filter`.
- *Affected:* `.tem` files that set a post-filter.
- *What to do:* leave the key at `None`, and filter the reconstruction
  with another program if a filter is needed.

## Results

**On several CPU threads the render is not bit-identical.**

- *Symptom:* two renders of the same scene on the CPU differ at the
  level of floating-point rounding.
- *Affected:* renders on the CPU with more than one thread. On the GPU
  two renders give identical volumes.
- *What to do:* set `OMP_NUM_THREADS=1` for a render that has to be
  reproduced exactly, and compare the data, not the files. See
  [Comparing two renders](output.md#render-stage-polnet-render).

**Curvatubes Y junctions render as a dense blob.**

- *Symptom:* where three sheets of a Curvatubes membrane meet, the
  density shows a dense blob instead of three bilayers.
- *Affected:* scenes with a `curvatubes` membrane whose surface
  branches.
- *What to do:* nothing in the configuration removes it. Leave these
  regions out when the bilayer profile matters.

**`MB_OCC_RG` and `MB_OVER_TOL` have no effect on a run.**

- *Symptom:* the two keys of a `.mbs` file are read and checked, but
  changing them does not change the scene. A value other than the
  default gives a warning, once per run:
  `.../sphere.mbs: MB_OCC_RG = (0.01, 0.02) has no effect in a run: polnet draws one membrane from each .mbs file and does not use this key.`
- *Affected:* anyone who tunes them to set the amount of membrane, as
  in PolNet 1.x.
- *What to do:* the pipeline draws one membrane from each `.mbs` file
  listed under `sample.membranes`. Set the size and the shape of each
  membrane with its other keys; see
  [Membrane shape keys](configuration.md#membrane-shape-keys-mbs).

**Without the `gpu` extra, or without a GPU, large membranes are left
unpacked.**

- *Symptom:* a warning
  `Lipid packing (...) not applied: ... lipids exceed MB_LIPID_PACKING_MAX_LIPIDS = 100000`;
  the lipids of that membrane are left as placed, and the scene differs
  from the one a GPU gives.
- *Affected:* membranes over 100 000 lipids when the lipid packing runs
  on the CPU. All three membranes of `config/all_features.yaml` are.
- *What to do:* on a machine with an NVIDIA GPU, install the
  [`gpu` extra](installation.md#the-gpu-extra). Without a GPU, see
  [Without a GPU](installation.md#without-a-gpu).

**An actin network without Arp2/3 branches prints a red VTK error
line.**

- *Symptom:* a line
  `ERR| vtkCompositeDataPipeline ...: Input port 0 of algorithm vtkAppendPolyData ... has 0 connections but is not optional.`
  on the console, in red, once for each actin network that is built
  with no Arp2/3 complex. VTK prints it on the error stream: it is not
  in `polnet.log`, and the run goes on.
- *Affected:* runs with an actin `.flms` file in which an actin
  network gets no branch, as small scenes often do: with
  `data/in_flms/actin_short.flms`, a 100 x 100 x 80 volume at 10 A
  holds one filament and no branch. The skeleton of the network
  appends its branch points, and with no branch VTK reports an empty
  input. `config/all_features.yaml` gets branches (9 with the GPU
  backend of the lipids, 13 with the CPU backend) and prints no such
  line.
- *What to do:* nothing. The outputs are complete: the filaments are
  in the motif table, the volumes and the VTP files, and the skeleton
  holds every filament line; it has no branch point because there is
  no branch.

## Outputs

**A second render at the same voxel size overwrites the first.**

- *Symptom:* after a second `render` with the same `v_size`, the
  volumes and the render record of the first one are gone, even when
  the settings differ (another `label_occupancy`, for example).
- *Affected:* anyone who renders one scene several times at one voxel
  size.
- *What to do:* copy the files of the first render elsewhere before the
  second one. See [Rendering again](output.md#render-stage-polnet-render).

**The centre of a membrane protein may carry the membrane's label.**

- *Symptom:* in the label volume, the voxel at the position of a
  membrane protein has the label of the membrane, and instance id 0.
- *Affected:* anyone who reads the label of a particle at its centre,
  for channels above all: the pore stays below `label_occupancy`.
- *What to do:* look at the voxels around the centre. See
  [The motif table](output.md#the-motif-table).

**The header of the label volume reads `unit=V`.**

- *Symptom:* `*_lbl_<v>A.mrc` carries the same header label as the
  density volume, `polnet render: unit=V ice=... slab_A=...`.
- *Affected:* anyone who reads the unit from the MRC header.
- *What to do:* ignore the unit for this file. Its values are labels,
  not volts; see [output.md](output.md#render-stage-polnet-render).

## Templates

Three shipped templates hold only a part of the complex, as in
PolNet 1.1.2, and a fourth, `5ide`, holds no side chains. Completing
them is future work. The registry marks the membrane frame of 11
membrane-protein templates as `needs_review`: `6rd4`, `5ide`, `8yf0`
and the eight `9br*` templates.

**`4cr2` is not a whole 26S proteasome.**

- *Symptom:* the template `pdb_4cr2` holds one 19S regulatory particle
  and one copy of each of the 14 subunits of the 20S core, that is,
  half of the core (33 chains).
- *Affected:* scenes that use `data/in_pns/4cr2.pns`, such as
  `config/all_features.yaml`, when the particle is taken as a whole
  proteasome.
- *What to do:* treat the particle as what the template holds. The
  biological assembly 1 that the PDB gives for 4CR2 is the same model,
  so it does not complete the template.

**`3cf3` is half of the p97 hexamer.**

- *Symptom:* the template `pdb_3cf3` holds 3 of the 6 chains of the
  hexamer.
- *Affected:* scenes that use `data/in_pns/3cf3.pns`, such as
  `config/all_features.yaml`.
- *What to do:* treat the particle as a half hexamer. The biological
  assembly 1 that the PDB gives for 3CF3 is the whole hexamer.

**`6rd4` is one monomer of the ATP synthase dimer, and its membrane
position needs review.**

- *Symptom:* the template `pdb_6rd4` holds 31 of the 62 chains of the
  dimer. Its membrane frame is also marked `needs_review` in the
  registry: placed with that frame, the protein sits outside the
  bilayer.
- *Affected:* scenes that list `data/in_pms/mb_6rd4.pms`. No example
  configuration uses it.
- *What to do:* do not take the membrane position of this template as
  validated. The biological assembly 1 that the PDB gives for 6RD4 is
  the dimer. See
  [data/templates/PROVENANCE.md](../../data/templates/PROVENANCE.md).

**`5ide` has no side chains, and its membrane position needs review.**

- *Symptom:* the template `pdb_mb_5ide` holds the backbone atoms N, CA,
  C and O only: 11 746 atoms, half of the 23 291 that its 2 937
  residues hold with their side chains. Its membrane frame is marked
  `needs_review` in the registry (see the next entry).
- *Affected:* scenes that list `data/in_pms/mb_5ide.pms`. No example
  configuration uses it.
- *What to do:* do not use it where the density of the receptor
  matters, and do not take its membrane position as validated.

**The membrane positions of `8yf0`, of the eight `9br*` templates and of
`5ide` have not been reviewed.**

- *Symptom:* the registry marks the membrane frame of `pdb_8yf0`,
  `pdb_9bra`, `pdb_9brq`, `pdb_9brr`, `pdb_9brs`, `pdb_9brt`,
  `pdb_9bru`, `pdb_9bry`, `pdb_9brz` and `pdb_mb_5ide` as
  `needs_review`. PolNet fitted these frames (`source: local_fit`),
  and their orientation in the bilayer has not been reviewed. The one
  frame reviewed so far, that of `6rd4` (above), places the protein
  outside the bilayer.
- *Affected:* scenes that list `data/in_pms/mb_8yf0.pms`, one of the
  `data/in_pms/mb_9br*.pms` files or `data/in_pms/mb_5ide.pms`. No
  example configuration uses them.
- *What to do:* do not take the membrane position of these templates
  as validated: check where the protein sits in the bilayer before
  you use one. See
  [data/templates/PROVENANCE.md](../../data/templates/PROVENANCE.md).

## Python API

**`NetMT(occ=...)` is required.**

- *Symptom:* `NetMT(...)` without `occ` raises
  `ValueError: occ is required.`, although the default of the argument
  is `None`.
- *Affected:* code that builds a `NetMT` directly. The pipeline, which
  reads `.flms` files, is not affected.
- *What to do:* always pass `occ`, a percentage in `[0, 100]`.

## Docker

**The GPU image of this release was built but not run on a GPU.**

- *Symptom:* none known. The image was built and its package list
  checked; the GPU runs in a container were made with an image of
  earlier package versions.
- *Affected:* users of `polnet:gpu`.
- *What to do:* run `docker/smoke_test.sh gpu` after building the
  image; see [Smoke test](docker.md#smoke-test).
