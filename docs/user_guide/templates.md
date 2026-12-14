# Templates

Rigid-body templates are looked up in
[`data/templates/registry.yaml`](../../data/templates/registry.yaml)
by a registry code.
They cover cytosolic and membrane proteins and, for
filaments: the tubulin dimer, the actin
subunit and the Arp2/3 complex.
The code is the one used as `MMER_ID` in `.pns`/`.pms` files,
or the `*_CODE` keys in `.flms` files:
`MT_DIMER_CODE`, `ACT_MONOMER_CODE` and `ACT_ARP_CODE`.
Each entry names an mmCIF source under
`data/templates/cif/`, a local frame (a rotation and
translation mapping source coordinates onto the template's
local placement frame) and, for membrane proteins, an
alignment against the membrane normal.

Loaded atoms and rendered collision footprints are cached
under `data/templates/cache/`,
keyed by a hash of the entry plus the source file.

A template's local frame, the `local_frame` block of its entry
in `registry.yaml`, is the single source of truth for its
orientation; a template file is never mutated to reorient it.
The frame of a membrane protein is computed by
[`src/polnet/templates/align_membrane.py`](../../src/polnet/templates/align_membrane.py)
(OPM fetch with a hydrophobic-slab fallback), whose command
line writes it into the registry with `--write`.
The entries whose frame comes from OPM say `source: OPM`
(see [Credits](credits.md#membrane-frames-from-opm)).
The frames of the other entries ship with the registry.

The PDB models behind the shipped templates are described
in [molecules_table.md](molecules_table.md); their entry DOIs,
primary citations and changes are in
[`data/templates/PROVENANCE.md`](../../data/templates/PROVENANCE.md).

Atomistic lipid membranes use one rigid template per conformer of a
phospholipid ensemble, `popc_c001..popc_c200`, shipped in
`data/templates/registry.yaml`:
`source` is the mmCIF conversion of the ensemble (gemmi), `model` the
conformer, and the local frame puts the conformer's phosphorus at the
local origin so that a lipid row's `(x, y, z)` is its phosphorus.

The conformers are derived from Nencini, R. (2018). *Simulation data
for CHARMM36 POPC bilayer, 100 lipids/leaflet, 310K, GROMACS 5.1.4*
[Data set]. Zenodo.
[10.5281/zenodo.1198158](https://doi.org/10.5281/zenodo.1198158),
licensed [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/legalcode).
[`data/templates/membranes/PROVENANCE.md`](../../data/templates/membranes/PROVENANCE.md)
lists every change made to them.
Keep this credit when you share these files or a lipid scene exported
with them; see [Credits](credits.md#the-lipid-ensemble).
