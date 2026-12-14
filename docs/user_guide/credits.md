# Credits and how to cite

PolNet is distributed under the Apache License, Version 2.0
([`LICENSE`](../../LICENSE)).
It contains data and code from other projects and calls one external
program.
This page says what to cite and whom to credit;
[`NOTICE`](../../NOTICE) is the legal list, with the licences.

## How to cite PolNet

If you use PolNet, please cite the original article
(also in [`CITATION.cff`](../../CITATION.cff)).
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

The authors of PolNet and the works in preparation on the atomistic
membranes and on the filaments are named in
[`AUTHORS.md`](../../AUTHORS.md).

## The data

### The lipid ensemble

Every membrane is built from 200 POPC conformers.
The conformers are derived from
Nencini, R. (2018). *Simulation data for CHARMM36 POPC bilayer,
100 lipids/leaflet, 310K, GROMACS 5.1.4* [Data set]. Zenodo.
[10.5281/zenodo.1198158](https://doi.org/10.5281/zenodo.1198158),
licensed
[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/legalcode).

PolNet keeps the 200 POPC molecules of the record's file `start.gro`,
makes them whole across the periodic boundary, converts nm to A and
writes them as PDB and mmCIF;
[`data/templates/membranes/PROVENANCE.md`](../../data/templates/membranes/PROVENANCE.md)
lists every change, and cites the CHARMM36 force field and CHARMM-GUI,
with which the dataset was made.

The licence asks for this credit.
Keep it when you share the files of `data/templates/membranes/`,
or a lipid scene exported with them:
the ensemble PDB is part of such a scene
(see [Lipid scene export](output.md#lipid-scene-export)).

### The protein and filament templates

The templates are derived from entries of the Protein Data Bank,
which are available under
[CC0 1.0](https://creativecommons.org/publicdomain/zero/1.0/).
The wwPDB encourages users of PDB data to attribute the original
authors of the structure data where possible
([usage policy](https://www.wwpdb.org/about/usage-policies)).

- [molecules_table.md](molecules_table.md) describes each template.
- [`data/templates/PROVENANCE.md`](../../data/templates/PROVENANCE.md)
  gives the entry DOI, the primary citation and the changes of every
  template, and cites UCSF ChimeraX, with which the actin subunit was cut.

If your results depend on one template, cite the primary citation of
its entry.
PolNet 2.0 ships atomic models only: it contains no EMDB map.

### Membrane frames from OPM

The position and the orientation in the membrane of eight membrane
proteins (`pdb_mb_4pe5`, `pdb_mb_5gjv`, `pdb_mb_5kxi`, `pdb_mb_5tj6`,
`pdb_mb_5tqq`, `pdb_mb_5vai`, `pdb_mb_5wek` and `pdb_6rd4`)
come from the Orientations of Proteins in Membranes database
([OPM](https://opm.phar.umich.edu)); their registry entries say
`source: OPM`. The database is described in:

- Lomize, M. A., Pogozheva, I. D., Joo, H., Mosberg, H. I. &
  Lomize, A. L. (2011). OPM database and PPM web server: resources
  for positioning of proteins in membranes.
  *Nucleic Acids Research* 40(D1), D370–D376.
  [10.1093/nar/gkr703](https://doi.org/10.1093/nar/gkr703)

The frames of the other membrane proteins are fitted by PolNet
(`source: local_fit`).

## The software and the methods

### IMOD

The `rec` output is reconstructed with
[IMOD](https://bio3d.colorado.edu/imod/), which PolNet calls and does
not contain. Its authors give these references:

- for IMOD: Kremer J.R., D.N. Mastronarde and J.R. McIntosh (1996)
  Computer visualization of three-dimensional image data using IMOD.
  *J. Struct. Biol.* 116:71-76;
- for tomographic reconstruction: Mastronarde, D.N. (1997)
  Dual-axis tomography: an approach with alignment methods that
  preserve resolution. *J. Struct. Biol.* 120:343-352.

### Curvatubes

The `curvatubes` membrane generator is Curvatubes, by Anna Song,
vendored under `src/external/cvtub/` with its MIT licence
([upstream](https://github.com/annasongmaths/curvatubes);
see [third_party.md](third_party.md)).
Its author asks those who use the code to cite the article:
Song (2021), above.
For its use in PolNet, cite Seghiri, Gallego Nicolás et al. (2026),
above.

### NVIDIA Warp

The GPU backend of the lipid packing (the `gpu` extra) is written with
[Warp](https://github.com/NVIDIA/warp), which asks research users to
cite it:

- Macklin, M. (2022). Warp: A High-performance Python Framework for
  GPU Simulation and Graphics. NVIDIA GPU Technology Conference (GTC).
  <https://github.com/NVIDIA/warp>

### Electron scattering factors

The render computes the potential of each atom from the scattering
factors of:

- Peng, L.-M., Ren, G., Dudarev, S. L. & Whelan, M. J. (1996).
  Robust parameterization of elastic and absorptive electron atomic
  scattering factors. *Acta Crystallographica Section A* 52(2), 257–276.
  [10.1107/S0108767395014371](https://doi.org/10.1107/S0108767395014371)

### PeptideBuilder

The C-terminal tails of the default tubulin template,
`6dpv_dimer_tails`, are built with PeptideBuilder:

- Tien, M. Z., Sydykova, D. K., Meyer, A. G. & Wilke, C. O. (2013).
  PeptideBuilder: A simple Python library to generate model peptides.
  *PeerJ* 1, e80.
  [10.7717/peerj.80](https://doi.org/10.7717/peerj.80)

### tem-tomo

The CTF model of `polnet.tem` is ported from tem-tomo
(C. Rougier and A. Martinez-Sanchez).

## Use of AI tools

Parts of PolNet 2.0 were developed with the assistance of generative AI models by Anthropic. They were used to write and refactor code, to write docstrings and tests, to write the user documentation, and to run the checks of the release. The scientific design and the models of membranes, filaments, proteins and image formation are the authors' own, and so are the decisions on the code: the authors reviewed, modified where needed, and tested the changes made with AI assistance. The authors are responsible for the whole of PolNet, including those parts.
