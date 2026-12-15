# Molecules table

The models behind the shipped templates.
The templates are derived from PDB entries, available under CC0 1.0.
The wwPDB encourages users of PDB data to attribute the original
authors of the PDB structure data where possible
(<https://www.wwpdb.org/about/usage-policies>).
The entry DOI, primary citation and changes of every template are in
[data/templates/PROVENANCE.md](../../data/templates/PROVENANCE.md);
see also [Credits and how to cite](credits.md).

How to read the table:

- **PDB entry** is the entry the template comes from.
  The registry code that `MMER_ID` needs is `pdb_<entry>`
  (`pdb_4cr2`), except for eight membrane proteins, whose code is
  `pdb_mb_<entry>`: 4pe5, 5gjv, 5ide, 5kxi, 5tj6, 5tqq, 5vai and 5wek.
  A filament row gives the registry code itself.
- **Type** is how PolNet places the template:
  `Cytosolic` rows have a model file `data/in_pns/<entry>.pns`,
  `Membrane` rows a file `data/in_pms/mb_<entry>.pms`,
  and `Filament` rows are named by the `.flms` files.
  1dgf, 7jws, 5uqc and 1ohh have no model file:
  they are the particles of the microtubule lumen,
  which `data/in_flms/mt.flms` and `data/in_flms/mt_short.flms`
  name in the `codes` of `MT_LUMEN`
  (see [configuration.md](configuration.md#filament-configuration-schemas)).
- **Weight** is the structure weight that RCSB gives for the entry.
  Where a row says that the template is a biological assembly made of
  several copies of the entry, the weight is multiplied accordingly.
  It includes the ligands, which the templates drop
  (`hetatm: drop` in the registry), so a template weighs less.
- A quoted **RCSB title** is the title of the entry, as RCSB gives it
  on 2026-12-10.

| PDB entry | Type | Symmetry | Weight | Name | Organism | Additional observation |
| --- | --- | --- | --- | --- | --- | --- |
| 4v4r | Cytosolic | None | 2.277 MDa | Ribosome | E. coli / Thermus thermophilus | Model for prokaryotic (bacterial) full (70S) ribosome |
| 4v4r_50S | Cytosolic | None | --- | Ribosome 50S subunit | E. coli / Thermus thermophilus | Obtained from 4v4r entry |
| 4v4r_30S | Cytosolic | None | --- | Ribosome 30S subunit | E. coli / Thermus thermophilus | Obtained from 4v4r entry |
| 4v7r | Cytosolic | None | 5.851 MDa | Ribosome | S. cerevisae | Model for eukaryotic (yeast) cytosolic ribosome. Partial model: one of the two ribosomes of the PDB entry, see `data/templates/PROVENANCE.md`
| 5mrc | Cytosolic | None | 3.325 MDa | Mitochondrial ribosome | S. cerevisae | Model for eukaryotic (yeast) mitochondrial ribosome
| 3j9i | Cytosolic | Dihedral-D7 | 659 kDa | Proteasome | Thermoplasma acidophilum | Model for 20S prokaryotic (bacterial) proteasome
| 6utj | Cytosolic | Cyclic-C7 | 838.6 kDa | Capped proteasome | Thermoplasma acidophilum | Model for 20S prokaryotic (bacterial) proteasome singly capped
| 4cr2 | Cytosolic | None | 1.309 MDa | Half 26S proteasome | S. cerevisae | Incomplete: one 19S regulatory particle of a eukaryotic (yeast) 26S proteasome and one copy of each of the 14 subunits of the 20S core (one alpha and one beta ring, half of the core), 33 chains. The PDB biological assembly 1 is the same model. See [Known issues](known_issues.md#templates). RCSB title: "Deep classification of a large cryo-EM dataset defines the conformational landscape of the 26S proteasome" |
| 4v94 | Cytosolic | Cyclic-C2 | 1.952 MDa | TRiC Chaperone | S. cerevisae | Model for eukaryotic (yeast) TRiC chaperone |
| 3qm1 | Cytosolic | Cyclic-C2 | 31.31 kDa | Hydrolase | Lactobacilus johnsonii | Just a small ball at 10 A/voxel |
| 3h84 | Cytosolic | Cyclic-C2 | 79.04 kDa | GET3 (chaperone) | S. cerevisiae | A small croissant at 10 A/voxel. RCSB title: "Crystal structure of GET3" |
| 3gl1 | Cytosolic | None | 84.61 kDa | Hps70 Chaperone | S. cerevisae | Similar to 3h84 but asymmetric |
| 3d2f | Cytosolic | None | 236.11 kDa | Sse1p-Hsp70 Chaperone | S. cerevisae / H. sapiens | Medium size |
| 3cf3 | Cytosolic | Cyclic-C6 | 270.87 kDa | P97/vcp | Mus musculus | Medium size. Incomplete: the template holds the 3 chains of the entry, half of the C6 hexamer; the PDB biological assembly 1 is the hexamer. See [Known issues](known_issues.md#templates). RCSB title: "Structure of P97/vcp in complex with ADP" |
| 2cg9 | Cytosolic | Cyclic-C2 | 188.73 kDa | Chaperone Hsp90-Sba1 | S. cerevisiae | Medium size
| 1u6g | Cytosolic | None | 238.82 kDa | Ligase Cand1-Cul1-Roc1 | H. sapiens | Medium size
| 1s3x | Cytosolic | None | 42.75 kDa | Chaperone Hsp70 ATPase domain | H. spaiens | Just a small blob at 10 A/voxel
| 1qvr | Cytosolic | None | 296.68 kDa | Chaperone ClpB | T. thermophilus | Medium size
| 1bxn | Cytosolic | Dihedral-D4 | 279.81 kDa | Rubisco | Cupriavidus necator | Medium size ball-like structure
| 1dgf | Cytosolic | Dihedral-D2 | 231 kDa | Catalase | H. sapiens | Tetramer |
| 7jws | Cytosolic | Dihedral-D2 | 223 kDa | Aldehyde dehydrogenase 1A1 | H. sapiens | Tetramer (biological assembly of the entry: 4 copies of its 55.64 kDa chain) |
| 5uqc | Cytosolic | Dihedral-D2 | 212 kDa | CRMP2 (dihydropyrimidinase-related protein 2) | Mus musculus | Tetramer (biological assembly of the entry: twice its 106.02 kDa) |
| 1ohh | Cytosolic | None | 364 kDa | F1-ATPase with its inhibitor IF1 | Bos taurus | Medium size. The entry holds two models, each one F1-IF1 complex of 8 chains; the template uses the first |
| 6qzp | Cytosolic | None | 3.255 MDa | Ribosome | H. sapiens | Model for the eukaryotic (human) cytosolic 80S ribosome. RCSB title: "High-resolution cryo-EM structure of the human 80S ribosome" |
| 2uv8 | Cytosolic | Dihedral-D3 | 2.621 MDa | Fatty acid synthase | S. cerevisiae | Biological assembly of the entry, 12 chains: twice its 1.310 MDa. RCSB title: "Crystal structure of yeast fatty acid synthase with stalled acyl carrier protein at 3.1 angstrom resolution" |
| 8tux | Cytosolic | None | 2.607 MDa | Virus capsid | Pseudomonas phage PP7 | RCSB title: "Capsid of mature PP7 virion with 3'end region of PP7 genomic RNA" |
| 3ipm | Cytosolic | Dihedral-D7 | 1.066 MDa | Proteasome with PAN C-termini | Thermoplasma acidophilum / Methanocaldococcus jannaschii / Trypanosoma brucei | Biological assembly of the entry: twice its 533.09 kDa. RCSB title: "Crystal Structure of Archaeal 20S Proteasome in Complex with the C-terminus of PAN" |
| 7n4y | Cytosolic | Cyclic-C2 | 612.4 kDa | Thyroglobulin | Bos indicus x Bos taurus | RCSB title: "The structure of bovine thyroglobulin with iodinated tyrosines" |
| 6pxm | Cytosolic | Octahedral-O | 480.09 kDa | Apoferritin light chain | Equus caballus | RCSB title: "Horse spleen apoferritin light chain" |
| 1f4a | Cytosolic | Dihedral-D2 | 465.15 kDa | Beta-galactosidase (LacZ) | E. coli | RCSB title: "E. COLI (LACZ) BETA-GALACTOSIDASE (NCS CONSTRAINED MONOMER-ORTHORHOMBIC)" |
| 5wek | Membrane | Cyclic-C2 | 471.52 kDa | Extended AMPAR | Rattus norvegicus / Mus musculus | Neuroreceptor AMPAR "extended" version |
| 4pe5 | Membrane | Cyclic-C2 | 392.81 kDa | NMDAR | Rattus norvegicus | Neuroreceptor NMDAR |
| 5ide | Membrane | Cyclic-C2 | 393.48 kDa | Closed AMPAR | Rattus norvegicus | Neuroreceptor AMPAR "closed" version. RCSB title: "Cryo-EM structure of GluA2/3 AMPA receptor heterotetramer (model I)". Backbone atoms only (N, CA, C and O, no side chains). The membrane frame needs review; not used in the example configurations. See [Known issues](known_issues.md#templates) |
| 5gjv | Membrane | None | 413.26 kDa | Calcium channel | Orcytolagus cuniculus | Synpatic calcium channel |
| 5kxi | Membrane | None | 231.42 kDa | Nicotinic receptor | H. sapiens | Non-membrane domain with symmetry Cyclic-C5
| 5tj6 | Membrane | Cyclic-C4 | 131.84 kDa | Slo1 channel | Aplysia californica | Non-membrane domain small
| 5tqq | Membrane | Cyclic-C2 | 195.96 kDa | CLC-K channel | Bos taurus / Mus musculus | Non-membrane domains small at both sides |
| 5vai | Membrane | None | 161.76 kDa | GPCR | H. sapiens and others | A type of GPCR of human
| 6rd4 | Membrane | None | 881.1 kDa | F-ATP synthase | Polytomella sp. Pringsheim 198.80 | Incomplete: the template holds the 31 chains of the entry, one monomer of its Cyclic-C2 dimer (62 chains); the PDB biological assembly 1 is the dimer. RCSB title: "CryoEM structure of Polytomella F-ATP synthase, Full dimer, composite map". The membrane frame needs review (placed with it, the protein sits outside the bilayer); not used in the example configurations. See [Known issues](known_issues.md#templates) |
| 8yf0 | Membrane | None | 168.79 kDa | SV2A | H. sapiens | RCSB title: "Cryo-EM structure of human SV2A". The membrane frame needs review: its orientation in the bilayer has not been reviewed. Not used in the example configurations. See [Known issues](known_issues.md#templates) |
| 9brt | Membrane | None | 1.082 MDa | V-ATPase with synaptophysin, state 1 | Mus musculus | RCSB title: "Intact V-ATPase State 1 and synaptophysin complex in mouse brain isolated synaptic vesicles". The membrane frame needs review: its orientation in the bilayer has not been reviewed. Not used in the example configurations. See [Known issues](known_issues.md#templates) |
| 9bra | Membrane | None | 1.082 MDa | V-ATPase with synaptophysin, state 2 | Mus musculus | RCSB title: "Intact V-ATPase State 2 and synaptophysin complex in mouse brain isolated synaptic vesicles". The membrane frame needs review: its orientation in the bilayer has not been reviewed. Not used in the example configurations. See [Known issues](known_issues.md#templates) |
| 9brq | Membrane | None | 1.082 MDa | V-ATPase with synaptophysin, state 3 | Mus musculus | RCSB title: "Intact V-ATPase State 3 and synaptophysin complex in mouse brain isolated synaptic vesicles". The membrane frame needs review: its orientation in the bilayer has not been reviewed. Not used in the example configurations. See [Known issues](known_issues.md#templates) |
| 9bru | Membrane | None | 1.047 MDa | V-ATPase, state 1 | Mus musculus | RCSB title: "Intact V-ATPase State 1 in synaptophysin knock-out isolated synaptic vesicles". The membrane frame needs review: its orientation in the bilayer has not been reviewed. Not used in the example configurations. See [Known issues](known_issues.md#templates) |
| 9brs | Membrane | None | 1.047 MDa | V-ATPase, state 2 | Mus musculus | RCSB title: "Intact V-ATPase State 2 in synaptophysin knock-out isolated synaptic vesicles". The membrane frame needs review: its orientation in the bilayer has not been reviewed. Not used in the example configurations. See [Known issues](known_issues.md#templates) |
| 9brr | Membrane | None | 1.047 MDa | V-ATPase, state 3 | Mus musculus | RCSB title: "Intact V-ATPase State 3 in synaptophysin knock-out isolated synaptic vesicles". The membrane frame needs review: its orientation in the bilayer has not been reviewed. Not used in the example configurations. See [Known issues](known_issues.md#templates) |
| 9brz | Membrane | None | 447.73 kDa | V-ATPase V0 with synaptophysin | Mus musculus | RCSB title: "V0-only V-ATPase and synaptophysin complex in mouse brain isolated synaptic vesicles". The membrane frame needs review: its orientation in the bilayer has not been reviewed. Not used in the example configurations. See [Known issues](known_issues.md#templates) |
| 9bry | Membrane | None | 407.29 kDa | V-ATPase V0 | Mus musculus | RCSB title: "V0-only V-ATPase in synaptophysin gene knock-out mouse brain isolated synaptic vesicles". The membrane frame needs review: its orientation in the bilayer has not been reviewed. Not used in the example configurations. See [Known issues](known_issues.md#templates) |
| 6dpv_dimer, 6dpv_dimer_tails | Filament | None | --- | alpha/beta-tubulin dimer (GDP microtubule, 14 PF) | --- | Singlet microtubule repeat unit cut from 6DPV; `_tails` adds modelled C-terminal tails. Zhang, LaFrance and Nogales (2018) |
| 3j8y_kinesin | Filament | None | --- | Kinesin-1 motor domain | H. sapiens (kinesin) / porcine (tubulin) | Microtubule decoration, from 3J8Y. Shang et al. (2014) |
| 3jar_eb3 | Filament | None | --- | EB3 calponin-homology domain | --- | Microtubule decoration, from 3JAR. Zhang et al. (2015) |
| 8f8p_monomer | Filament | None | --- | F-actin subunit | --- | Chain C of 8F8P (2.26 A ADP F-actin, helically symmetrised) |
| 7tpt_arp23 | Filament | None | --- | Arp2/3 complex | --- | Chains A-G of 7TPT, protein only; branch junction of the actin network |
