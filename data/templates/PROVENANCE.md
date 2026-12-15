# Template provenance

Origin, changes and citations of the protein and filament templates in
`data/templates/cif/` and `data/templates/pdbs/`. The lipid structures have
their own file, [`membranes/PROVENANCE.md`](membranes/PROVENANCE.md).

`legacy_frames.json`, beside this file, is a record of the 1.x template
frames: for each template, the rotation, the shift and the
cross-correlation of its fit to the 1.x density map of the structure
(`old_map`, a file of the 1.x releases). No code reads it.

## Source and licence

The coordinates come from entries of the Protein Data Bank (PDB), obtained
from RCSB PDB (https://www.rcsb.org). The wwPDB usage policy
(https://www.wwpdb.org/about/usage-policies, read 2026-12-07) states:
"Data files contained in the PDB archive are available under the CC0 1.0
Universal (CC0 1.0) Public Domain Dedication", and encourages users to
attribute the original authors of the structure data. CC0 1.0:
https://creativecommons.org/publicdomain/zero/1.0/.

Each row below names the PDB entry, its entry DOI and its primary citation.
Citations and entry DOIs were read from the RCSB entry records
(`https://data.rcsb.org/rest/v1/core/entry/<ID>`) on 2026-12-07 and are
given as RCSB records them (author names and DOI spelling included); rows
with more than three authors give the first author and "et al.". Where RCSB
records no DOI for the citation (1F4A), the DOI was read from the PubMed
record of the PMID that RCSB gives (https://pubmed.ncbi.nlm.nih.gov/11045615/)
and the row says so. Where RCSB records the primary citation as "To be published", the
row gives the entry DOI only.
The rows of `pdb_1dgf`, `pdb_1ohh`, `pdb_5uqc` and `pdb_7jws` were read
on 2026-12-10.

## Templates

"Original" means that the registry's source file is byte-identical to the
mmCIF file served by RCSB (downloaded 2026-09-10, compared again on
2026-12-05; `1dgf` and `1ohh` downloaded 2026-12-10). "Derived" means that the file differs from the PDB file in the
ways listed under "Changes". The first file of each row is the one the
registry reads; a `pdbs/` file, when present, is the file it was converted
from, with the same atoms and coordinates.

| Template code | Files | PDB ID | Original or derived | Changes | Primary citation | Entry DOI |
| --- | --- | --- | --- | --- | --- | --- |
| `pdb_1bxn` | `cif/1bxn.cif`, `pdbs/1bxn.pdb` | 1BXN | derived | rigid transform T1; header of an older PDB revision; mmCIF converted from the `.pdb` | Hansen, S. et al. (1999). *J Mol Biol* 288, 609–621. DOI 10.1006/jmbi.1999.2701 | 10.2210/pdb1bxn/pdb |
| `pdb_1dgf` | `cif/1dgf.cif` | 1DGF | original | none | Putnam, C.D. et al. (2000). *J Mol Biol* 296, 295–309. DOI 10.1006/jmbi.1999.3458 | 10.2210/pdb1dgf/pdb |
| `pdb_1f4a` | `cif/1f4a.cif` | 1F4A | original | none | Juers, D.H. et al. (2000). *Protein Sci* 9, 1685–1699. DOI 10.1110/ps.9.9.1685 (DOI from PubMed) | 10.2210/pdb1f4a/pdb |
| `pdb_1ohh` | `cif/1ohh.cif` | 1OHH | original | none; the file holds two models and the registry reads the first (see below) | Cabezon, E. et al. (2003). *Nat Struct Biol* 10, 744. DOI 10.1038/NSB966 | 10.2210/pdb1ohh/pdb |
| `pdb_1qvr` | `cif/1qvr.cif`, `pdbs/1qvr.pdb` | 1QVR | derived | rigid transform T1; header of an older PDB revision; mmCIF converted from the `.pdb` | Lee, S. et al. (2003). *Cell* 115, 229–240. DOI 10.1016/S0092-8674(03)00807-9 | 10.2210/pdb1qvr/pdb |
| `pdb_1s3x` | `cif/1s3x.cif`, `pdbs/1s3x.pdb` | 1S3X | derived | rigid transform T1; header of an older PDB revision; mmCIF converted from the `.pdb` | SRIRAM, M. et al. (1997). *Structure* 5, 403–414. DOI 10.1016/S0969-2126(97)00197-4 | 10.2210/pdb1s3x/pdb |
| `pdb_1u6g` | `cif/1u6g.cif`, `pdbs/1u6g.pdb` | 1U6G | derived | rigid transform T1; header of an older PDB revision; mmCIF converted from the `.pdb` | Goldenberg, S.J. et al. (2004). *Cell* 119, 517–528. DOI 10.1016/j.cell.2004.10.019 | 10.2210/pdb1u6g/pdb |
| `pdb_2cg9` | `cif/2cg9.cif`, `pdbs/2cg9.pdb` | 2CG9 | derived | rigid transform T1; header of an older PDB revision; mmCIF converted from the `.pdb` | Ali, M.M.U. et al. (2006). *Nature* 440, 1013. DOI 10.1038/NATURE04716 | 10.2210/pdb2cg9/pdb |
| `pdb_2uv8` | `cif/2uv8.cif`, `pdbs/2uv8.pdb` | 2UV8 | derived | biological assembly 1 (2 models, 171 924 atoms) instead of the asymmetric unit; older revision of the assembly file, 312 CONECT records added; HEADER id `XXXX`; mmCIF converted from the `.pdb` | Leibundgut, M. et al. (2007). *Science* 316, 288. DOI 10.1126/SCIENCE.1138249 | 10.2210/pdb2uv8/pdb |
| `pdb_3cf3` | `cif/3cf3.cif`, `pdbs/3cf3.pdb` | 3CF3 | derived | rigid transform T1; header of an older PDB revision; mmCIF converted from the `.pdb` | Davies, J.M., Brunger, A.T., Weis, W.I. (2008). *Structure* 16, 715–726. DOI 10.1016/j.str.2008.02.010 | 10.2210/pdb3cf3/pdb |
| `pdb_3d2f` | `cif/3d2f.cif`, `pdbs/3d2f.pdb` | 3D2F | derived | rigid transform T1; header of an older PDB revision; mmCIF converted from the `.pdb` | Polier, S. et al. (2008). *Cell* 133, 1068–1079. DOI 10.1016/j.cell.2008.05.022 | 10.2210/pdb3d2f/pdb |
| `pdb_3gl1` | `cif/3gl1.cif`, `pdbs/3gl1.pdb` | 3GL1 | derived | rigid transform T1; header of an older PDB revision; mmCIF converted from the `.pdb` | none recorded (RCSB: "To be published") | 10.2210/pdb3gl1/pdb |
| `pdb_3h84` | `cif/3h84.cif`, `pdbs/3h84.pdb` | 3H84 | derived | rigid transform T1; header of an older PDB revision; mmCIF converted from the `.pdb` | Hu, J. et al. (2009). *PLoS One* 4, e8061. DOI 10.1371/journal.pone.0008061 | 10.2210/pdb3h84/pdb |
| `pdb_3ipm` | `cif/3ipm.cif`, `pdbs/3ipm.pdb` | 3IPM | derived | biological assembly 1 (2 copies of 21 chains) merged into one model; residues renumbered consecutively; only ATOM/TER/END records (no header); mmCIF converted from the `.pdb` | Yu, Y. et al. (2010). *EMBO J* 29, 692–702. DOI 10.1038/emboj.2009.382 | 10.2210/pdb3ipm/pdb |
| `3j8y_kinesin` | `cif/3j8y_kinesin.cif` | 3J8Y | derived | chain K only, written as chain A; its 32 HETATM removed; rigidly moved into the frame of `6dpv_dimer` | Shang, Z. et al. (2014). *Elife* 3, e04686. DOI 10.7554/eLife.04686 | 10.2210/pdb3j8y/pdb |
| `pdb_3j9i` | `cif/3j9i.cif`, `pdbs/3j9i.pdb` | 3J9I | derived | rigid transform T2; header of an older PDB revision; mmCIF converted from the `.pdb` | Li, X. et al. (2013). *Nat Methods* 10, 584–590. DOI 10.1038/nmeth.2472 | 10.2210/pdb3j9i/pdb |
| `3jar_eb3` | `cif/3jar_eb3.cif` | 3JAR | derived | chain N only, written as chain A; rigidly moved into the frame of `6dpv_dimer` | Zhang, R. et al. (2015). *Cell* 162, 849–859. DOI 10.1016/j.cell.2015.07.012 | 10.2210/pdb3jar/pdb |
| `pdb_3qm1` | `cif/3qm1.cif`, `pdbs/3qm1.pdb` | 3QM1 | derived | rigid transform T1; header of an older PDB revision; mmCIF converted from the `.pdb` | Lai, K.K. et al. (2011). *PLoS One* 6, e23269. DOI 10.1371/journal.pone.0023269 | 10.2210/pdb3qm1/pdb |
| `pdb_4cr2` | `cif/4cr2.cif`, `pdbs/4cr2.pdb` | 4CR2 | derived | rigid transform T1; header of an older PDB revision; mmCIF converted from the `.pdb` | Unverdorben, P. et al. (2014). *Proc Natl Acad Sci U S A* 111, 5544. DOI 10.1073/PNAS.1403409111 | 10.2210/pdb4cr2/pdb |
| `pdb_mb_4pe5` | `cif/4pe5.cif`, `pdbs/4pe5.pdb` | 4PE5 | derived | `.pdb` byte-identical to the PDB file; mmCIF converted from the `.pdb` | Karakas, E., Furukawa, H. (2014). *Science* 344, 992–997. DOI 10.1126/science.1251915 | 10.2210/pdb4pe5/pdb |
| `pdb_4v4r` | `cif/4v4r.cif`, `pdbs/4v4r.pdb` | 4V4R | derived | the 56 chains merged into 2 (A: the 25 chains AA–AY; B: the 31 chains B*); rigid transform T2; no HEADER/REMARK records; mmCIF converted from the `.pdb` | Petry, S. et al. (2005). *Cell* 123, 1255–1266. DOI 10.1016/j.cell.2005.09.039 | 10.2210/pdb4v4r/pdb |
| `pdb_4v4r_30S` | `cif/4v4r_30S.cif`, `pdbs/4v4r_30S.pdb` | 4V4R | derived | subset: 22 of the 56 chains (30S subunit); chain IDs renamed to single characters; coordinates unchanged; HEADER id `XXXX`; mmCIF converted from the `.pdb` | Petry, S. et al. (2005). *Cell* 123, 1255–1266. DOI 10.1016/j.cell.2005.09.039 | 10.2210/pdb4v4r/pdb |
| `pdb_4v4r_50S` | `cif/4v4r_50S.cif`, `pdbs/4v4r_50S.pdb` | 4V4R | derived | subset: 30 of the 56 chains (50S subunit); chain IDs renamed to single characters; coordinates unchanged; HEADER id `XXXX`; mmCIF converted from the `.pdb` | Petry, S. et al. (2005). *Cell* 123, 1255–1266. DOI 10.1016/j.cell.2005.09.039 | 10.2210/pdb4v4r/pdb |
| `pdb_4v7r` | `cif/4v7r.cif`, `pdbs/4v7r.pdb` | 4V7R | derived | subset: 62 of the 139 chains, in 2 models (partial model, see 4v7r below); chain IDs renamed to single characters; coordinates unchanged; HEADER id `XXXX`; mmCIF converted from the `.pdb` | Ben-Shem, A. et al. (2010). *Science* 330, 1203–1209. DOI 10.1126/science.1194294 | 10.2210/pdb4v7r/pdb |
| `pdb_4v94` | `cif/4v94.cif`, `pdbs/4v94.pdb` | 4V94 | derived | rigid transform T1; no HEADER/REMARK records; mmCIF converted from the `.pdb` | Leitner, A. et al. (2012). *Structure* 20, 814–825. DOI 10.1016/j.str.2012.03.007 | 10.2210/pdb4v94/pdb |
| `pdb_mb_5gjv` | `cif/5gjv.cif`, `pdbs/5gjv.pdb` | 5GJV | derived | coordinates unchanged; header of an older PDB revision; 4 HETATM named differently from the current PDB file; mmCIF converted from the `.pdb` | Wu, J.P. et al. (2016). *Nature* 537, 191–196. DOI 10.1038/nature19321 | 10.2210/pdb5gjv/pdb |
| `pdb_mb_5ide` | `cif/5ide.cif` | 5IDE | original | none; the model holds the backbone atoms only (N, CA, C and O). Needs review; not used in the example configurations | Herguedas, B. et al. (2016). *Science* 352, aad3873. DOI 10.1126/science.aad3873 | 10.2210/pdb5ide/pdb |
| `pdb_mb_5kxi` | `cif/5kxi.cif` | 5KXI | original | none | Morales-Perez, C.L., Noviello, C.M., Hibbs, R.E. (2016). *Nature* 538, 411–415. DOI 10.1038/nature19785 | 10.2210/pdb5kxi/pdb |
| `pdb_5mrc` | `cif/5mrc.cif`, `pdbs/5mrc.pdb` | 5MRC | derived | the 78 chains written as 40 single-character chains; rigid transform T1; no HEADER/REMARK records; mmCIF converted from the `.pdb` | Desai, N. et al. (2017). *Science* 355, 528–531. DOI 10.1126/science.aal2415 | 10.2210/pdb5mrc/pdb |
| `pdb_mb_5tj6` | `cif/5tj6.cif` | 5TJ6 | original | none | Tao, X., Hite, R.K., MacKinnon, R. (2017). *Nature* 541, 46–51. DOI 10.1038/nature20608 | 10.2210/pdb5tj6/pdb |
| `pdb_mb_5tqq` | `cif/5tqq.cif` | 5TQQ | original | none | Park, E., Campbell, E.B., MacKinnon, R. (2017). *Nature* 541, 500–505. DOI 10.1038/nature20812 | 10.2210/pdb5tqq/pdb |
| `pdb_5uqc` | `cif/5uqc.cif` | 5UQC | derived | biological assembly 1 (4 chains) instead of the asymmetric unit (2 chains); see the assemblies below | Dustrude, E.T. et al. (2017). *Channels (Austin)* 11, 316–328. DOI 10.1080/19336950.2017.1299838 | 10.2210/pdb5uqc/pdb |
| `pdb_mb_5vai` | `cif/5vai.cif` | 5VAI | original | none | Zhang, Y. et al. (2017). *Nature* 546, 248–253. DOI 10.1038/nature22394 | 10.2210/pdb5vai/pdb |
| `pdb_mb_5wek` | `cif/5wek.cif`, `pdbs/5wek.pdb` | 5WEK | derived | `.pdb` byte-identical to the PDB file; mmCIF converted from the `.pdb` | Twomey, E.C. et al. (2017). *Nature* 549, 60–65. DOI 10.1038/nature23479 | 10.2210/pdb5wek/pdb |
| `6dpv_dimer` | `cif/6dpv_dimer.cif` | 6DPV | derived | chains A and H only, written as A and B; their 61 HETATM removed; rigidly moved into the dimer frame | Zhang, R., LaFrance, B., Nogales, E. (2018). *Proc Natl Acad Sci U S A* 115, E6191–E6200. DOI 10.1073/pnas.1802637115 | 10.2210/pdb6dpv/pdb |
| `6dpv_dimer_tails` | `cif/6dpv_dimer_tails.cif` | 6DPV | derived | `6dpv_dimer` plus 254 modelled atoms (C-terminal tails built with PeptideBuilder 1.1.0), which are not PDB data | Zhang, R., LaFrance, B., Nogales, E. (2018). *Proc Natl Acad Sci U S A* 115, E6191–E6200. DOI 10.1073/pnas.1802637115 | 10.2210/pdb6dpv/pdb |
| `pdb_6pxm` | `cif/6pxm.cif` | 6PXM | original | none | none recorded (RCSB: "To be published") | 10.2210/pdb6pxm/pdb |
| `pdb_6qzp` | `cif/6qzp.cif` | 6QZP | original | none | Natchiar, S.K. et al. (2017). *Nature* 551, 472–477. DOI 10.1038/nature24482 | 10.2210/pdb6qzp/pdb |
| `pdb_6rd4` | `cif/6rd4.cif`, `pdbs/6rd4.pdb` | 6RD4 | derived | coordinates unchanged; header of an older PDB revision; mmCIF converted from the `.pdb`. Needs review; not used in the example configurations | Murphy, B.J. et al. (2019). *Science* 364, eaaw9128. DOI 10.1126/science.aaw9128 | 10.2210/pdb6rd4/pdb |
| `pdb_6utj` | `cif/6utj.cif`, `pdbs/6utj.pdb` | 6UTJ | derived | coordinates unchanged; all header records removed; mmCIF converted from the `.pdb` | Yu, Z. et al. (2020). *Nat Commun* 11, 4580. DOI 10.1038/s41467-020-18415-7 | 10.2210/pdb6utj/pdb |
| `pdb_7jws` | `cif/7jws.cif` | 7JWS | derived | biological assembly 1 (4 chains) instead of the asymmetric unit (1 chain); see the assemblies below | Huddle, B.C. et al. (2020). *Eur J Med Chem* 211, 113060. DOI 10.1016/j.ejmech.2020.113060 | 10.2210/pdb7jws/pdb |
| `pdb_7n4y` | `cif/7n4y.cif` | 7N4Y | original | none | Kim, K. et al. (2021). *Acta Crystallogr D Struct Biol* 77, 1451–1459. DOI 10.1107/S2059798321010056 | 10.2210/pdb7n4y/pdb |
| `7tpt_arp23` | `cif/7tpt_arp23.cif`, `pdbs/7tpt_arp23.pdb` | 7TPT | derived | chains A–G only (the Arp2/3 complex), of the 36 chains of the entry; their 56 HETATM removed; coordinates unchanged; no header records except a placeholder CRYST1; mmCIF converted from the `.pdb` (see the actin and Arp2/3 templates below) | Ding, B. et al. (2022). *Proc Natl Acad Sci U S A* 119, e2202723119. DOI 10.1073/pnas.2202723119 | 10.2210/pdb7tpt/pdb |
| `8f8p_monomer` | `cif/8f8p_monomer.cif`, `pdbs/8f8p_monomer.pdb` | 8F8P | derived | chain C only, of the 5 chains of the entry, cut with UCSF ChimeraX; rigidly moved so that the helical axis of the filament is +z; residue HIC 73 written as ATOM instead of HETATM; header of the entry, with the SEQRES, HELIX, SHEET, LINK and CONECT records of chain C only; mmCIF converted from the `.pdb` (see the actin and Arp2/3 templates below) | Carman, P.J. et al. (2023). *Science* 380, 1287–1292. DOI 10.1126/science.adg6812 | 10.2210/pdb8f8p/pdb |
| `pdb_8tux` | `cif/8tux.cif` | 8TUX | original | none | Thongchol, J. et al. (2024). *Science* 384, eadl0635. DOI 10.1126/science.adl0635 | 10.2210/pdb8tux/pdb |
| `pdb_8yf0` | `cif/8yf0.cif` | 8YF0 | original | none. Needs review; not used in the example configurations | Liu, S. et al. (2024). *Cell Discov* 10, 56. DOI 10.1038/s41421-024-00686-9 | 10.2210/pdb8yf0/pdb |
| `pdb_9bra` | `cif/9bra.cif` | 9BRA | original | none. Needs review; not used in the example configurations | Wang, C. et al. (2024). *Nature* 631, 899–904. DOI 10.1038/s41586-024-07610-x | 10.2210/pdb9bra/pdb |
| `pdb_9brq` | `cif/9brq.cif` | 9BRQ | original | none. Needs review; not used in the example configurations | Wang, C. et al. (2024). *Nature* 631, 899–904. DOI 10.1038/s41586-024-07610-x | 10.2210/pdb9brq/pdb |
| `pdb_9brr` | `cif/9brr.cif` | 9BRR | original | none. Needs review; not used in the example configurations | Wang, C. et al. (2024). *Nature* 631, 899–904. DOI 10.1038/s41586-024-07610-x | 10.2210/pdb9brr/pdb |
| `pdb_9brs` | `cif/9brs.cif` | 9BRS | original | none. Needs review; not used in the example configurations | Wang, C. et al. (2024). *Nature* 631, 899–904. DOI 10.1038/s41586-024-07610-x | 10.2210/pdb9brs/pdb |
| `pdb_9brt` | `cif/9brt.cif` | 9BRT | original | none. Needs review; not used in the example configurations | Wang, C. et al. (2024). *Nature* 631, 899–904. DOI 10.1038/s41586-024-07610-x | 10.2210/pdb9brt/pdb |
| `pdb_9bru` | `cif/9bru.cif` | 9BRU | original | none. Needs review; not used in the example configurations | Wang, C. et al. (2024). *Nature* 631, 899–904. DOI 10.1038/s41586-024-07610-x | 10.2210/pdb9bru/pdb |
| `pdb_9bry` | `cif/9bry.cif` | 9BRY | original | none. Needs review; not used in the example configurations | Wang, C. et al. (2024). *Nature* 631, 899–904. DOI 10.1038/s41586-024-07610-x | 10.2210/pdb9bry/pdb |
| `pdb_9brz` | `cif/9brz.cif` | 9BRZ | original | none. Needs review; not used in the example configurations | Wang, C. et al. (2024). *Nature* 631, 899–904. DOI 10.1038/s41586-024-07610-x | 10.2210/pdb9brz/pdb |

## Notes on the changes

**Rigid transform T1.** Thirteen `pdbs/` files have all their coordinates
moved by one and the same rigid transform with respect to the PDB entry: a
rotation of 111.80° and a translation of 169.9 Å. The files are `1bxn`,
`1qvr`, `1s3x`, `1u6g`, `2cg9`, `3cf3`, `3d2f`, `3gl1`, `3h84`, `3qm1`,
`4cr2`, `4v94` and `5mrc`. After undoing the transform the coordinates
match the PDB entry to within rounding (RMSD 0.0005 Å). The files entered
the repository with this transform in commit `fb9a382` (2023-05-22).

**Rigid transform T2.** `3j9i` and `4v4r` share a second rigid transform: a
rotation of 86.31° and a translation of 272.9 Å. Same origin as T1.

**Biological assemblies of `5uqc` and `7jws`.** Both templates are
tetramers that the crystal builds by symmetry: PDB entry 5UQC holds 2
chains and entry 7JWS holds 1 in the asymmetric unit. Each template is
biological assembly 1 of its entry, 4 chains, as RCSB serves it
(`https://files.rcsb.org/download/<id>-assembly1.cif.gz`, downloaded
2026-12-10); the file is the unpacked download, byte for byte. For 1DGF
and 1OHH assembly 1 is the asymmetric unit, and the entry file is used.
The file of entry 1OHH holds two models, each one F1–IF1 complex of
8 chains (22 859 and 22 844 atoms); the template is the first model
only (`model: 1`, the registry's default).

**`4v7r`, a partial model.** PDB entry 4V7R holds two ribosomes, 139
chains and 309 610 atoms in all: chains A\* (40S) and B\* (60S) form the
first ribosome, chains C\* and D\* the second. The template holds 62 chains
and 153 445 atoms of the first ribosome only:

- its 40S subunit in full (the 28 chains A\*, 53 505 atoms), as MODEL 1;
- 34 of the 45 chains of its 60S subunit (99 940 of 101 020 atoms), as
  MODEL 2.

Missing with respect to the entry: the 11 chains Bh to Br of the first
ribosome (1 080 atoms, which the entry describes as "Unassigned secondary
structure") and the whole second ribosome (66 chains, 155 085 atoms). The
coordinates of the atoms that are present are those of the entry; the
registry loads both models (`model: all`).

**Membrane frames that need review.** The registry marks the membrane
frame of 11 entries `needs_review: true`: `pdb_6rd4`, `pdb_mb_5ide`,
`pdb_8yf0` and the eight `pdb_9br*` entries (`pdb_9bra`, `pdb_9brq`,
`pdb_9brr`, `pdb_9brs`, `pdb_9brt`, `pdb_9bru`, `pdb_9bry` and `pdb_9brz`).
The frame of `pdb_6rd4` comes from OPM; PolNet fitted the other ten
(`source: local_fit`). Only the frame of `pdb_6rd4` has been reviewed so
far: placed with it, the protein sits outside the bilayer. The orientation
in the bilayer of the other ten has not been reviewed. The 11 entries are
kept as templates, are not used in the example configurations, and should
not be taken as validated. `pdb_mb_5ide` also holds the backbone atoms
only (N, CA, C and O), without side chains.

**The actin and Arp2/3 templates, `8f8p_monomer` and `7tpt_arp23`.** Both
were compared with the files served by RCSB on 2026-12-07.

- `8f8p_monomer` is one actin subunit of PDB entry 8F8P (ADP F-actin,
  five subunits, chains A to E).
  The whole entry was first moved rigidly,
  so that the helical axis of the filament is on +z
  and the origin is on the axis, midway between chains B and C
  (a rotation of 179.96° and a translation of 264.0 Å;
  after undoing it the coordinates match the entry to within rounding,
  RMSD 0.0005 Å).
  Chain C of the moved entry was then saved as `pdbs/8f8p_monomer.pdb`
  with UCSF ChimeraX (Meng, E.C. et al. (2023).
  *Protein Sci* 32(11), e4792. DOI 10.1002/pro.4792).
  The file holds the 2 928 atoms of chain C
  with the coordinates of the moved entry;
  no atom was added or removed.
  The modified residue HIC 73 (11 atoms) is
  written as ATOM, where the entry has HETATM; ADP (27 atoms) and Mg stay
  as HETATM, and the registry entry drops them when it loads the template
  (`hetatm: drop`), which leaves 2 900 atoms. The registry entry also
  shifts the subunit by −13.889 Å along z, so that the origin is on the
  axis at the axial centre of the subunit.
- `7tpt_arp23` is the Arp2/3 complex of PDB entry 7TPT: chains A to G
  (Arp3, Arp2 and ARPC1 to ARPC5), 15 214 atoms. Left out: the 14 actin
  chains H to U, the 15 phalloidin chains a to o, and the 56 HETATM of
  chains A and B (two ADP and two Mg). The lines were taken from the PDB
  file as they are, so the coordinates are those of the entry, and the
  file has no header (its first line is a placeholder CRYST1 record). The
  registry entry translates the complex so that its centroid, weighted by
  atomic number, is at the origin.
- The constants of the branch junction,
  in `src/polnet/sample/filaments/actin/arp23/geom.py`,
  come from one rigid fit of the complete PDB entry 7TPT
  (the Arp2/3 complex and the 14 actin chains)
  against the moved 8F8P entry and `pdbs/8f8p_monomer.pdb`.
  The docstring of that module describes the frames and the fit.

**Files with a missing or non-standard header.** These `pdbs/` files do not
carry the PDB header of their entry:

- no header records at all: `3ipm.pdb` (ATOM, TER and END only),
  `6utj.pdb`;
- file starts at the HELIX records, without HEADER or REMARK: `4v4r.pdb`,
  `4v94.pdb`, `5mrc.pdb`;
- HEADER line with `XXXX` in place of the PDB ID: `2uv8.pdb`,
  `4v4r_30S.pdb`, `4v4r_50S.pdb`, `4v7r.pdb`.

For these files the PDB ID is given by the file name and by `pdb_id` in
`registry.yaml`.

**Format conversion.** Where a row lists a `pdbs/` file, the mmCIF file
was written from it with the same atoms and coordinates; it has fewer
mmCIF categories than the file served by RCSB and no revision history.
