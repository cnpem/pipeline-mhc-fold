# MHC–binder interfaces

## Population

All interface analyses start from `data/binders/interface_analysis_curated.csv` (Rosetta metrics and curated classes):

- one record per `pdb_id`, with `interface_type == "full"`;
- interface energy −200 ≤ `dG_total` ≤ 0 REU (Rosetta rows only);
- `binder_class` tokens sorted and TCR chains written with Greek letters (`TCRα|TCRβ`).

Contact-based analyses also include `data/binders/rosetta_missing_supplement.csv`: complexes without Rosetta metrics, whose contacts are counted directly from the coordinates. Chain types (MHC, binder, peptide, lipid) come from `data/binders/chain_inventory.csv` and `data/annotations/binders_annotations_filtered.csv`.

The complexes contain the α1–α2 platform of the MHC. Contacts with α3 or β2-microglobulin are not counted.

## Analyses

| Command | Output |
|---|---|
| `interface-composition` | Amino-acid and secondary-structure composition of the interface, per binder and MHC class |
| `fig-ss-metrics` | Combined figure: secondary structure, interface area, shape complementarity and H-bonds |
| `ss-metric-violins` | Shape complementarity and area by predominant secondary structure |
| `ligand-violins` | Binder contacts with the groove ligand, ligand exposure, and most/least buried ligands |
| `contact-bfactor` | Contact frequency written as B-factor on chain A, per MHC gene or per supergroup × binder class |
| `peptide-tcr` | TCR contact frequency per peptide position |
| `chord-classes` | Chord diagram of binder class × MHC class |
| `chord-atoms` | Chord diagrams of atom types in contact |
| `representative-binders` | One complex with a binder per MHC group |
| `diffusion-prep` | RFdiffusion trajectory ready for ChimeraX |

## Contact frequency

A residue is in contact when at least 2 of its atoms are within the cutoff of the partner: 5 Å in `contact-bfactor --grouping gene` and `fig-ss-metrics`, 4 Å in `contact-bfactor --grouping supergroup`, `peptide-tcr`, `interface-composition` and `chord-atoms`. Each member of a group is aligned to the reference structure with TM-align, and the B-factor of a reference residue is the percentage of aligned members in which the equivalent residue touches the binder. The constants are at the top of each module.

## ChimeraX scripts

`chimerax/` opens the results of these analyses: `gene_binder_panel.py` and `contact_panel.py` (contact frequency), `binder_photos.py` (representative complexes). Run them with `open <script>` inside ChimeraX.
