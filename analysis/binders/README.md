# MHC–binder interfaces

## Population

All interface analyses start from `data/binders/interface_analysis_curated.csv` (Rosetta metrics and curated classes):

- one record per `pdb_id`, with `interface_type == "full"`;
- interface energy −200 ≤ `dG_total` ≤ 0 REU (Rosetta rows only);
- `binder_class` tokens sorted and TCR chains written with Greek letters (`TCRα|TCRβ`).

Contact-based analyses also include `data/binders/rosetta_missing_supplement.csv`: complexes without Rosetta metrics, whose contacts are counted directly from the coordinates. Chain types (MHC, binder, peptide, lipid) come from `data/binders/chain_inventory.csv` and `data/annotations/binders_annotations_filtered.csv`.

The complexes contain the α1–α2 platform of the MHC. Contacts with α3 or β2-microglobulin are not counted.

## Execution order

Most of the analyses below are independent of each other once the canonical
population exists, but that population itself is built by a fixed chain of
steps. None of its inputs are versioned here (not even `data/binders/`) --
reproduce `data/structures/mhc_binder/` and `data/annotations/` from the
Zenodo deposit by running the pipeline, and
`analysis/redundancy/top1_representatives_tm_score.csv` +
`analysis/cluster_representative_selection/tm-score/tmalign_result_db_mhc_only_afdb_reviewed_new.csv`
by running those analyses first.

1. `python analysis/run.py chain-inventory` -- writes `chain_inventory.csv`
   and `interface_groups.csv` (the input of step 2).
2. `python analysis/run.py rosetta run` (one shard by default; `--shards N
   --shard-id i` on a cluster), then `python analysis/run.py rosetta merge`
   -- runs FastRelax + InterfaceAnalyzerMover per complex
   (`interface_analysis.py` -> `process_one_pdb.py` -> `relax_one_pdb.py` /
   `process_one_interface.py`, each a separate subprocess so a Rosetta
   segfault only loses one structure), then merges the shards into
   `interface_analysis.csv`.
3. `python analysis/run.py curation` -- syncs `interface_analysis.csv` with
   the hand-curated `curation/curated_classes.csv`, drops redundant PDB IDs
   (`removal_index.csv`), applies `curation/manual_class_overrides.csv`, and
   adds structures with a binder that Rosetta did not process
   (`rosetta_missing_supplement.csv`). Writes the two files everything below
   actually reads: `data/binders/interface_analysis_curated.csv` and
   `rosetta_missing_supplement.csv`.
4. Once step 3 exists, these are independent of each other (each reads the
   canonical population directly, or through `population.py`):
   `interface-composition`, `fig-ss-metrics`, `ligand-violins`,
   `chord-classes`, `contact-bfactor --grouping gene`,
   `contact-bfactor --grouping supergroup`.
5. `peptide-tcr` and `chord-atoms` need the `--grouping supergroup` groups
   from step 4 (`contact_bfactor/supergroup.py`), so run that first.

`representative-binders` is the one analysis outside this chain -- it only
needs `analysis/redundancy/top1_representatives_tm_score.csv` and can run at
any point.

## Analyses

| Command | Output |
|---|---|
| `interface-composition` | Amino-acid and secondary-structure composition of the interface, per binder and MHC class |
| `fig-ss-metrics` | Secondary structure, interface area, shape complementarity and H-bonds, per structure |
| `ligand-violins` | Binder contacts with the groove ligand, ligand exposure, and most/least buried ligands |
| `contact-bfactor` | Contact frequency written as B-factor on chain A, per MHC gene or per supergroup × binder class |
| `peptide-tcr` | TCR contact frequency per peptide position |
| `chord-classes` | Chord diagram of binder class × MHC class |
| `chord-atoms` | Chord diagrams of atom types in contact |
| `representative-binders` | One complex with a binder per MHC group |

## Contact frequency

A residue is in contact when at least 2 of its atoms are within the cutoff of the partner: 5 Å in `contact-bfactor --grouping gene` and `fig-ss-metrics`, 4 Å in `contact-bfactor --grouping supergroup`, `peptide-tcr`, `interface-composition` and `chord-atoms`. Each member of a group is aligned to the reference structure with TM-align, and the B-factor of a reference residue is the percentage of aligned members in which the equivalent residue touches the binder. The constants are at the top of each module.
