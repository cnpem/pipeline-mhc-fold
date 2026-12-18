# MHC–binder interfaces

## How to run this

Steps 1-3 build the shared input files every other analysis in this
folder reads. Run them in this exact order, once. After that, run step 4
in any order you like, then step 5 (it needs one of step 4's outputs).

None of the inputs below are versioned in this repo (not even
`data/binders/`): reproduce `data/structures/mhc_binder/` and
`data/annotations/` from the Zenodo deposit by running the pipeline, and
`analysis/redundancy/top1_representatives_tm_score.csv` +
`analysis/cluster_representative_selection/tm-score/tmalign_result_db_mhc_only_afdb_reviewed_new.csv`
by running those two analyses first.

**1. `python analysis/run.py chain-inventory`**
Writes `chain_inventory.csv` and `interface_groups.csv`. Step 2 needs
`interface_groups.csv`.

**2. `python analysis/run.py rosetta run`, then `python analysis/run.py rosetta merge`**
Runs FastRelax + InterfaceAnalyzerMover (PyRosetta) on each complex. One
shard by default; on a cluster use `--shards N --shard-id i`. Internally:
`interface_analysis.py` (orchestrator) calls `process_one_pdb.py` as a
separate subprocess for each structure, which calls `relax_one_pdb.py`
and `process_one_interface.py` -- each a separate subprocess, so a
Rosetta segfault only loses that one structure. `merge` then combines
the shards into `interface_analysis.csv`.

**3. `python analysis/run.py curation`**
Takes `interface_analysis.csv` from step 2 and:
- merges it with the hand-curated `curation/curated_classes.csv`;
- drops the redundant PDB IDs listed in `removal_index.csv`;
- applies manual fixes from `curation/manual_class_overrides.csv`;
- adds structures that have a binder but were never processed by Rosetta,
  as a separate table.

This is the step that writes the two files everything below actually
reads: `data/binders/interface_analysis_curated.csv` and
`data/binders/rosetta_missing_supplement.csv`.

**4. Any order, once step 3 is done:**
- `interface-composition`
- `fig-ss-metrics`
- `ligand-violins`
- `chord-classes`
- `contact-bfactor --grouping gene`
- `contact-bfactor --grouping supergroup` -- run this one before step 5

**5. Needs step 4's `contact-bfactor --grouping supergroup` output:**
- `peptide-tcr`
- `chord-atoms`

**Independent of all of the above:** `representative-binders` only needs
`analysis/redundancy/top1_representatives_tm_score.csv` -- it can run at
any point, before or after everything else here.

## What's in interface_analysis_curated.csv

One record per `pdb_id`:

- `interface_type == "full"`;
- interface energy −200 ≤ `dG_total` ≤ 0 REU (Rosetta rows only);
- `binder_class` tokens sorted and TCR chains written with Greek letters (`TCRα|TCRβ`).

The companion file `rosetta_missing_supplement.csv` holds complexes with a
binder but no Rosetta metrics; their contacts are counted directly from
the atomic coordinates instead. Chain types (MHC, binder, peptide, lipid)
come from `chain_inventory.csv` (step 1) and
`data/annotations/binders_annotations_filtered.csv`.

The complexes contain the α1–α2 platform of the MHC only. Contacts with
α3 or β2-microglobulin are not counted.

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
