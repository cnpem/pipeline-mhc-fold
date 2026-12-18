# MHC–binder interfaces

Characterizes the interface between each MHC structure and its
macromolecular binder (TCR, antibody, NK receptor, etc.): contact
frequency and composition, Rosetta interface energetics, and binder
engagement of any groove-bound ligand. Chain classification
(`chain-inventory`) is a prerequisite for all of these; selection of one
representative binder-bound structure per MHC group
(`representative-binders`) is independent, used elsewhere for
structural renders.

## Execution order

Steps 1-3 build the shared input files read by every other analysis in
this folder and must be run once, in this exact order. Step 4 analyses
are then independent of each other; step 5 requires one of step 4's
outputs.

Prerequisites for step 1, none versioned in this repository:
- `data/structures/mhc_binder/` and `data/annotations/`, reproducible
  from the Zenodo deposit by running the pipeline;
- `analysis/redundancy/top1_representatives_tm_score.csv` and
  `analysis/cluster_representative_selection/tm-score/tmalign_result_db_mhc_only_afdb_reviewed_new.csv`,
  reproducible by running those two analyses first.

**1. `python analysis/run.py chain-inventory`**
Reads the MHC-binder structures (`data/structures/mhc_binder/`) and the
two annotation tables (`data/annotations/{step9_annotations,
binders_annotations_filtered}.csv`). Writes `chain_inventory.csv` and
`interface_groups.csv`; the latter is required by step 2.

**2. `python analysis/run.py rosetta run`, then `python analysis/run.py rosetta merge`**
Reads `interface_groups.csv` (step 1) and the same structures and
annotations as step 1. Runs FastRelax followed by InterfaceAnalyzerMover
(PyRosetta) on each complex. One shard by default; `--shards N
--shard-id i` on a cluster. `interface_analysis.py` (orchestrator)
invokes `process_one_pdb.py` as a separate subprocess per structure,
which in turn invokes `relax_one_pdb.py` and `process_one_interface.py`
as separate subprocesses, so that a Rosetta segmentation fault affects
only one structure. `merge` combines the shards into
`interface_analysis.csv`.

**3. `python analysis/run.py curation`**
Processes `interface_analysis.csv` from step 2:
- merges it with the hand-curated `curation/curated_classes.csv`;
- removes the redundant PDB identifiers listed in `removal_index.csv`;
- applies manual corrections from `curation/manual_class_overrides.csv`;
- appends structures with a binder not processed by Rosetta, as a
  separate table.

This step writes the two files read by all subsequent analyses:
`data/binders/interface_analysis_curated.csv` and
`data/binders/rosetta_missing_supplement.csv`.

**4. Order-independent, once step 3 is complete:**
- `interface-composition`
- `fig-ss-metrics`
- `ligand-violins`
- `chord-classes`
- `contact-bfactor --grouping gene`
- `contact-bfactor --grouping supergroup` (required before step 5)

**5. Requires the `contact-bfactor --grouping supergroup` output of step 4:**
- `peptide-tcr`
- `chord-atoms`

**Independent of the above:** `representative-binders` requires only
`analysis/redundancy/top1_representatives_tm_score.csv` and may be run
at any point.

## Filtering of interface_analysis_curated.csv

The file written in step 3 does not contain one row per `pdb_id`:
Rosetta's InterfaceAnalyzerMover produces one row per `interface_type`
for each complex (groove alone, full assembly, etc.), and `dG_total` is
left unfiltered. Reading the file without applying the filters below
yields values inconsistent with every figure in this project, with no
error raised.

These filters are implemented independently in three locations
(`population.py`, `contact_bfactor/supergroup.py`, `fig_ss_metrics.py`,
each a separate copy rather than a shared import); a change to the
filter logic must be propagated to all three, or the analyses will
diverge silently.

1. retain only `interface_type == "full"`;
2. retain only interface energy −200 ≤ `dG_total` ≤ 0 REU (not applied
   to rows from `rosetta_missing_supplement.csv`, which carry no
   Rosetta energy term);
3. normalize `binder_class`: token order sorted, TCR chains written
   with Greek letters (`TCRα|TCRβ`).

The companion file `rosetta_missing_supplement.csv` (also written in
step 3) contains complexes with a binder but no Rosetta metrics; their
contacts are counted directly from atomic coordinates. Chain types
(MHC, binder, peptide, lipid) derive from `chain_inventory.csv` (step 1)
and `data/annotations/binders_annotations_filtered.csv`.

Complexes retain only the α1–α2 platform of the MHC; contacts with α3
or β2-microglobulin are not counted.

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

A residue is considered in contact when at least two of its atoms lie within the cutoff of the partner: 5 Å in `contact-bfactor --grouping gene` and `fig-ss-metrics`; 4 Å in `contact-bfactor --grouping supergroup`, `peptide-tcr`, `interface-composition`, and `chord-atoms`. Each group member is aligned to the reference structure by TM-align, and the B-factor of a reference residue is the percentage of aligned members in which the equivalent residue contacts the binder. The relevant constants are defined at the top of each module.
