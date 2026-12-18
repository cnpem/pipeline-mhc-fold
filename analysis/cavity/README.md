# MHC groove cavity detection and characterization

Detects and characterizes the peptide-binding groove cavity of each
MHC-fold structure with pyKVFinder, and quantifies the extent to which a
bound ligand fills that cavity relative to its ligand-free volume.

## Requirements

- `data/structures/mhc_only/`: the ligand-free, aligned MHC structures
  (not versioned in this repository; reproducible from the Zenodo
  deposit by running the pipeline).
- `data/structures/mhc_ligands/`: the MHC + groove ligand structures
  (binder excluded), for the fill-ratio analysis (`cavity/ligands/`),
  aligned in the same reference frame as `mhc_only/`.
- `pipeline/pdb_pipeline/step4/1ao7_pep_only_CA.pdb`: the fixed reference
  peptide (Cα atoms only, from the aligned 1AO7 structure) used to
  identify which pyKVFinder cavity corresponds to the groove.
- The pyKVFinder Python package.

**The parameters below are the values actually used to generate the
dataset; they differ from the scripts' own argparse defaults and must be
supplied explicitly.**

## Execution order

**1. `python3 run_kvfinder_batch_v3.py`**
```
--in-dir             data/structures/mhc_only/
--out-dir            <kvfinder output root>
--probe-in           1.4
--probe-out          6.0
--volume-cutoff      30
--removal-distance   1.8
```
Runs pyKVFinder on each structure in `--in-dir`, writing one subfolder
per structure under `--out-dir` (`results.toml`, `cavity.pdb`). pyKVFinder
detects every cavity in the structure, not only the groove; step 2
restricts the result to the groove-relevant one.

**2. `python3 filter_cavities.py`**
```
--kvfinder-root   output of step 1
--peptide-ca-pdb  pipeline/pdb_pipeline/step4/1ao7_pep_only_CA.pdb
--cutoff          1.0
--write-filtered-pdb
--out-csv         groove_cavities_summary.csv
```
Retains only the cavities with at least one point within `--cutoff` Å of
any Cα atom of the reference peptide; structures with none passing this
filter are recorded with no groove cavity. When more than one cavity
passes the filter for a structure, volume and area are summed, maximum
depth is the largest value among them, and mean depth/hydropathy are
combined as a volume-weighted average. Writes one row per structure to
`groove_cavities_summary.csv`.

**3. `python3 mhc_groove_cavity_characterization.py`**
```
--cavities     groove_cavities_summary.csv (step 2)
--annotations  step9_annotations.csv
--helices      pdb_helix_info.csv (optional; from analysis/helices/, enables the volume-vs-helix panel)
--exclude_ids       9C96,9LLU
--exclude_class     "HLA Class Ia SC,MR1 SC,CD SC,CD chimera"
```
Produces the volume/depth scatter plots (by class, by binding status, by
gene, and optionally volume vs. helix openness) and the consolidated
cavity measurements table used downstream.

**4. Fill ratio (ligand occupancy of the groove), a parallel branch reusing steps 1-2:**
- `python3 ligands/run_kvfinder_batch_mhc_all.py --in-dir data/structures/mhc_ligands/`
  -- same parameters as step 1, run instead on the MHC + groove ligand
  structures (binder excluded).
- `python3 filter_cavities.py` -- same parameters as step 2, run on that
  output, producing a second `groove_cavities_summary.csv` for the
  ligand-bound structures.
- `python3 ligands/mhc_groove_fill_ratio.py --cavities-only <step 2 output> --cavities-all <ligand-bound output above> --annotations step9_annotations.csv --exclude_ids 9C96,9LLU --exclude_class "HLA Class Ia SC,MR1 SC,CD SC,CD chimera"`
  computes, per structure, `fill_ratio = volume_ligand-bound /
  volume_ligand-free`; structures with no detectable cavity once the
  ligand is present are recorded as an undefined ratio, not zero.

## Exclusions

`--exclude_ids 9C96,9LLU` and `--exclude_class "HLA Class Ia SC,MR1 SC,CD
SC,CD chimera"` are applied uniformly across steps 3 and 4, matching the
project-wide outlier and single-chain/chimera exclusion rule.
