# pipeline-mhc-fold

This repository contains the MHC data-processing pipeline and related analyses.

## Repository structure

- `pipeline/pdb_pipeline/`: Numbered pipeline steps for the PDB dataset (step0-step10), plus `supplementary_scripts/` for one-off verification/audit utilities that consume PDB pipeline outputs.
- `pipeline/afdb_pipeline/`: Numbered pipeline steps for the AFDB dataset.
- `analysis/`: Related analyses that are not part of the numbered pipeline.

## Analyses

- `analysis/cluster_representative_selection/`: Selection of representative structures from clusters.
