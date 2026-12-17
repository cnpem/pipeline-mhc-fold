# pipeline-mhc-fold

This repository contains the MHC data-processing pipeline and related analyses.

## Repository structure

- `pipeline/pdb_pipeline/`: Numbered pipeline steps for the PDB dataset (step0-step10), plus `supplementary_scripts/` for one-off verification/audit utilities that consume PDB pipeline outputs.
- `pipeline/afdb_pipeline/`: Numbered pipeline steps for the AFDB dataset.
- `analysis/`: Related analyses that are not part of the numbered pipeline.

## Analyses

- `analysis/afdb_similarity/`: Closest same-class PDB structure of each AlphaFold model.
- `analysis/apo_bound_comparison/`: Comparison of naturally ligand-free (apo) MHC homolog structures against their best-matching ligand-bound counterparts.
- `analysis/binders/`: MHC–binder interfaces: composition, Rosetta metrics, contact-frequency maps, peptide–TCR contacts and chord diagrams.
- `analysis/cavity/`: Detection and characterization of ligand-binding cavities in the MHC groove (pyKVFinder), including the residual cavity ratio for ligand-bound structures (`cavity/ligands/`).
- `analysis/cluster_representative_selection/`: Selection of representative structures from clusters.
- `analysis/electrostatics/`: Surface electrostatics (PDB2PQR + APBS) of the representative structures.
- `analysis/glycosylation/`: Identification and characterization of N-linked glycosylation sites across the MHC-fold dataset.
- `analysis/helices/`: Alignment-based detection of the MHC α1/α2 groove helices and their amino-acid composition.
- `analysis/hla_alleles/`: Classification of classical HLA-I structures into allele groups (first-field resolution) via title mining and sequence comparison against IPD-IMGT/HLA.
- `analysis/plots/`: Shared/generic plotting and rendering scripts reused across multiple analyses and figures, named by the article figure they produce where applicable.
- `analysis/pmhcxgraph_mhc_only/`: Structural-conservation analysis across MHC homologs using MHCXGraph (screening + pairwise comparison).
- `analysis/redundancy/`: Identification and removal of redundant PDB complexes for analyses sensitive to overrepresentation.
- `analysis/resolution/`: Experimental resolution (PDB) and mean pLDDT (AFDB) distributions across the dataset.
- `analysis/secondary_structure/`: Per-residue-position secondary-structure composition (helix/strand/loop) across MHC homolog families.
- `analysis/umap/`: UMAP projection of the structural landscape of MHC-fold proteins and their binding partners.

Several of these analyses share `analysis/common/` and `analysis/data/` and run through `python analysis/run.py <analysis>`; see [analysis/README.md](analysis/README.md).
