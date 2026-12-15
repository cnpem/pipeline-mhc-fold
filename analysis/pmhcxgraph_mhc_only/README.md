# pmhcxgraph_mhc_only

Pairwise structural-conservation analysis of representative MHC-fold proteins on the `mhc_only` dataset (chain A only, no peptide/ligand), using [MHCXGraph](https://pypi.org/project/MHCXGraph/). Run as a two-stage procedure: an initial screening of MHC-like representatives against the HLA Class Ia/Ib structure pools, followed by a final pairwise comparison across the expanded representative set (Cα-only node granularity, 10 Å edge distance threshold, RSA ≥ 0.1; see `manifest_pairwise_representative.json` for the full parameter set).

- `run_screening.py` runs the screening stage. It requires the input pools `HLA_Class_Ia/`, `HLA_Class_Ib/`, and `representatives-pairwise/` (PDB files), not included here as they are a gene-filtered subset of the structures already published in the dataset deposit.
- `manifest_pairwise_representative.json` documents the exact MHCXGraph parameters used.
- The heatmap/dendrogram renderer (`render_heatmap_fixed.py`) lives in `analysis/plots/`, shared with other analyses.
- `chimerax_pair_visualization/` contains ChimeraX scripts that visualize conserved-contact residues for specific structure pairs. `ARTICLE_PAIRS.md` documents 5 such pairs (HLA-A/CD1d, HLA-B/UL18, MR1/HLA-B, ZAG/HLA-B, HLA-E/HLA-A), with the corresponding graph JSON included under `output-pairwise-representatives/PAIRWISE/`. `view_article_pairs.py`'s `PAIRS` list currently reproduces only 4 of the 5 — the HLA-E/HLA-A pair still needs to be added to the script.
