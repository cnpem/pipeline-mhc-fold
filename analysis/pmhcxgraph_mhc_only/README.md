# pmhcxgraph_mhc_only

MHCXGraph pairwise/screening analysis on the mhc_only dataset (chain A only, no peptide/ligand). See CLAUDE.md methodology notes for the full screening + pairwise-final procedure and the `rsa_filter=0.1` parameter choice.

- `run_screening.py` requires the input pools `HLA_Class_Ia/`, `HLA_Class_Ib/`, and `representatives-pairwise/` (PDB files), not included here since they are a gene-filtered subset of the structures already published in the dataset deposit (derivable from `step9/pdb/1_mhc_only` + `step9_annotations.csv` gene_name).
- The heatmap/dendrogram renderer (`render_heatmap_fixed.py`) now lives in `analysis/plots/` (shared with other analyses), not in this folder.
- `ARTICLE_PAIRS.md` documents 5 confirmed article pairs (HLA-A/CD1d, HLA-B/UL18, MR1/HLA-B, ZAG/HLA-B, HLA-E/HLA-A), and the graph JSON for all 5 is included under `output-pairwise-representatives/PAIRWISE/` (only the 5 pairs needed, not the full pairwise output). However, `chimerax_pair_visualization/view_article_pairs.py`'s `PAIRS` list currently only reproduces 4 of them — the 5th (HLA-E/HLA-A) is missing from the script and needs to be added.

**PENDING:** `chimerax_pair_visualization/` (the 5 rendered pair-contact figures) is not currently cited in any of the article's `.tex` files, despite `ARTICLE_PAIRS.md` listing them as user-confirmed. Kept in the repo for now; needs a decision after checking with the PI whether this analysis is worth keeping in the article/methodology. Also needs the `view_article_pairs.py` fix noted above regardless of that decision.
