# pmhcxgraph_mhc_only

MHCXGraph pairwise/screening analysis on the mhc_only dataset (chain A only, no peptide/ligand). See CLAUDE.md methodology notes for the full screening + pairwise-final procedure and the `rsa_filter=0.1` parameter choice.

- `run_screening.py` requires the input pools `HLA_Class_Ia/`, `HLA_Class_Ib/`, and `representatives-pairwise/` (PDB files), not included here since they are a gene-filtered subset of the structures already published in the dataset deposit (derivable from `step9/pdb/1_mhc_only` + `step9_annotations.csv` gene_name).
- `chimerax_pair_visualization/view_article_pairs.py` reproduces the 4 confirmed article pairs (see `ARTICLE_PAIRS.md`) using the small graph JSON files included under `output-pairwise-representatives/PAIRWISE/` (only the 4 pairs needed, not the full pairwise output).
