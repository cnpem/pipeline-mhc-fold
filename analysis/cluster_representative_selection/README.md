# MHC heatmap pipeline

The `rmsd` and `tm-score` pipelines use the same TM-align data, but select representatives with opposite criteria:

- RMSD: lowest mean.
- TM-score: highest mean.

The `HLA Class Ia`, `HLA Class Ib`, `CD1`, and `MIC` classes are subdivided by `gene_name`. Groups with a single PDB structure receive that structure itself as the representative (RMSD 0 or TM-score 1, no pairs).

AFDB structures participate in the UMAP and in the mean calculations, but cannot be selected as representatives. Structures annotated as `SC` or `chimera` are also ineligible. Groups with no valid candidate are recorded in
`groups_without_representative_rmsd.csv` or
`groups_without_representative_tm_score.csv`.

## Execution order

For each metric:

1. `python separate_in_mapped_class.py`
2. `python <classes>/mean_rmsd_by_class.py` (RMSD) or `python tm-score_classes/mean_tmscore_by_class.py` (TM-score — named for the metric it actually ranks by, not `mean_rmsd_by_class.py`)
3. `python <classes>/correlation_pca_rmsd.py`
4. `python <classes>/heatmap_w_clustering.py`
5. `python <classes>/plot_pca_w_representatives.py`

The scripts can be called from any directory. New files are organized into:

- `<classes>/pairs/`: intragroup pairs and `class_members.csv`.
- `<classes>/results/`: representatives, tables, correlations, and figures.

The consolidated representative files are distinct per metric:

- RMSD: `top1_representatives_rmsd.csv`.
- TM-score: `top1_representatives_tm_score.csv`.

Figures and tables intended for sharing also include the metric in the
name. For example: `umap_representatives_rmsd.png` and
`umap_representatives_tm_score.png`.

`pipeline_common.py` concentrates validation, group names, and logic shared by both metrics.

The results of the previous version were preserved in
`<classes>/legacy_outputs_pre_gene_split/`. The old duplicated scripts were
preserved in `legacy_scripts/`.
