#!/usr/bin/env python3
"""
Generates the hierarchical heatmap (representatives-pairwise) reusing the
internal functions of MHCXGraph.scripts.create_heatmaps, but fixing the known
sns.clustermap bug that breaks with many structures (even with
component_count_matrix.csv/distance_matrix.csv already saved correctly by
`MHCXGraph heatmap`): set_xticklabels()/set_yticklabels() without explicit
set_xticks()/set_yticks() beforehand causes "FixedLocator locations != labels"
when matplotlib decides to auto-space the ticks (happens from ~40 labels on).

Usage:
    python render_heatmap_fixed.py -i output-pairwise-representatives -n representatives_pairwise_heatmap_v2
"""
import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd
import seaborn as sns

from MHCXGraph.scripts.create_heatmaps import (
    build_component_matrix,
    build_ratio_matrix,
    calculate_linkage,
    create_distance_matrix,
)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--input-dir", "-i", required=True)
    p.add_argument("--name", "-n", default="heatmap")
    p.add_argument("--fig-size", type=float, default=None,
                   help="Figure size (square); default scales with the number of structures.")
    args = p.parse_args()

    input_dir = Path(args.input_dir)
    component_matrix_path = input_dir / "component_count_matrix.csv"

    distance_dataframe = create_distance_matrix(component_matrix_path)
    distance_dataframe.to_csv(input_dir / "distance_matrix.csv")

    labels = distance_dataframe.index.tolist()
    n = len(labels)
    linkage_matrix = calculate_linkage(distance_dataframe)

    comp_df = pd.read_csv(component_matrix_path)
    comp_df_full = build_component_matrix(comp_df)
    ratio_df_full = build_ratio_matrix(comp_df)

    fig_size = args.fig_size or max(10, n * 0.32)

    cluster_grid = sns.clustermap(
        ratio_df_full,
        cmap="viridis",
        row_linkage=linkage_matrix,
        col_linkage=linkage_matrix,
        figsize=(fig_size, fig_size),
        # NEW: left (row) dendrogram removed visually --
        # ratio kept symmetric (0.15/0.15, same as the original) because
        # `heatmap_axis.set_aspect("equal")` further below depends on this
        # proportion to align the heatmap with the top dendrogram; reducing
        # only the row ratio (previous attempt) misaligned the two,
        # leaving "loose ends" on the top dendrogram's leaves. The
        # left dendrogram is only hidden via set_visible(False) right
        # below, without changing any layout proportion (user
        # decision, 2026-09-09).
        dendrogram_ratio=0.15,
        # NEW: narrower colorbar (0.05 -> 0.02 of the figure width) and
        # larger fonts (user decision, 2026-09-09).
        cbar_pos=(0.06, 0.8, 0.02, 0.18),  # NEW: closer to the heatmap (0.02 -> 0.10), making use of the space from the hidden dendrogram (user decision, 2026-09-09)
        cbar_kws={"label": "Similarity index"},
    )
    cluster_grid.ax_row_dendrogram.set_visible(False)
    cluster_grid.cax.tick_params(labelsize=12)
    cluster_grid.cax.set_ylabel("Similarity index", fontsize=14)

    row_order = cluster_grid.dendrogram_row.reordered_ind
    ordered_labels = [labels[i] for i in row_order]

    component_ordered = comp_df_full.reindex(index=ordered_labels, columns=ordered_labels)

    heatmap_axis = cluster_grid.ax_heatmap
    # NEW: fixes the ticks explicitly before setting the labels -- without this,
    # sns.clustermap can auto-reduce the number of ticks (FixedLocator) and
    # set_xticklabels() with N labels breaks (bug reported in MHCXGraph
    # create_heatmaps.py, happens from ~40 structures on).
    heatmap_axis.set_xticks([i + 0.5 for i in range(n)])
    heatmap_axis.set_yticks([i + 0.5 for i in range(n)])
    heatmap_axis.set_xticklabels(ordered_labels, fontsize=12, rotation=90)
    heatmap_axis.set_yticklabels(ordered_labels, fontsize=12, rotation=0)
    # NEW: forces the n x n matrix to be drawn with square cells --
    # without this, the heatmap panel ends up rectangular even with a square
    # figsize, because sns.clustermap reserves asymmetric space for the
    # dendrograms (only on top/left) and for the colorbar (only on the right).
    heatmap_axis.set_aspect("equal")

    for row_index in range(n):
        for col_index in range(n):
            value = component_ordered.iloc[row_index, col_index]
            heatmap_axis.text(
                col_index + 0.5, row_index + 0.5, f"{int(value)}",
                horizontalalignment="center", verticalalignment="center",
                fontsize=8, color="black",
            )

    out_file = input_dir / args.name
    if not str(out_file).endswith((".png", ".pdf")):
        out_file = out_file.with_suffix(".png")
    cluster_grid.fig.savefig(out_file, dpi=300, bbox_inches="tight")
    plt.close(cluster_grid.fig)
    print(f"Heatmap saved: {out_file}")


if __name__ == "__main__":
    main()
