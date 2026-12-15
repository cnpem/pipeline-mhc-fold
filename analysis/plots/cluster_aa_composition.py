#!/usr/bin/env python3
"""
Hierarchical clustering of MHC/MHC-like classes based on amino acid
composition (%) per class, parsed from a helix_statistics_*.txt file.

Distance matrix options (--metric):
  - euclidean_std   : z-score standardize each AA column, then Euclidean.
                       Works with any linkage method, including 'ward'.
  - correlation     : 1 - Pearson correlation between class profiles
                       (shape similarity, ignores overall magnitude).
                       Use linkage method 'average' or 'complete' (NOT ward).
  - aitchison       : compositional-data-appropriate distance. Adds a
                       pseudo-count to zero entries, applies a centered
                       log-ratio (CLR) transform, then Euclidean distance
                       in CLR space. Use with 'average'/'complete'/'ward'.

NOTE on 'ward': scipy's ward linkage assumes true Euclidean geometry.
Passing it a non-Euclidean precomputed distance matrix (e.g. correlation)
is not mathematically valid, even though scipy won't stop you. For
correlation-based distance, use 'average' or 'complete' linkage instead.
"""

import re
import argparse
import numpy as np
import pandas as pd
import seaborn as sns
from scipy.spatial.distance import pdist, squareform
from scipy.cluster.hierarchy import linkage, dendrogram
import matplotlib.pyplot as plt

# NEW: base font standardized with the v6 violin/scatter plots (user
# decision, 2026-09-09) -- this script only had fontsize on the clustermap (13,
# 11, 12, inconsistent mix) and nothing on the simple dendrogram (default 10pt).
BASE_FONT_SIZE = 14

# Same AA order/classification used in plot_aa_heatmap.py (classic
# biochemical grouping), kept here only for consistent column ordering
# in outputs -- does not affect the distance calculation itself.
AA_ORDER = [
    'GLY', 'ALA', 'VAL', 'LEU', 'ILE', 'PRO', 'MET',
    'PHE', 'TYR', 'TRP',
    'SER', 'THR', 'CYS', 'ASN', 'GLN',
    'ASP', 'GLU',
    'LYS', 'ARG', 'HIS'
]


def parse_txt(txt_file):
    data = {}
    current_group = None
    with open(txt_file, "r") as f:
        for line in f:
            line = line.strip()
            if line.startswith("Group:"):
                current_group = line.replace("Group:", "").strip()
                data[current_group] = {aa: 0.0 for aa in AA_ORDER}
            match = re.match(r".+\((\w{3})\)\s*:\s*([\d\.]+)%", line)
            if match and current_group:
                aa = match.group(1)
                value = float(match.group(2))
                if aa in AA_ORDER:
                    data[current_group][aa] = value
    return data


def build_dataframe(txt_file):
    data = parse_txt(txt_file)
    if not data:
        raise ValueError(f"No groups found in {txt_file}. Check file format.")
    df = pd.DataFrame.from_dict(data, orient="index")[AA_ORDER]
    return df


def compute_distance_matrix(df, metric="euclidean_std", pseudocount=0.1):
    """
    Returns (dist_condensed, dist_square_df, feature_matrix_used)
    dist_condensed: condensed distance array, suitable for scipy `linkage`.
    dist_square_df: labeled square DataFrame, for inspection/export.
    """
    labels = df.index.tolist()

    if metric == "euclidean_std":
        # z-score standardize each AA column (feature) across classes
        X = (df - df.mean()) / df.std(ddof=0)
        X = X.fillna(0.0)  # if a column has zero variance across classes
        dist_condensed = pdist(X.values, metric="euclidean")

    elif metric == "correlation":
        X = df.copy()
        dist_condensed = pdist(X.values, metric="correlation")

    elif metric == "aitchison":
        # Add pseudo-count to avoid log(0); renormalize rows to sum to 1
        X = df.values.astype(float) + pseudocount
        X = X / X.sum(axis=1, keepdims=True)
        logX = np.log(X)
        clr = logX - logX.mean(axis=1, keepdims=True)  # centered log-ratio
        X = pd.DataFrame(clr, index=df.index, columns=df.columns)
        dist_condensed = pdist(X.values, metric="euclidean")

    else:
        raise ValueError(f"Unknown metric: {metric}")

    dist_square = squareform(dist_condensed)
    dist_square_df = pd.DataFrame(dist_square, index=labels, columns=labels)
    return dist_condensed, dist_square_df, X


def plot_dendrogram(dist_condensed, labels, method, output_path, title):
    Z = linkage(dist_condensed, method=method)
    plt.figure(figsize=(10, 6))
    dendrogram(Z, labels=labels, leaf_rotation=90, leaf_font_size=BASE_FONT_SIZE - 1)
    plt.title(title, fontsize=BASE_FONT_SIZE + 1, fontweight="bold")
    plt.ylabel("Distance", fontsize=BASE_FONT_SIZE)
    plt.yticks(fontsize=BASE_FONT_SIZE - 1)
    plt.tight_layout()
    plt.savefig(output_path, dpi=300, bbox_inches="tight")
    plt.close()
    print(f"Saved dendrogram: {output_path}")
    return Z


def plot_distance_clustermap(dist_square_df, Z, output_path, title):
    """
    Heatmap of the distance matrix (classes x classes, symmetric) with
    a dendrogram on both edges (rows and columns), using the same Z --
    same pattern as version3_09-07-2026/pmhcxgraph/.../create_heatmaps.py
    (row_linkage == col_linkage for a symmetric matrix).

    This is distinct from the AA composition heatmap (plot_heatmap.py): here
    the value of each cell is the distance between a pair of classes, not %AA.
    """
    grid = sns.clustermap(
        dist_square_df,
        cmap="viridis_r",
        row_linkage=Z,
        col_linkage=Z,
        figsize=(10, 9),
        dendrogram_ratio=0.15,
        cbar_kws={"label": "Distance"},
        xticklabels=True,
        yticklabels=True,
        tree_kws={"linewidths": 1.0},
    )
    grid.ax_heatmap.set_xticklabels(grid.ax_heatmap.get_xticklabels(), rotation=45, ha="right", fontsize=BASE_FONT_SIZE - 1)
    grid.ax_heatmap.set_yticklabels(grid.ax_heatmap.get_yticklabels(), fontsize=BASE_FONT_SIZE - 1)
    grid.cax.tick_params(labelsize=BASE_FONT_SIZE - 1)
    grid.cax.set_ylabel(grid.cax.get_ylabel(), fontsize=BASE_FONT_SIZE)
    grid.fig.suptitle(title, y=1.02, fontsize=BASE_FONT_SIZE + 1, fontweight="bold")
    grid.savefig(output_path, dpi=300, bbox_inches="tight")
    plt.close(grid.fig)
    print(f"Saved distance clustermap: {output_path}")


def main():
    parser = argparse.ArgumentParser(
        description="Cluster MHC/MHC-like classes by amino acid composition."
    )
    parser.add_argument("--input", required=True,
                         help="Path to helix_statistics_*.txt file.")
    parser.add_argument("--metric", default="euclidean_std",
                         choices=["euclidean_std", "correlation", "aitchison"],
                         help="Distance metric (default: euclidean_std).")
    parser.add_argument("--linkage-method", default="average",
                         choices=["single", "complete", "average", "ward"],
                         help="Linkage method (default: average). "
                              "Use 'ward' ONLY with euclidean_std or aitchison, "
                              "never with correlation.")
    parser.add_argument("--dist-csv", default=None,
                         help="Optional path to save the square distance matrix as CSV.")
    parser.add_argument("--output", required=True,
                         help="Path for the output dendrogram PNG.")
    parser.add_argument("--output-distance-heatmap", default=None,
                         help="Optional path for the distance-matrix heatmap "
                              "with dendrograms on both edges (row and column).")
    parser.add_argument("--title", default="Hierarchical Clustering of AA Composition")
    args = parser.parse_args()

    if args.metric == "correlation" and args.linkage_method == "ward":
        raise ValueError(
            "Ward linkage requires true Euclidean distance; it is not valid "
            "with 'correlation' distance. Use 'average' or 'complete' instead."
        )

    df = build_dataframe(args.input)
    dist_condensed, dist_square_df, _ = compute_distance_matrix(df, metric=args.metric)

    if args.dist_csv:
        dist_square_df.to_csv(args.dist_csv)
        print(f"Saved distance matrix: {args.dist_csv}")

    Z = plot_dendrogram(dist_condensed, df.index.tolist(), args.linkage_method,
                         args.output, args.title)

    if args.output_distance_heatmap:
        plot_distance_clustermap(dist_square_df, Z, args.output_distance_heatmap, args.title)


if __name__ == "__main__":
    main()
