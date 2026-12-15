#!/usr/bin/env python3

import os
import argparse
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from sklearn.cluster import DBSCAN
import plotly.express as px


def infer_axes(df, method):
    method = method.lower()

    if method == "pca":
        return "PC1", "PC2"
    elif method == "umap":
        return "UMAP1", "UMAP2"
    elif method == "mds":
        return "MDS1", "MDS2"

    raise ValueError(
        "method must be 'pca', 'umap', or 'mds'"
    )


def get_axis_labels(df, x_col, y_col, method):
    method = method.lower()

    if method == "pca":
        if (
            "explained_variance_PC1" in df.columns
            and "explained_variance_PC2" in df.columns
        ):
            var1 = df["explained_variance_PC1"].dropna()
            var2 = df["explained_variance_PC2"].dropna()

            if not var1.empty and not var2.empty:
                return (
                    f"PC1 ({var1.iloc[0] * 100:.1f}%)",
                    f"PC2 ({var2.iloc[0] * 100:.1f}%)"
                )

    elif method == "mds":
        if (
            "positive_eigenvalue_fraction_MDS1" in df.columns
            and "positive_eigenvalue_fraction_MDS2" in df.columns
        ):
            var1 = df["positive_eigenvalue_fraction_MDS1"].dropna()
            var2 = df["positive_eigenvalue_fraction_MDS2"].dropna()

            if not var1.empty and not var2.empty:
                return (
                    f"MDS1 ({var1.iloc[0] * 100:.1f}%)",
                    f"MDS2 ({var2.iloc[0] * 100:.1f}%)"
                )

    return x_col, y_col


def add_dbscan_clusters(df, x_col, y_col, eps=0.2, min_samples=5):
    df = df.copy()
    db = DBSCAN(eps=eps, min_samples=min_samples)
    df["cluster"] = db.fit_predict(df[[x_col, y_col]]).astype(str)
    return df


def plot_static(
    df,
    x_col,
    y_col,
    color_col,
    output_file,
    title,
    xlabel,
    ylabel,
    label_points=False,
    label_col="id"
):
    fig, ax = plt.subplots(figsize=(8, 6))

    categories = sorted(df[color_col].dropna().astype(str).unique())
    cmap = plt.get_cmap("tab20")
    colors = cmap(np.linspace(0, 1, max(len(categories), 1)))

    marker_map = {
        "pdb": "o",
        "af": "^",
        "unknown": "o"
    }

    if "source" not in df.columns:
        df = df.copy()
        df["source"] = "unknown"

    for cat, color in zip(categories, colors):
        cat_subset = df[df[color_col].astype(str) == cat]

        for source, marker in marker_map.items():
            subset = cat_subset[
                cat_subset["source"].astype(str).str.lower() == source
            ]

            if subset.empty:
                continue

            ax.scatter(
                subset[x_col],
                subset[y_col],
                label=f"{cat} ({source})",
                color=color,
                marker=marker,
                alpha=0.85,
                s=60,
                edgecolor="black",
                linewidth=0.3
            )

    if label_points:
        for _, row in df.iterrows():
            ax.text(
                row[x_col],
                row[y_col],
                str(row[label_col]),
                fontsize=6,
                alpha=0.7
            )

    ax.set_xlabel(xlabel, fontsize=16)
    ax.set_ylabel(ylabel, fontsize=16)
    ax.set_title(title, fontsize=16)
    ax.tick_params(labelsize=13)
    ax.grid(linestyle="--", alpha=0.3)

    handles, labels = ax.get_legend_handles_labels()
    if handles:
        ax.legend(
            handles,
            labels,
            title=f"{color_col} / source",
            fontsize=7,
            title_fontsize=8,
            loc="center left",
            bbox_to_anchor=(1.02, 0.5),
            frameon=False
        )

    ax.text(
        0.02,
        0.95,
        f"n = {len(df)}",
        transform=ax.transAxes,
        fontsize=12,
        verticalalignment="top"
    )

    plt.tight_layout()
    plt.savefig(output_file, dpi=300, bbox_inches="tight")
    plt.close()


def plot_interactive(
    df,
    x_col,
    y_col,
    color_col,
    output_file,
    title,
    xlabel,
    ylabel
):
    if "source" not in df.columns:
        df = df.copy()
        df["source"] = "unknown"

    hover_cols = [
        c for c in [
            "id",
            "source",
            "pdb_id",
            "gene_name",
            "mapped_class",
            "mapped_superclass",
            "mhc_bound_state",
            "cluster"
        ]
        if c in df.columns
    ]

    fig = px.scatter(
        df,
        x=x_col,
        y=y_col,
        color=color_col,
        symbol="source",
        symbol_map={
            "pdb": "circle",
            "af": "triangle-up",
            "unknown": "circle"
        },
        hover_data=hover_cols,
        width=950,
        height=750,
        title=title
    )

    fig.update_traces(
        marker=dict(
            size=8,
            opacity=0.85,
            line=dict(width=0.5, color="black")
        )
    )

    fig.update_layout(
        template="plotly_white",
        legend_title_text=f"{color_col} / source",
        xaxis_title=xlabel,
        yaxis_title=ylabel
    )

    fig.add_annotation(
        text=f"n = {len(df)}",
        xref="paper",
        yref="paper",
        x=0.02,
        y=0.95,
        showarrow=False,
        font=dict(size=13)
    )

    fig.write_html(output_file)


def main():
    parser = argparse.ArgumentParser(
        description="Generate static and interactive PCA/UMAP/MDS scatter plots."
    )

    parser.add_argument("--coords-csv", required=True)
    parser.add_argument("--method", choices=["pca", "umap", "mds"], required=True)
    parser.add_argument("--output-dir", required=True)

    parser.add_argument(
        "--color-cols",
        nargs="+",
        default=[
            "gene_name",
            "mapped_class",
            "mapped_superclass",
            "source",
            "mhc_bound_state"
        ],
        help="Columns to use for coloring plots."
    )

    parser.add_argument(
        "--label-points",
        action="store_true",
        help="Add point labels to static PNG plots."
    )

    parser.add_argument(
        "--label-col",
        default="id",
        help="Column used for point labels. Default: id"
    )

    parser.add_argument(
        "--dbscan",
        action="store_true",
        help="Run DBSCAN on the 2D coordinates and add cluster labels."
    )

    parser.add_argument("--dbscan-eps", type=float, default=0.2)
    parser.add_argument("--dbscan-min-samples", type=int, default=5)

    args = parser.parse_args()

    os.makedirs(args.output_dir, exist_ok=True)

    df = pd.read_csv(args.coords_csv)

    x_col, y_col = infer_axes(df, args.method)

    if x_col not in df.columns or y_col not in df.columns:
        raise ValueError(
            f"Could not find columns {x_col} and {y_col} in {args.coords_csv}"
        )

    xlabel, ylabel = get_axis_labels(df, x_col, y_col, args.method)

    if args.dbscan:
        df = add_dbscan_clusters(
            df,
            x_col=x_col,
            y_col=y_col,
            eps=args.dbscan_eps,
            min_samples=args.dbscan_min_samples
        )

        cluster_file = os.path.join(
            args.output_dir,
            f"{args.method}_coordinates_with_clusters.csv"
        )
        df.to_csv(cluster_file, index=False)
        print(f"[✓] Saved clustered coordinates: {cluster_file}")

    for color_col in args.color_cols:
        if color_col not in df.columns:
            print(f"[!] Skipping '{color_col}': column not found.")
            continue

        safe_color = color_col.replace(" ", "_")

        png_file = os.path.join(
            args.output_dir,
            f"{args.method}_scatter_by_{safe_color}.png"
        )

        html_file = os.path.join(
            args.output_dir,
            f"{args.method}_scatter_by_{safe_color}.html"
        )

        method_name = {
            "pca": "PCA",
            "umap": "UMAP",
            "mds": "Classical MDS"
        }[args.method.lower()]

        title = (
            f"{method_name} of TM-score similarities — "
            f"colored by {color_col}"
        )

        plot_static(
            df=df,
            x_col=x_col,
            y_col=y_col,
            color_col=color_col,
            output_file=png_file,
            title=title,
            xlabel=xlabel,
            ylabel=ylabel,
            label_points=args.label_points,
            label_col=args.label_col
        )

        plot_interactive(
            df=df,
            x_col=x_col,
            y_col=y_col,
            color_col=color_col,
            output_file=html_file,
            title=title,
            xlabel=xlabel,
            ylabel=ylabel
        )

        print(f"[✓] Saved PNG:  {png_file}")
        print(f"[✓] Saved HTML: {html_file}")

    print("[✓] Finished plotting.")


if __name__ == "__main__":
    main()
