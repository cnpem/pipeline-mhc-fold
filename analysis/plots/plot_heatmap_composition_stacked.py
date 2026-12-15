#!/usr/bin/env python3
"""
Combined heatmap: individual AA composition (20 residues) stacked
directly above the polarity-group heatmap (5 groups) -- same
columns (class/gene), aligned between the two panels, separated only by a
blank space (user decision, 2026-09-10). Reads the same
helix_statistics_*.txt file as plot_heatmap.py/plot_heatmap_grouped_polarity.py,
reusing the logic of both (direct import, no duplication).

Usage:
    python plot_heatmap_composition_stacked.py \\
        --input current/helix_statistics_class.txt \\
        --output current/heatmap_aa_composition_stacked.png \\
        --title-top "Amino Acid Composition per Family" \\
        --title-bottom "Amino Acid Polarity Composition per Family"
"""

import sys
import argparse
from pathlib import Path

import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt

sys.path.insert(0, str(Path(__file__).parent / "legacy_dssp" / "plots"))
from plot_heatmap import (  # noqa: E402
    parse_txt, AA_ORDER, ORDERED_CLASSES, GENE_ORDER,
    GROUP_COLORS as AA_GROUP_COLORS, BASE_FONT_SIZE,
)
from plot_heatmap_grouped_polarity import (  # noqa: E402
    GROUP_ORDER, build_grouped_dataframe, GROUP_COLORS as POLARITY_GROUP_COLORS,
)


def order_classes(index):
    """Same criterion as plot_heatmap.py/plot_heatmap_grouped_polarity.py:
    picks the canonical list (class or gene) that matches best."""
    class_matches = sum(1 for c in index if c in ORDERED_CLASSES)
    gene_matches = sum(1 for c in index if c in GENE_ORDER)
    canonical = GENE_ORDER if gene_matches > class_matches else ORDERED_CLASSES
    ordered = [c for c in canonical if c in index]
    ordered += [c for c in index if c not in ordered]
    return ordered


def _style_heatmap_axis(ax, group_colors, x_labels=True):
    for tick_label in ax.get_yticklabels():
        key = tick_label.get_text()
        if key in group_colors:
            tick_label.set_color(group_colors[key])
    plt.setp(ax.get_yticklabels(), rotation=0, fontsize=BASE_FONT_SIZE - 1)
    if x_labels:
        plt.setp(ax.get_xticklabels(), rotation=45, ha="right", fontsize=BASE_FONT_SIZE - 1)
    else:
        # NEW: class labels removed from the top panel (user
        # decision, 2026-09-10) -- they already appear in the bottom panel, the two
        # share the same columns.
        ax.tick_params(axis="x", labelbottom=False, bottom=False)
    cbar = ax.collections[0].colorbar
    cbar.ax.tick_params(labelsize=BASE_FONT_SIZE - 1)
    cbar.set_label(cbar.ax.get_ylabel(), fontsize=BASE_FONT_SIZE)


def plot_stacked(data, title_top, title_bottom, output_path):
    aa_df = pd.DataFrame.from_dict(data, orient="index")[AA_ORDER]
    group_df = build_grouped_dataframe(data)

    ordered = order_classes(aa_df.index)
    aa_df = aa_df.loc[ordered].T
    group_df = group_df.loc[ordered].T

    n_cols = aa_df.shape[1]
    fig_width = max(6, 0.25 * n_cols + 3)  # NEW: 0.45 -> 0.35 -> 0.25, even narrower (user decision, 2026-09-10)

    # NEW: height of the individual AA panel reduced (no longer a fixed 14in
    # as in plot_heatmap.py) so it fits stacked with the group panel
    # right below it, separated only by blank space -- user decision,
    # 2026-09-10. height_ratios is not 1:1 proportional to the number of rows
    # (20 vs 5): the bottom panel gets more relative height per row to
    # stay readable even compact.
    fig = plt.figure(figsize=(fig_width, 14))  # NEW: 11 -> 14, taller (user decision, 2026-09-10)
    gs = fig.add_gridspec(
        nrows=2, ncols=1,
        height_ratios=[len(AA_ORDER), len(GROUP_ORDER) * 1.6],
        hspace=0.15,
    )
    ax_top = fig.add_subplot(gs[0])
    ax_bottom = fig.add_subplot(gs[1])

    sns.heatmap(
        aa_df, cmap="viridis", linewidths=0.5, linecolor="white",
        cbar_kws={"label": "Composition (%)", "fraction": 0.04, "aspect": 40},
        ax=ax_top,
    )
    # NEW: titles removed from both panels (user decision, 2026-09-10)
    _style_heatmap_axis(ax_top, AA_GROUP_COLORS, x_labels=False)

    sns.heatmap(
        group_df, cmap="viridis", linewidths=0.5, linecolor="white",
        cbar_kws={"label": "Composition (%)", "fraction": 0.04, "aspect": 40},
        ax=ax_bottom,
    )
    _style_heatmap_axis(ax_bottom, POLARITY_GROUP_COLORS, x_labels=True)

    fig.savefig(output_path, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved: {output_path}")


def main():
    parser = argparse.ArgumentParser(
        description="Stacked heatmap: individual AA composition above polarity-group composition."
    )
    parser.add_argument("--input", required=True,
        help="Path to helix_statistics_*.txt file (output of get_helix_aminoacids_v2.py).")
    parser.add_argument("--output", required=True,
        help="Path for the output PNG file.")
    parser.add_argument("--title-top", default="Amino Acid Composition per Family")
    parser.add_argument("--title-bottom", default="Amino Acid Polarity Composition per Family")
    args = parser.parse_args()

    data = parse_txt(args.input)
    if not data:
        raise ValueError(f"No groups found in {args.input}. Check file format.")

    plot_stacked(data, args.title_top, args.title_bottom, args.output)


if __name__ == "__main__":
    main()
