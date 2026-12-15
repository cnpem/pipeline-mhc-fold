#!/usr/bin/env python3
"""
Amino acid composition heatmap grouped by side-chain polarity/nature
(not by individual amino acid), from a helix_statistics_*.txt file
(output of get_helix_aminoacids_v2.py) -- same input file as
plot_heatmap.py, only aggregates the 20 amino acids into 4
groups before plotting (user decision, 2026-09-09).

Usage:
    python plot_heatmap_grouped_polarity.py \\
        --input current/helix_statistics_class.txt \\
        --output current/heatmap_aa_polarity.png \\
        --title "Amino Acid Polarity Composition per Family"
"""

import re
import argparse
import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt

BASE_FONT_SIZE = 20

ORDERED_CLASSES = [
    "HLA Class Ia", "HLA Class Ia SC", "HLA Class Ib",
    "MR1", "MR1 SC",
    "CD1", "CD SC", "CD chimera",
    "EPCR", "ZAG", "HFE", "FcRn", "MIC", "ULBP", "UL18", "OMCP", "2L",
]
GENE_ORDER = [
    "HLA-A", "HLA-B", "HLA-C", "HLA-E", "HLA-F", "HLA-G",
    "MR1",
    "CD1a", "CD1b", "CD1c", "CD1d", "CD1e",
    "EPCR", "ZAG", "HFE", "FcRn", "MICA", "MICB", "ULBP", "UL18", "OMCP", "2L",
]

# NEW: reverted to 5 groups (user decision, 2026-09-09) -- same
# classification/colors as plot_heatmap.py::GROUP_COLORS (Aromatic separate
# from Hydrophobic), instead of the 4 groups used in the first version of
# this script. Covers the 20 canonical amino acids (7+3+6+2+2... 7 hydrophobic +
# 3 aromatic + 5 neutral + 2 acidic + 3 basic = 20).
GROUP_ORDER = [
    "Hydrophobic",
    "Aromatic",
    "Polar uncharged",
    "Acidic",
    "Basic",
]
AA_TO_GROUP = {
    "GLY": "Hydrophobic", "ALA": "Hydrophobic",
    "VAL": "Hydrophobic", "LEU": "Hydrophobic",
    "ILE": "Hydrophobic", "PRO": "Hydrophobic",
    "MET": "Hydrophobic",
    "CYS": "Hydrophobic",  # NEW: Cys in Hydrophobic (IMGT classification)
    "PHE": "Aromatic", "TYR": "Aromatic", "TRP": "Aromatic",
    "SER": "Polar uncharged", "THR": "Polar uncharged",
    "ASN": "Polar uncharged", "GLN": "Polar uncharged",
    "LYS": "Basic",
    "ARG": "Basic",
    "HIS": "Basic",
    "ASP": "Acidic",
    "GLU": "Acidic",
}
GROUP_COLORS = {
    "Hydrophobic": "#2F2F2F",
    "Aromatic": "#8C6D1F",
    "Polar uncharged": "#1B5E20",
    "Basic": "#005F73",
    "Acidic": "#8B1E3F",
}


def parse_txt(txt_file):
    """Same parser as plot_heatmap.py -- {group_key: {aa: pct}}."""
    data = {}
    current_group = None
    with open(txt_file, "r") as f:
        for line in f:
            line = line.strip()
            if line.startswith("Group:"):
                current_group = line.replace("Group:", "").strip()
                data[current_group] = {aa: 0.0 for aa in AA_TO_GROUP}
            match = re.match(r".+\((\w{3})\)\s*:\s*([\d\.]+)%", line)
            if match and current_group:
                aa = match.group(1)
                value = float(match.group(2))
                if aa in AA_TO_GROUP:
                    data[current_group][aa] = value
    return data


def build_grouped_dataframe(data):
    """{group_key: {aa: pct}} -> DataFrame (group_key x GROUP_ORDER), summing
    the %composition of the amino acids of each polarity category."""
    rows = {}
    for group_key, aa_pcts in data.items():
        polarity_sums = {g: 0.0 for g in GROUP_ORDER}
        for aa, pct in aa_pcts.items():
            polarity_sums[AA_TO_GROUP[aa]] += pct
        rows[group_key] = polarity_sums
    return pd.DataFrame.from_dict(rows, orient="index")[GROUP_ORDER]


def plot_heatmap(df, title, output_path):
    # NEW: picks the canonical list (class or gene) that best matches the
    # present labels -- same criterion as plot_heatmap.py.
    class_matches = sum(1 for c in df.index if c in ORDERED_CLASSES)
    gene_matches = sum(1 for c in df.index if c in GENE_ORDER)
    canonical = GENE_ORDER if gene_matches > class_matches else ORDERED_CLASSES

    ordered = [c for c in canonical if c in df.index]
    ordered += [c for c in df.index if c not in ordered]
    df = df.loc[ordered]

    # Amino acid/group in the rows, class/gene in the columns (same vertical
    # orientation as plot_heatmap.py).
    df = df.T

    # NEW: slightly larger margin than plot_heatmap.py (+3 instead of +2) --
    # short English group labels ("Hydrophobic", "Polar uncharged", "Basic",
    # "Acidic") no longer need the large margin used when the names
    # were long Portuguese phrases (user decision, 2026-09-09).
    fig_width = max(6, 0.45 * df.shape[1] + 3)
    plt.figure(figsize=(fig_width, 6))

    sns.heatmap(
        df,
        cmap="viridis",
        linewidths=0.5,
        linecolor="white",
        cbar_kws={"label": "Composition (%)", "fraction": 0.04, "aspect": 40},
    )

    ax = plt.gca()
    for tick_label in ax.get_yticklabels():
        group = tick_label.get_text()
        if group in GROUP_COLORS:
            tick_label.set_color(GROUP_COLORS[group])

    plt.title(title, fontsize=BASE_FONT_SIZE + 1)  # NEW: bold removed (user decision, 2026-09-09)
    plt.xticks(rotation=45, ha="right", fontsize=BASE_FONT_SIZE - 1)
    plt.yticks(rotation=0, fontsize=BASE_FONT_SIZE - 1)
    cbar = ax.collections[0].colorbar
    cbar.ax.tick_params(labelsize=BASE_FONT_SIZE - 1)
    cbar.set_label(cbar.ax.get_ylabel(), fontsize=BASE_FONT_SIZE)
    plt.tight_layout()
    plt.savefig(output_path, dpi=300, bbox_inches="tight")
    plt.close()
    print(f"Saved: {output_path}")


def main():
    parser = argparse.ArgumentParser(
        description="Amino acid heatmap grouped by side-chain polarity, from helix_statistics txt file."
    )
    parser.add_argument("--input", required=True,
        help="Path to helix_statistics_*.txt file (output of get_helix_aminoacids_v2.py).")
    parser.add_argument("--output", required=True,
        help="Path for the output PNG file.")
    parser.add_argument("--title", default="Amino Acid Polarity Composition per Class",
        help="Plot title.")
    args = parser.parse_args()

    data = parse_txt(args.input)
    if not data:
        raise ValueError(f"No groups found in {args.input}. Check file format.")

    df = build_grouped_dataframe(data)
    plot_heatmap(df, args.title, args.output)


if __name__ == "__main__":
    main()
