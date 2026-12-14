#!/usr/bin/env python3
"""Horizontal bar charts of HLA allele distribution (2-digit level), one
panel per gene (A/B/C are the only ones with more than one distinct allele
in the dataset; E/F/G are 100% a single allele and appear only as a text
note). Follows the project's visual identity (see plot_scatter_universal.py:
apply_rcparams) -- Nature-style subtle grid, spines, font, PDF/SVG text
embedding."""

import argparse
import csv
from collections import Counter, defaultdict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BASE_FONT_SIZE = 14
BAR_COLOR = "#2a78d6"

plt.rcParams.update({
    "font.size": BASE_FONT_SIZE,
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"],
    "axes.titlesize": BASE_FONT_SIZE + 1,
    "axes.titleweight": "bold",
    "axes.labelsize": BASE_FONT_SIZE,
    "xtick.labelsize": BASE_FONT_SIZE - 1,
    "ytick.labelsize": BASE_FONT_SIZE - 1,
    "axes.linewidth": 0.8,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "xtick.major.width": 0.8,
    "ytick.major.width": 0.8,
    "axes.grid": True,
    "grid.alpha": 0.25,
    "grid.linewidth": 0.5,
    "grid.color": "#b0b0b0",
    "axes.axisbelow": True,
    "legend.frameon": False,
    "savefig.bbox": "tight",
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "svg.fonttype": "none",
    "figure.facecolor": "white",
    "axes.facecolor": "white",
})


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--csv", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--title_suffix", default="")
    ap.add_argument("--exclude_redundant", action="store_true")
    args = ap.parse_args()

    with open(args.csv, newline="") as fh:
        rows = list(csv.DictReader(fh))

    by_gene = defaultdict(Counter)
    for r in rows:
        if args.exclude_redundant and r.get("is_redundant_excluded") == "yes":
            continue
        groups = r["allele_group_2digit"].split("|") if r["allele_group_2digit"] else []
        if len(groups) == 1 and groups[0]:
            by_gene[r["gene_name"]][groups[0]] += 1

    panel_genes = [g for g in ["HLA-A", "HLA-B", "HLA-C"] if g in by_gene]
    single_allele_genes = {g: next(iter(c)) for g, c in by_gene.items() if g not in panel_genes}

    fig, axes = plt.subplots(1, len(panel_genes), figsize=(5.2 * len(panel_genes), 7.2))
    if len(panel_genes) == 1:
        axes = [axes]

    for ax, gene in zip(axes, panel_genes):
        counts = by_gene[gene].most_common()
        labels = [a for a, _ in counts]
        values = [c for _, c in counts]
        n = sum(values)
        y = range(len(labels))
        ax.barh(y, values, color=BAR_COLOR, height=0.68, zorder=3)
        ax.set_yticks(list(y))
        ax.set_yticklabels(labels)
        ax.invert_yaxis()
        ax.set_xlabel("Number of structures")
        ax.set_title(f"{gene} (n={n})", pad=10, loc="left")
        for yi, v in zip(y, values):
            ax.text(v + max(values) * 0.015, yi, f"{v} ({v/n:.0%})",
                     va="center", ha="left", fontsize=BASE_FONT_SIZE - 3, color="#333333")
        ax.set_xlim(0, max(values) * 1.18)
        ax.tick_params(axis="y", length=0)
        ax.grid(axis="y", visible=False)

    note = "  ·  ".join(f"{g}: {a} (n={by_gene[g][a]}, 100%)" for g, a in single_allele_genes.items())
    title = "HLA allele distribution in the dataset (2-digit level / serotype)"
    if args.title_suffix:
        title += f" — {args.title_suffix}"
    fig.suptitle(title, fontsize=BASE_FONT_SIZE + 2, y=1.02, x=0.02, ha="left", weight="bold")
    if note:
        fig.text(0.02, -0.02, f"Genes with a single allele in the dataset: {note}",
                  fontsize=BASE_FONT_SIZE - 3, color="#555555")

    fig.tight_layout(rect=[0, 0.02, 1, 0.97])
    fig.savefig(args.out, dpi=200, bbox_inches="tight")
    fig.savefig(args.out.replace(".png", ".pdf"), bbox_inches="tight")
    print(f"Saved: {args.out}")


if __name__ == "__main__":
    main()
