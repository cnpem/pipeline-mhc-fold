"""Distribution of mapped_class of the PDBs excluded in Giovanna's redundancy analysis.

Source of the excluded ones: redundancy/removal_index.csv (PDB_ID, redundancy_group) —
contains only the discarded members of each redundant group (the representative chosen
for each group, listed in representatives.csv, does NOT appear here).
mapped_class comes from step9_annotations.csv (PIPELINE_DIR from CLAUDE.md).
"""

import argparse
import os

import matplotlib.pyplot as plt
import pandas as pd

STEP9_ANNOTATIONS = os.environ.get(
    "STEP9_ANNOTATIONS_CSV",
    "/home/rocio.maidana/Documents/pMHCfold/version6/pdb_data/filter/step9/pdb/step9_annotations.csv",
)
REMOVAL_INDEX = "redundancy/removal_index.csv"

# Project visual convention (plot_scatter_universal.py is the source of truth)
COLOR_CLASS = {
    "HLA Class Ia":     "#2878C8",
    "HLA Class Ib":     "#6BAEE0",
    "HLA Class Ia SC":  "#AAD0F0",
    "CD1":              "#C84820",
    "CD SC":            "#E07860",
    "OMCP":             "#F0A890",
    "EPCR":             "#158060",
    "MR1":              "#60C0A0",
    "MR1 SC":           "#30A080",
    "ZAG":              "#A06010",
    "FcRn":             "#808078",
    "MIC":              "#6058C8",
    "ULBP":             "#9090D8",
    "HFE":              "#C04070",
    "CPXV018":          "#A0A098",
    "UL18":             "#508010",
    "2L":               "#383836",
}
FALLBACK_COLOR = "#888888"

FAMILY_ORDER = [
    "HLA Class Ia", "HLA Class Ia SC",
    "HLA Class Ib",
    "MR1", "MR1 SC",
    "CD1", "CD SC", "CD chimera",
    "EPCR",
    "ZAG",
    "HFE",
    "FcRn",
    "MIC",
    "ULBP",
    "UL18",
    "OMCP",
    "2L",
]

BASE_FONT_SIZE = 12


def apply_rcparams():
    plt.rcParams.update({
        "figure.dpi": 120,
        "savefig.dpi": 300,
        "font.family": "sans-serif",
        "font.sans-serif": ["Liberation Sans", "DejaVu Sans"],
        "font.size": BASE_FONT_SIZE,
        "axes.titlesize": BASE_FONT_SIZE + 1,
        "axes.titleweight": "bold",
        "axes.labelsize": BASE_FONT_SIZE,
        "xtick.labelsize": BASE_FONT_SIZE - 1,
        "ytick.labelsize": BASE_FONT_SIZE - 1,
        "axes.linewidth": 0.8,
        "axes.spines.top": False,
        "axes.spines.right": False,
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
    parser = argparse.ArgumentParser()
    parser.add_argument("--removal_index", default=REMOVAL_INDEX)
    parser.add_argument("--annotations", default=STEP9_ANNOTATIONS)
    parser.add_argument("--out_prefix", default="output/excluded_class_distribution")
    args = parser.parse_args()

    removal = pd.read_csv(args.removal_index, keep_default_na=False, na_filter=False)
    removal["pdb_id"] = removal["PDB_ID"].str.upper()

    ann = pd.read_csv(args.annotations, keep_default_na=False, na_filter=False)
    ann_u = ann[["pdb_id", "mapped_class"]].drop_duplicates()

    excluded = removal[["pdb_id"]].drop_duplicates().merge(ann_u, on="pdb_id", how="left")

    missing = excluded[excluded["mapped_class"].isin(["", None]) | excluded["mapped_class"].isna()]
    if not missing.empty:
        raise SystemExit(f"mapped_class not found for: {missing['pdb_id'].tolist()}")

    counts = excluded["mapped_class"].value_counts()
    present = set(counts.index)
    ordered = [c for c in FAMILY_ORDER if c in present]
    ordered += sorted(present - set(ordered))
    counts = counts.reindex(ordered)

    apply_rcparams()
    fig = plt.figure(figsize=(7, 6.25))
    ax = fig.add_axes((0.14, 0.28, 0.82, 0.62))

    colors = [COLOR_CLASS.get(c, FALLBACK_COLOR) for c in counts.index]
    bars = ax.bar(counts.index, counts.values, color=colors, edgecolor="black", linewidth=0.6)

    for rect, value in zip(bars, counts.values):
        ax.text(
            rect.get_x() + rect.get_width() / 2, rect.get_height() + 0.5,
            str(int(value)), ha="center", va="bottom", fontsize=BASE_FONT_SIZE - 1,
        )

    ax.set_ylabel("Number of excluded PDBs")
    ax.set_title(
        f"Distribution by MHC family of the excluded PDBs\n"
        f"(redundancy analysis, n={len(excluded)})",
        pad=10, loc="left",
    )
    ax.set_xticks(range(len(counts.index)))
    ax.set_xticklabels(counts.index, rotation=45, ha="right")

    fig.savefig(f"{args.out_prefix}.png")
    fig.savefig(f"{args.out_prefix}.pdf")
    excluded.sort_values("mapped_class").to_csv(f"{args.out_prefix}_measurements.csv", index=False)
    print(counts)


if __name__ == "__main__":
    main()
