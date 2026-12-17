#!/usr/bin/env python3

import argparse
import colorsys
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

# ------------------------------------------------------------
# Global style: typography, subtle grid, thin spines (left/bottom only), and
# full violins drawn in plain matplotlib.
# ------------------------------------------------------------
BASE_FONT_SIZE = 9


def apply_nature_style(base_font_size=BASE_FONT_SIZE):
    plt.rcParams.update({
        "figure.dpi": 120,
        "savefig.dpi": 300,
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
        "font.size": base_font_size,
        "axes.titlesize": base_font_size + 1,
        "axes.titleweight": "bold",
        "axes.labelsize": base_font_size,
        "xtick.labelsize": base_font_size - 1,
        "ytick.labelsize": base_font_size - 1,
        "legend.fontsize": base_font_size - 1,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.linewidth": 0.8,
        "xtick.major.width": 0.8,
        "ytick.major.width": 0.8,
        "xtick.direction": "out",
        "ytick.direction": "out",
        "axes.grid": True,
        "grid.alpha": 0.25,
        "grid.linewidth": 0.5,
        "grid.color": "#b0b0b0",
        "axes.axisbelow": True,
        "savefig.bbox": "tight",
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
    })


SUPTITLE_FONTSIZE = BASE_FONT_SIZE + 4
SUBPLOT_TITLE_FONTSIZE = BASE_FONT_SIZE - 1
AXIS_LABEL_FONTSIZE = BASE_FONT_SIZE + 1

# ------------------------------------------------------------
# Ordered classes
# ------------------------------------------------------------
ORDERED_CLASSES = [
    "2L", "OMCP", "UL18",
    "ULBP", "MIC",
    "FcRn", "HFE", "ZAG", "EPCR",
    "CD1 chimera", "CD1 SC", "CD1",
    "MR1 SC", "MR1",
    "HLA Class Ib", "HLA Class Ia SC", "HLA Class Ia"
]


# Fixed class colors, chosen to give related classes related shades. The
# pastel body and the dark/saturated edge of each violin are derived from them.
CLASS_COLORS = {
    "HLA Class Ia":     "#2878C8",
    "HLA Class Ib":     "#6BAEE0",
    "HLA Class Ia SC":  "#AAD0F0",
    "CD1":              "#C84820",
    "CD SC":            "#E07860",
    "CD chimera":       "#F0A890",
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

BOUND_CATEGORIES = ["ulub", "ul_bb", "bl_ub", "bb"]

BOUND_LABELS = {
    "ulub":  "Unbound (no binder, no ligand)",
    "ul_bb": "Bound binder (no ligand)",
    "bl_ub": "Bound ligand (no binder)",
    "bb":    "Fully bound (binder + ligand)",
}

BOUND_COLORS = {
    "ulub":  "#aec7e8",
    "ul_bb": "#ffbb78",
    "bl_ub": "#98df8a",
    "bb":    "#ff9896",
}

METRICS = [
    ("helix_mean_nn_ca_dist",  "Inter-Helix Mean Nearest-Neighbor Distance (\u00c5)"),
    ("helix_pct_total", "Helical Residues (%)"),
]


def classify_bound(binder, ligand):
    if pd.isna(binder) or pd.isna(ligand):
        return None
    b = str(binder).strip().lower()
    l = str(ligand).strip().lower()
    if b == "no"  and l == "no":  return "ulub"
    if b == "yes" and l == "no":  return "ul_bb"
    if b == "no"  and l == "yes": return "bl_ub"
    if b == "yes" and l == "yes": return "bb"
    return None


# ------------------------------------------------------------
# Color derivation: pastel body + dark/saturated edge with the SAME hue as a
# fixed color (CLASS_COLORS/BOUND_COLORS).
# ------------------------------------------------------------

def derive_fill_edge(hex_color, pastel_lightness=0.84, pastel_saturation=0.55,
                     accent_lightness=0.45, accent_saturation=0.60):
    hex_color = hex_color.lstrip("#")
    r, g, b = tuple(int(hex_color[i:i + 2], 16) / 255 for i in (0, 2, 4))
    h, _l, _s = colorsys.rgb_to_hls(r, g, b)
    fill = colorsys.hls_to_rgb(h, pastel_lightness, pastel_saturation)
    edge = colorsys.hls_to_rgb(h, accent_lightness, accent_saturation)
    return fill, edge


CLASS_FILL_EDGE = {name: derive_fill_edge(hexcode) for name, hexcode in CLASS_COLORS.items()}
BOUND_FILL_EDGE = {name: derive_fill_edge(hexcode) for name, hexcode in BOUND_COLORS.items()}


# ------------------------------------------------------------
# Violin drawing: plain matplotlib (ax.violinplot), FULL violin, no overlaid
# points, dotted quartile marks, solid median.
# ------------------------------------------------------------

def draw_violin(ax, values, position, face_color, edge_color):
    """Draws one full violin in plain matplotlib at the given position (Y axis,
    horizontal). Returns True if drawn, False if skipped (not enough data)."""
    values = np.asarray(values, dtype=float)
    values = values[~np.isnan(values)]
    if len(values) == 0:
        return False
    try:
        parts = ax.violinplot(values, positions=[position], vert=False,
                              widths=0.8, showmedians=True, showextrema=True)
    except Exception as e:
        print(f"  WARNING: could not draw the violin at position {position} ({len(values)} points): {e}")
        return False

    for body in parts["bodies"]:
        body.set_facecolor(face_color)
        body.set_edgecolor(edge_color)
        body.set_linewidth(0.9)
        body.set_alpha(1.0)
    for key in ("cmedians", "cmins", "cmaxes", "cbars"):
        if key in parts:
            parts[key].set_color(edge_color)
            parts[key].set_linewidth(1.0)

    if len(values) >= 2:
        q1, q3 = np.percentile(values, [25, 75])
        for q in (q1, q3):
            ax.plot([q, q], [position - 0.15, position + 0.15],
                   color=edge_color, linestyle=":", linewidth=1.0, alpha=0.8)
    return True


def style_axis_common(ax):
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)


# ------------------------------------------------------------
# Per-class grid (All + 4 bound categories), PDB
# 5 rows x 2 columns (one row per condition, one column per metric).
# ------------------------------------------------------------

def plot_class_figure(class_name, df_class, out_dir, xlims):
    fill, edge = CLASS_FILL_EDGE.get(class_name, ((0.7, 0.7, 0.7), (0.4, 0.4, 0.4)))
    fig, axes = plt.subplots(nrows=5, ncols=2, figsize=(9, 12))
    fig.suptitle(class_name, fontsize=SUPTITLE_FONTSIZE, fontweight="bold", y=1.005)

    for col_idx, (metric, xlabel) in enumerate(METRICS):
        for row_idx in range(5):
            ax = axes[row_idx, col_idx]

            if row_idx == 0:
                subset = df_class
                f, e = fill, edge
                title = f"All (n={subset[metric].dropna().shape[0]})"
            else:
                cat = BOUND_CATEGORIES[row_idx - 1]
                subset = df_class[df_class["bound_class"] == cat]
                f, e = BOUND_FILL_EDGE[cat]
                title = f"{BOUND_LABELS[cat]} (n={subset[metric].dropna().shape[0]})"

            drawn = draw_violin(ax, subset[metric].values, position=0, face_color=f, edge_color=e)
            if not drawn:
                ax.text(0.5, 0.5, "no data", ha="center", va="center",
                       fontsize=SUBPLOT_TITLE_FONTSIZE, color="gray", transform=ax.transAxes)

            ax.set_ylim(-0.6, 0.6)
            ax.set_yticks([])
            ax.set_title(title, fontsize=SUBPLOT_TITLE_FONTSIZE, loc="left")
            ax.set_xlim(xlims[metric])
            ax.set_xlabel(xlabel if row_idx == 4 else "", fontsize=AXIS_LABEL_FONTSIZE)
            style_axis_common(ax)

    plt.tight_layout()
    safe_name = class_name.replace(" ", "_").replace("/", "-")
    out_path = out_dir / f"violin_{safe_name}.png"
    plt.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close()
    print(f"  Saved: {out_path.name}")


# ------------------------------------------------------------
# AFDB: all classes on one axis (all unbound)
# ------------------------------------------------------------

def plot_afdb_all_classes(df_afdb, present_classes, out_dir, xlims):
    fig, axes = plt.subplots(ncols=2, nrows=1,
                             figsize=(11, max(4.5, 0.32 * len(present_classes) + 1.2)))
    fig.suptitle("AFDB \u2014 All classes (all unbound)", fontsize=SUPTITLE_FONTSIZE, fontweight="bold")

    for col_idx, (metric, xlabel) in enumerate(METRICS):
        ax = axes[col_idx]
        for i, cls in enumerate(present_classes):
            vals = df_afdb.loc[df_afdb["mapped_class"] == cls, metric].values
            f, e = CLASS_FILL_EDGE.get(cls, ((0.7, 0.7, 0.7), (0.4, 0.4, 0.4)))
            draw_violin(ax, vals, position=i, face_color=f, edge_color=e)

        ax.set_ylim(-0.6, len(present_classes) - 1 + 0.6)
        ax.set_yticks(range(len(present_classes)))
        ax.set_yticklabels(present_classes if col_idx == 0 else [], fontsize=BASE_FONT_SIZE - 1)
        ax.set_xlabel(xlabel, fontsize=AXIS_LABEL_FONTSIZE)
        ax.set_xlim(xlims[metric])
        style_axis_common(ax)

    plt.tight_layout()
    out_path = out_dir / "violin_AFDB_all_classes.png"
    plt.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close()
    print(f"  Saved: {out_path.name}")


# ------------------------------------------------------------
# General plot: all classes, PDB + AFDB combined
# ------------------------------------------------------------

def plot_general(df_all, present_classes, out_dir, xlims):
    for metric, xlabel in METRICS:
        fig, ax = plt.subplots(figsize=(7, max(4.5, 0.32 * len(present_classes) + 1.2)))

        for i, cls in enumerate(present_classes):
            f, e = CLASS_FILL_EDGE.get(cls, ((0.7, 0.7, 0.7), (0.4, 0.4, 0.4)))
            df_cls = df_all[df_all["mapped_class"] == cls]
            vals_combined = df_cls[metric].values
            draw_violin(ax, vals_combined, position=i, face_color=f, edge_color=e)

        ax.set_ylim(-0.6, len(present_classes) - 1 + 0.6)
        ax.set_yticks(range(len(present_classes)))
        ax.set_yticklabels(present_classes, fontsize=BASE_FONT_SIZE - 1)
        ax.set_ylabel("Class", fontsize=AXIS_LABEL_FONTSIZE)
        ax.set_xlabel(xlabel, fontsize=AXIS_LABEL_FONTSIZE)
        ax.set_xlim(xlims[metric])
        style_axis_common(ax)

        plt.tight_layout()
        out_path = out_dir / f"violin_general_{metric}.png"
        plt.savefig(out_path, dpi=300, bbox_inches="tight")
        plt.close()
        print(f"  Saved: {out_path.name}")


# ------------------------------------------------------------
# Main
# ------------------------------------------------------------

def main(argv=None):
    ap = argparse.ArgumentParser(
        description="Full-violin plots of helix metrics per MHC class, "
                    "split by bound classification (matplotlib native, no seaborn, no points)."
    )
    ap.add_argument("--pdb_helices",  "--pdb-helices",  dest="pdb_helices",  required=True, help="helix table of the PDB structures")
    ap.add_argument("--afdb_helices", "--afdb-helices", dest="afdb_helices", required=True, help="helix table of the AFDB models")
    ap.add_argument("--pdb_annot",    "--pdb-annot",    dest="pdb_annot",    required=True, help="PDB annotation (mapped_class per pdb_id)")
    ap.add_argument("--afdb_annot",   "--afdb-annot",   dest="afdb_annot",   required=True, help="AFDB annotation (mapped_class per UniProt ID)")
    ap.add_argument("--out_dir",      "--out-dir",      dest="out_dir",      required=True, help="output folder")
    args = ap.parse_args(argv)

    apply_nature_style()

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    df_pdb_main   = pd.read_csv(args.pdb_helices)
    df_afdb_main  = pd.read_csv(args.afdb_helices)
    df_pdb_annot  = pd.read_csv(args.pdb_annot)
    df_afdb_annot = pd.read_csv(args.afdb_annot)

    df_pdb_main["pdb_id"]  = df_pdb_main["file"].str[:4].str.upper()
    df_pdb_annot["pdb_id"] = df_pdb_annot["pdb_id"].astype(str).str.upper()

    df_pdb = pd.merge(df_pdb_main,
                      df_pdb_annot[["pdb_id", "mapped_class", "binder", "ligand"]],
                      on="pdb_id", how="left")
    df_pdb["source"]      = "PDB"
    df_pdb["bound_class"] = df_pdb.apply(
        lambda r: classify_bound(r["binder"], r["ligand"]), axis=1)

    def extract_uniprot(filename):
        stem  = str(filename).replace("-", "_")
        parts = stem.split("_")
        if len(parts) >= 2:
            return parts[1].upper()
        print(f"  WARNING: unexpected AFDB filename format: {filename!r}")
        return stem.upper()

    df_afdb_main["uniprot_id"]  = df_afdb_main["file"].apply(extract_uniprot)
    df_afdb_annot["uniprot_id"] = df_afdb_annot["uniprot_id"].astype(str).str.upper()

    df_afdb = pd.merge(df_afdb_main,
                      df_afdb_annot[["uniprot_id", "mapped_class"]],
                      on="uniprot_id", how="left")
    df_afdb["source"]      = "AFDB"
    df_afdb["bound_class"] = "ulub"

    df_pdb  = df_pdb[df_pdb["status"] == "OK"].copy()
    df_afdb = df_afdb[df_afdb["status"] == "OK"].copy()
    df_pdb  = df_pdb[df_pdb["mapped_class"].isin(ORDERED_CLASSES)].copy()
    df_afdb = df_afdb[df_afdb["mapped_class"].isin(ORDERED_CLASSES)].copy()

    df_all = pd.concat([df_pdb, df_afdb], ignore_index=True)

    def global_xlim(metric, margin=0.05):
        vals = df_all[metric].dropna()
        vmin, vmax = vals.min(), vals.max()
        pad = (vmax - vmin) * margin
        return (vmin - pad, vmax + pad)

    xlims = {metric: global_xlim(metric) for metric, _ in METRICS}

    print("\n=== General plots (all classes, PDB + AFDB) ===")
    present_classes = [c for c in ORDERED_CLASSES if c in df_all["mapped_class"].unique()]
    plot_general(df_all, present_classes, out_dir, xlims)

    print("\n=== PDB: per-class plots ===")
    for cls in [c for c in ORDERED_CLASSES if c in df_pdb["mapped_class"].unique()]:
        df_cls = df_pdb[df_pdb["mapped_class"] == cls].copy()
        print(f"  {cls}: {len(df_cls)} structures")
        plot_class_figure(cls, df_cls, out_dir, xlims)

    print("\n=== AFDB: all-classes plot ===")
    afdb_classes = [c for c in ORDERED_CLASSES if c in df_afdb["mapped_class"].unique()]
    plot_afdb_all_classes(df_afdb, afdb_classes, out_dir, xlims)

    print("\nDone.")


if __name__ == "__main__":
    main()