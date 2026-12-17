#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""SC / interface-area violins by predominant SS + area x SC scatter, per binder group.

Vertical split violins relating the predominant secondary-structure (SS) type
of the interface to Shape Complementarity (sc_value) and interface area
(dSASA_total).

Each X position is an SS CATEGORY (from ss_distribution_cache.csv: pdb_id ->
fraction of interface residues in Helix / Sheet / Coil):

  - a type with >= SS_PREDOMINANT_THRESHOLD (70%) of the interface residues
    makes the structure "Predominant <type>";
  - otherwise it is "Balanced <type1> + <type2>", the two types with the
    largest fractions.

Axis names: "Loop" = SS3 "Coil" and "Strand" = SS3 "Sheet".

Each violin has two halves, each with its own Y scale:
  - LEFT half:  sc_value (Shape Complementarity)
  - RIGHT half: dSASA_total (interface area, A^2)

Figures: one for all structures and one per binder group (biological family:
TCR / NK receptor / Antibody / Viral / Other), in PDF and PNG.

Requires cache/ss_distribution_cache.csv (written by `run.py fig-ss-metrics`).
Output: results/ss_metric_violins/"""

import os
import re
import colorsys
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.colors as mcolors
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
from matplotlib.offsetbox import AnchoredOffsetbox, DrawingArea, HPacker, TextArea, VPacker

# ============================== CONFIG ======================================

from analysis.common import paths
from analysis.common.classes import fix_tcr_greek_letters
from analysis.binders.population import sort_binder_tokens
from analysis.common.style import apply_nature_style as _apply_nature_style, build_manual_legend  # noqa: F401
from analysis.common.scatter import qualitative_colors as make_qualitative_palette  # noqa: F401

CSV_DIR       = paths.BINDER_DATA
METRICS_CSV   = CSV_DIR / "interface_analysis_curated.csv"                 # sc_value, dSASA_total, binder_class, mhc_class
SS_CACHE_CSV  = paths.CACHE / "ss_distribution_cache.csv"  # pdb_id, binder_class, mhc_class, ss3 (per interface residue)

OUT_DIR = paths.RESULTS / "ss_metric_violins"

INTERFACE_TYPE_MAIN = "full"   # interface type of the analyses

# dG_total range of the canonical population.
DG_TOTAL_RANGE = (-200, 0)

SS_PREDOMINANT_THRESHOLD = 0.70   # >=70% of one type at the interface -> "predominant"
MIN_N_PER_CATEGORY = 3            # X categories with fewer structures are omitted
MIN_N_PER_BINDER_GROUP = 10       # binder groups with fewer structures get no figure of their own

SAVE_PDF = True
SAVE_PNG = True
DPI_PNG = 300

BASE_FONT_SIZE = 9

# Label -> internal key (predominant type, or balanced pair). The ORDER of this
# list is the X-axis order (categories without enough data are skipped).
CATEGORY_ORDER = [
    ("Predominant\nLoop",            ("pred", "Coil")),
    ("Predominant\nHelix",           ("pred", "Helix")),
    ("Predominant\nSheet",           ("pred", "Sheet")),
    ("Balanced\nHelix + Sheet",      ("bal", frozenset(["Helix", "Sheet"]))),
    ("Balanced\nSheet + Loop",       ("bal", frozenset(["Sheet", "Coil"]))),
    ("Balanced\nLoop + Helix",       ("bal", frozenset(["Coil", "Helix"]))),
]

# Two base colors (SC vs area): pastel fill / saturated edge, derived via HLS.
SC_HEX   = "#2A6F97"   # steel blue: Shape Complementarity
AREA_HEX = "#C0651B"   # burnt orange: interface area (dSASA)

# ---- Area x SC scatter ----------------------------------------------------
SCATTER_X_COL      = "dSASA_total"
SCATTER_Y_COL      = "sc_value"
SCATTER_LABEL_COL  = "binder_class"
SCATTER_POINT_SIZE = 32
SCATTER_ALPHA      = 1.0     # solid markers, no transparency
SCATTER_MARKER     = "o"
SCATTER_EDGE_LW    = 1.0
SCATTER_RASTERIZED = True    # rasterized points in the PDF (smaller file)
SCATTER_PADDING_FRAC = 0.06
SCATTER_CLASS_ORDER  = "panel"   # legend order: "panel" = Y-axis order of the fig_ss_metrics panel
                                 # (BINDER_CLASS_ORDER); or count_desc/count_asc/alpha
SCATTER_LEGEND_FONTSIZE = 8
SCATTER_LEGEND_TITLE    = "Binder class"
SCATTER_FIG_W, SCATTER_FIG_H = 7, 6.25
SCATTER_AXES_BBOX_LEGEND_OUT = (0.10, 0.11, 0.62, 0.82)

# ============================== STYLE =======================================


def apply_nature_style(base_font_size=BASE_FONT_SIZE):
    _apply_nature_style(base_font_size, savefig_dpi=DPI_PNG, tick_direction_out=True)


def derive_fill_edge(hex_color, pastel_lightness=0.84, pastel_saturation=0.55,
                      accent_lightness=0.45, accent_saturation=0.60):
    """Pastel fill + saturated edge, derived from the same hue (HLS)."""
    hex_color = hex_color.lstrip("#")
    r, g, b = tuple(int(hex_color[i:i + 2], 16) / 255 for i in (0, 2, 4))
    h, _l, _s = colorsys.rgb_to_hls(r, g, b)
    fill = colorsys.hls_to_rgb(h, pastel_lightness, pastel_saturation)
    edge = colorsys.hls_to_rgb(h, accent_lightness, accent_saturation)
    return fill, edge


SC_FILL, SC_EDGE = derive_fill_edge(SC_HEX)
AREA_FILL, AREA_EDGE = derive_fill_edge(AREA_HEX)


# ============================ SCATTER =======================================
# Solid markers (fill=edge), external manual legend with "(n=...)" counts, spines
# only on the left/bottom.

def panel_binder_order():
    """BINDER_CLASS_ORDER of binders/fig_ss_metrics.py."""
    from analysis.binders import fig_ss_metrics
    fig_ss_metrics.step_binder_order()
    return list(fig_ss_metrics.BINDER_CLASS_ORDER)


def order_scatter_classes(df, label_col, x_col, mode=SCATTER_CLASS_ORDER):
    if mode == "panel":
        present = df[label_col].dropna().unique().tolist()
        order = [c for c in panel_binder_order() if c in present]
        # classes outside the panel list go last, by count
        rest = [c for c in df[label_col].value_counts().index if c not in order]
        return order + rest
    if mode == "alpha":
        return sorted(df[label_col].dropna().unique().tolist())
    if mode in ("count_desc", "count_asc"):
        vc = df[label_col].value_counts(ascending=(mode == "count_asc"))
        return vc.index.tolist()
    return (
        df.groupby(label_col)[x_col].mean()
        .sort_values(ascending=(mode == "x_asc")).index.tolist()
    )


def plot_area_vs_sc_scatter(df, out_basename, title,
                             x_col=SCATTER_X_COL, y_col=SCATTER_Y_COL,
                             label_col=SCATTER_LABEL_COL,
                             xlabel=r"Interface area, $\Delta$SASA (Å$^2$)",
                             ylabel="Shape complementarity (SC)"):
    """Scatter x vs y colored by `label_col`, with solid markers and an external
    manual legend with counts."""
    sub = df.dropna(subset=[x_col, y_col, label_col]).copy()
    if sub.empty:
        print(f"  [{title}] Not enough data for the scatter. Figure not created.")
        return

    classes_ordered = order_scatter_classes(sub, label_col, x_col)
    palette = dict(zip(classes_ordered, make_qualitative_palette(len(classes_ordered))))

    fig = plt.figure(figsize=(SCATTER_FIG_W, SCATTER_FIG_H))
    ax = fig.add_axes(SCATTER_AXES_BBOX_LEGEND_OUT)

    # most common classes drawn first (underneath)
    for cls in sub[label_col].value_counts().index:
        pts = sub[sub[label_col] == cls]
        color = palette[cls]
        ax.scatter(
            pts[x_col], pts[y_col],
            s=SCATTER_POINT_SIZE, facecolor=color, edgecolor=color, alpha=SCATTER_ALPHA,
            marker=SCATTER_MARKER, linewidth=SCATTER_EDGE_LW,
            rasterized=SCATTER_RASTERIZED, zorder=3, label=cls,
        )

    x_min, x_max = sub[x_col].min(), sub[x_col].max()
    y_min, y_max = sub[y_col].min(), sub[y_col].max()
    x_pad = (x_max - x_min) * SCATTER_PADDING_FRAC
    y_pad = (y_max - y_min) * SCATTER_PADDING_FRAC
    ax.set_xlim(x_min - x_pad, x_max + x_pad)
    ax.set_ylim(y_min - y_pad, y_max + y_pad)

    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_linewidth(0.8)
        ax.spines[side].set_color("black")

    ax.set_xlabel(xlabel, labelpad=4)
    ax.set_ylabel(ylabel, labelpad=4)
    ax.set_title(title, fontsize=BASE_FONT_SIZE + 1, fontweight="bold", pad=10, loc="left")

    legend_entries = [
        {"label": f"{cls}  (n={int((sub[label_col] == cls).sum())})",
         "fill": palette[cls], "edge": palette[cls]}
        for cls in classes_ordered
    ]
    build_manual_legend(ax, [(SCATTER_LEGEND_TITLE, legend_entries)],
                         font_size=SCATTER_LEGEND_FONTSIZE,
                         loc="upper left", bbox_to_anchor=(1.02, 1.0))

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    if SAVE_PNG:
        out_png = OUT_DIR / f"{out_basename}.png"
        fig.savefig(out_png, dpi=DPI_PNG, facecolor="white")
        print(f"  Saved: {out_png}")
    if SAVE_PDF:
        out_pdf = OUT_DIR / f"{out_basename}.pdf"
        fig.savefig(out_pdf, facecolor="white")
        print(f"  Saved: {out_pdf}")
    plt.close(fig)

# ============================ BINDER GROUPING ===============================
# Biological binder families, for the figures "per binder group".

BINDER_FAMILY_RULES = [
    ("TCR",         r"TCR"),
    ("NK receptor", r"KIR|NKG|CD94"),
    ("Antibody",    r"\bAb[HL]\b|scFv"),
    ("Viral",       r"Capsid|\bUS\d+\b|\bUL\d+\b|\bE\d\b|Echo"),
]
BINDER_FAMILY_ORDER = ["TCR", "NK receptor", "Antibody", "Viral", "Other"]


def get_binder_family(binder_class):
    s = str(binder_class)
    for family, pattern in BINDER_FAMILY_RULES:
        if re.search(pattern, s, flags=re.IGNORECASE):
            return family
    return "Other"


# ============================ LOADING AND CLASSIFICATION =====================


def load_classified_data():
    """Reads the metrics + SS distribution per interface, merges them by pdb_id
    and assigns each structure to an SS category (see CATEGORY_ORDER)."""

    df_metrics = pd.read_csv(METRICS_CSV)
    df_metrics["pdb_id"] = df_metrics["pdb_id"].astype(str).str.lower()
    df_metrics = df_metrics[df_metrics["interface_type"] == INTERFACE_TYPE_MAIN].copy()
    df_metrics = df_metrics[df_metrics["dG_total"].between(*DG_TOTAL_RANGE)]
    df_metrics = df_metrics.drop_duplicates("pdb_id", keep="first")

    needed_cols = ["pdb_id", "sc_value", "dSASA_total", "binder_class", "mhc_class"]
    missing = [c for c in needed_cols if c not in df_metrics.columns]
    if missing:
        raise ValueError(f"{METRICS_CSV} lacks column(s) {missing}")
    df_metrics = df_metrics[needed_cols].copy()
    # binder_class normalization (sorted tokens + Greek letters in the TCRs), so that
    # TCRa|TCRb and TCRb|TCRa (or AbH|AbL and AbL|AbH) are one class.
    df_metrics["binder_class"] = (df_metrics["binder_class"]
                                  .apply(sort_binder_tokens).apply(fix_tcr_greek_letters))

    ss = pd.read_csv(SS_CACHE_CSV)
    ss["pdb_id"] = ss["pdb_id"].astype(str).str.lower()

    ss_types = ["Helix", "Sheet", "Coil"]
    counts = ss.groupby(["pdb_id", "ss3"]).size().unstack(fill_value=0)
    for t in ss_types:
        if t not in counts.columns:
            counts[t] = 0
    counts = counts[ss_types]
    fracs = counts.div(counts.sum(axis=1), axis=0).reset_index()

    df = df_metrics.merge(fracs, on="pdb_id", how="inner")
    n_dropped = len(df_metrics) - len(df)
    if n_dropped:
        print(f"WARNING: {n_dropped} pdb_id(s) of the metrics population without a matching "
              f"SS distribution -- excluded.")

    def classify(row):
        vals = {t: row[t] for t in ss_types}
        top_type, top_frac = max(vals.items(), key=lambda kv: kv[1])
        if top_frac >= SS_PREDOMINANT_THRESHOLD:
            return ("pred", top_type)
        ordered = sorted(vals.items(), key=lambda kv: kv[1], reverse=True)
        return ("bal", frozenset([ordered[0][0], ordered[1][0]]))

    df["cat_key"] = df.apply(classify, axis=1)
    df["binder_family"] = df["binder_class"].apply(get_binder_family)

    return df


# ============================== DRAWING ======================================


def half_violin(ax, values, position, side, face_color, edge_color, width=0.8):
    """Draws one half (left or right) of a vertical violin at `position`, on the
    scale of the given `ax` (allows independent Y axes per half)."""
    values = np.asarray(values, dtype=float)
    values = values[~np.isnan(values)]
    if len(values) < 2:
        return False

    try:
        parts = ax.violinplot(values, positions=[position], vert=True,
                               widths=width, showmedians=False, showextrema=False)
    except Exception as e:
        print(f"  Warning: could not draw the violin at position={position} ({side}): {e}")
        return False

    half_width = width / 2.0
    for body in parts["bodies"]:
        path = body.get_paths()[0]
        verts = path.vertices
        if side == "left":
            verts[:, 0] = np.minimum(verts[:, 0], position)
        else:
            verts[:, 0] = np.maximum(verts[:, 0], position)
        body.set_facecolor(face_color)
        body.set_edgecolor(edge_color)
        body.set_linewidth(0.9)
        body.set_alpha(1.0)

    tick_span = half_width * 0.82
    if side == "left":
        x0, x1 = position - tick_span, position
    else:
        x0, x1 = position, position + tick_span

    median = np.median(values)
    ax.plot([x0, x1], [median, median], color=edge_color, linewidth=1.3,
             solid_capstyle="butt", zorder=4)

    if len(values) >= 4:
        q1, q3 = np.percentile(values, [25, 75])
        for q in (q1, q3):
            ax.plot([x0, x1], [q, q], color=edge_color, linestyle=":",
                     linewidth=1.0, alpha=0.85, zorder=4)
    return True


def compute_global_ylims(df, pad_frac=0.08):
    sc = df["sc_value"].dropna()
    area = df["dSASA_total"].dropna()

    def lims(vals):
        vmin, vmax = vals.min(), vals.max()
        pad = (vmax - vmin) * pad_frac
        return (vmin - pad, vmax + pad)

    return lims(sc), lims(area)


def plot_split_violins(df, title, out_basename, sc_ylim, area_ylim):
    present = []
    for label, key in CATEGORY_ORDER:
        n = int((df["cat_key"] == key).sum())
        if n >= MIN_N_PER_CATEGORY:
            present.append((label, key, n))

    if not present:
        print(f"  [{title}] No category with N >= {MIN_N_PER_CATEGORY}. Figure not created.")
        return

    fig_width = max(6.5, 1.9 * len(present) + 1.8)
    fig, ax = plt.subplots(figsize=(fig_width, 5.6))
    ax2 = ax.twinx()

    for i, (label, key, n) in enumerate(present):
        sub = df[df["cat_key"] == key]
        half_violin(ax, sub["sc_value"].values, i, "left", SC_FILL, SC_EDGE)
        half_violin(ax2, sub["dSASA_total"].values, i, "right", AREA_FILL, AREA_EDGE)
        ax.axvline(i, color="#999999", linewidth=0.6, alpha=0.5, zorder=0)

    ax.set_xlim(-0.6, len(present) - 1 + 0.6)
    ax.set_xticks(range(len(present)))
    ax.set_xticklabels([f"{label}\n(n={n})" for label, _key, n in present])

    ax.grid(False)
    ax2.grid(False)

    ax.set_ylim(sc_ylim)
    ax2.set_ylim(area_ylim)

    ax.set_ylabel("Shape complementarity (SC)", color=SC_EDGE, fontsize=BASE_FONT_SIZE + 1)
    ax2.set_ylabel(r"Interface area, $\Delta$SASA (Å$^2$)", color=AREA_EDGE, fontsize=BASE_FONT_SIZE + 1)

    ax.tick_params(axis="y", colors=SC_EDGE)
    ax2.tick_params(axis="y", colors=AREA_EDGE)
    ax.spines["left"].set_color(SC_EDGE)
    ax2.spines["right"].set_color(AREA_EDGE)
    ax.spines["right"].set_visible(False)
    ax2.spines["top"].set_visible(False)
    ax2.spines["left"].set_visible(False)
    ax.spines["top"].set_visible(False)

    legend_elements = [
        Patch(facecolor=SC_FILL, edgecolor=SC_EDGE, label="Shape complementarity (SC) -- left half"),
        Patch(facecolor=AREA_FILL, edgecolor=AREA_EDGE, label=r"Interface area, $\Delta$SASA -- right half"),
        Line2D([0], [0], color="black", linewidth=1.3, label="Median"),
        Line2D([0], [0], color="black", linewidth=1.0, linestyle=":", label="Quartiles (Q1 / Q3)"),
    ]
    ax.legend(handles=legend_elements, loc="upper center", bbox_to_anchor=(0.5, -0.20),
              ncol=2, frameon=False, fontsize=BASE_FONT_SIZE - 1)

    fig.suptitle(title, fontsize=BASE_FONT_SIZE + 4, fontweight="bold", y=1.02)
    fig.text(0.5, -0.02,
              "Interface SS categories (pydssp): \"Loop\" = Coil, \"Sheet\" = beta-strand. "
              f"Predominant: one type with ≥{int(SS_PREDOMINANT_THRESHOLD * 100)}% of interface residues; "
              "otherwise, Balanced between the two most frequent types.",
              ha="center", va="top", fontsize=BASE_FONT_SIZE - 2, color="#555555", wrap=True)

    fig.tight_layout()

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    if SAVE_PNG:
        out_png = OUT_DIR / f"{out_basename}.png"
        fig.savefig(out_png, dpi=DPI_PNG, bbox_inches="tight")
        print(f"  Saved: {out_png}")
    if SAVE_PDF:
        out_pdf = OUT_DIR / f"{out_basename}.pdf"
        fig.savefig(out_pdf, bbox_inches="tight")
        print(f"  Saved: {out_pdf}")
    plt.close(fig)


# ================================== MAIN ======================================


def main():
    apply_nature_style()

    print("Loading and classifying structures by interface SS type...")
    df = load_classified_data()
    print(f"Classified population: {len(df)} structures\n")

    print("Category distribution (all):")
    for label, key in CATEGORY_ORDER:
        n = int((df["cat_key"] == key).sum())
        print(f"  {label.replace(chr(10), ' '):<24s} n={n}")
    print()

    sc_ylim, area_ylim = compute_global_ylims(df)

    print("Creating the area x SC scatter (colored by binder_class)...")
    plot_area_vs_sc_scatter(
        df, out_basename="scatter_area_vs_sc",
        title="Interface area vs. Shape complementarity",
    )

    print("\nCreating the overall figure...")
    plot_split_violins(
        df, title="Interface secondary structure vs. SC / Interface area",
        out_basename="violin_ss_metric_correlation_overall",
        sc_ylim=sc_ylim, area_ylim=area_ylim,
    )

    print("\nCreating the figures per binder group...")
    counts_family = df["binder_family"].value_counts()
    for family in BINDER_FAMILY_ORDER:
        n_total = int(counts_family.get(family, 0))
        if n_total < MIN_N_PER_BINDER_GROUP:
            print(f"  [{family}] N={n_total} < {MIN_N_PER_BINDER_GROUP} -- skipped.")
            continue
        sub = df[df["binder_family"] == family]
        safe_name = family.replace(" ", "_")
        plot_split_violins(
            sub, title=f"Interface secondary structure vs. SC / Interface area — {family}",
            out_basename=f"violin_ss_metric_correlation_by_binder_group_{safe_name}",
            sc_ylim=sc_ylim, area_ylim=area_ylim,
        )

    print(f"\nDone. Figures in: {OUT_DIR}")


def add_arguments(p):
    pass


def cli(args):
    main()


if __name__ == "__main__":
    main()
