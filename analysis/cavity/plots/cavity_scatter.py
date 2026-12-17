"""Groove cavities (pyKVFinder): total volume vs mean depth, PDB + AFDB.

Two plots are produced:
  - _by_class:  color = mapped_class,   marker = source (PDB = circle, AFDB = triangle)
  - _by_status: color = binding_status, marker = source (PDB = circle, AFDB = triangle)

Binding status comes from the binder/ligand columns of the annotation file.
AFDB models are always "no contacts".

Inputs:  data/cavity/groove_cavities_summary{,_afdb}.csv, data/annotations/
Output:  results/cavities/"""

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import matplotlib.lines as mlines
import plotly.graph_objects as go


# ── CLI ──────────────────────────────────────────────────────────────────────

def parse_args(argv=None):
    parser = argparse.ArgumentParser(
        description="MHC groove cavity scatter plot (volume vs avg_depth) — PDB + AFDB.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    # PDB (required)
    parser.add_argument("--cavities", "-c", required=True, metavar="CSV",
        help="KVFinder groove_cavities_summary.csv (PDB).")
    parser.add_argument("--annotations", "-a", required=True, metavar="CSV",
        help="pdb_mhc_annotations_filtered.csv (columns: pdb_id, mapped_class, "
             "mapped_superclass, binder, ligand).")
    # AFDB (optional)
    parser.add_argument("--cavities-afdb", metavar="CSV", default=None,
        help="KVFinder groove_cavities_summary.csv (AFDB). Optional.")
    parser.add_argument("--annotations-afdb", metavar="CSV", default=None,
        help="afdb_filter1_annotation.csv (columns: pdb_id/uniprot_id, mapped_class, "
             "mapped_superclass). Optional.")
    # General options
    parser.add_argument("--output-prefix", "-o", default="mhc_cavity_scatter", metavar="PREFIX",
        help="Prefix of the output files.")
    parser.add_argument("--outlier-threshold", type=float, default=2500.0, metavar="FLOAT",
        help="Volume (Å³) above which a point is treated as an outlier.")
    parser.add_argument("--no-html", action="store_true",
        help="Skip the interactive HTML (Plotly).")
    parser.add_argument("--no-static", action="store_true",
        help="Skip the static files (PNG/PDF).")
    return parser.parse_args(argv)


# ── Palettes ─────────────────────────────────────────────────────────────────

from analysis.common.classes import COLOR_CLASS

COLOR_STATUS = {
    "binder + ligand":  "#E06010",
    "binder only":      "#2878C8",
    "ligand only":      "#158060",
    "no contacts":      "#808078",
    "unknown":          "#C0C0B8",
}

# source → (matplotlib marker, plotly symbol, label)
SOURCE_STYLE = {
    "PDB":  ("o", "circle",       "PDB"),
    "AFDB": ("^", "triangle-up",  "AFDB"),
}


# ── Binding status ────────────────────────────────────────────────────────────

def classify_binding(row) -> str:
    b = str(row.get("binder", "")).strip().lower()
    l = str(row.get("ligand", "")).strip().lower()
    if b == "yes" and l == "yes":
        return "binder + ligand"
    if b == "yes" and l == "no":
        return "binder only"
    if b == "no" and l == "yes":
        return "ligand only"
    if b == "no" and l == "no":
        return "no contacts"
    return "unknown"


# ── Loading and merging ──────────────────────────────────────────────────────

def load_pdb(cavities_path: str, annotations_path: str) -> pd.DataFrame:
    cav = pd.read_csv(cavities_path)
    ann = pd.read_csv(annotations_path)

    cav["pdb_id"] = cav["structure"].str.extract(r"^([^_]+)")[0].str.upper()
    ann["pdb_id"] = ann["pdb_id"].str.upper()

    ann["binding_status"] = ann.apply(classify_binding, axis=1)

    merged = cav.merge(
        ann[["pdb_id", "mapped_class", "mapped_superclass", "binding_status"]],
        on="pdb_id", how="left",
    )
    merged["binding_status"] = merged["binding_status"].fillna("unknown")
    merged["source"] = "PDB"
    return merged


def load_afdb(cavities_path: str, annotations_path: str) -> pd.DataFrame:
    cav = pd.read_csv(cavities_path)
    ann = pd.read_csv(annotations_path)

    # Normalize the ID: accepts a pdb_id or uniprot_id column
    id_col = "pdb_id" if "pdb_id" in ann.columns else ann.columns[0]
    ann = ann.rename(columns={id_col: "pdb_id"})

    # Extract the ID from the structure column (AF_UNIPROT_... or AF-UNIPROT-...)
    cav["pdb_id"] = (
        cav["structure"]
        .str.upper()
        .str.extract(r"AF[_-]([A-Z0-9]+)[_-]")
        [0]
    )
    ann["pdb_id"] = (
        ann["pdb_id"]
        .str.upper()
        .str.extract(r"AF[_-]([A-Z0-9]+)[_-]")
        [0]
        .fillna(ann["pdb_id"].str.upper())
    )

    merged = cav.merge(
        ann[["pdb_id", "mapped_class", "mapped_superclass"]],
        on="pdb_id", how="left",
    )
    # AFDB: every structure is unbound/unliganded
    merged["binding_status"] = "no contacts"
    merged["source"] = "AFDB"
    return merged


def aggregate(merged: pd.DataFrame) -> pd.DataFrame:
    agg = (
        merged.groupby(
            ["pdb_id", "mapped_class", "mapped_superclass", "binding_status", "source"],
            dropna=False,
        )
        .agg(
            volume=("volume", "sum"),
            avg_depth=("avg_depth", "mean"),
            n_cavities=("cavity_id", "count"),
        )
        .reset_index()
    )
    agg = agg[(agg["avg_depth"].notna()) & (agg["volume"] > 0)].copy()
    return agg


def compute_stats(agg: pd.DataFrame) -> pd.DataFrame:
    return (
        agg.groupby(["mapped_class", "source"])
        .agg(
            n=("volume", "count"),
            vol_mean=("volume", "mean"),
            vol_std=("volume", "std"),
            vol_min=("volume", "min"),
            vol_max=("volume", "max"),
            dep_mean=("avg_depth", "mean"),
            dep_std=("avg_depth", "std"),
        )
        .round(1)
        .sort_values(["mapped_class", "source"])
    )


# ── Plot helpers ─────────────────────────────────────────────────────────────

def _reference_lines(ax):
    ax.axhline(500,  color="#cccccc", lw=0.8, ls="--", zorder=1)
    ax.axhline(1500, color="#cccccc", lw=0.8, ls="--", zorder=1)
    ax.axvline(4,    color="#ddccbb", lw=0.8, ls="--", zorder=1)
    ax.text(11.5, 510,  "500 Å³",  fontsize=7, color="#aaaaaa", va="bottom", ha="right")
    ax.text(11.5, 1510, "1500 Å³", fontsize=7, color="#aaaaaa", va="bottom", ha="right")
    ax.text(4.1,  50,   "4 Å",     fontsize=7, color="#bbaa99", va="bottom")


def _annotate_outliers(ax, df_out, color_fn):
    for _, row in df_out.iterrows():
        color = color_fn(row)
        mmarker = SOURCE_STYLE[row["source"]][0]
        ax.scatter(
            row["avg_depth"], row["volume"],
            c=color, marker=mmarker,
            s=90, alpha=0.9, linewidths=0.8,
            edgecolors="white", zorder=4,
        )
        ax.annotate(
            row["pdb_id"],
            (row["avg_depth"], row["volume"]),
            xytext=(4, 4), textcoords="offset points",
            fontsize=7, color="#555555",
        )
from matplotlib.offsetbox import DrawingArea, TextArea, HPacker, VPacker, AnchoredOffsetbox

# ── Legend style constants (used by both plots) ──────────────────────────────
LEGEND_FONTSIZE  = 8
LEGEND_SWATCH_PX = 10  # square side, in points


def _make_color_swatch(color, size=LEGEND_SWATCH_PX):
    """Solid color square: a Rectangle with width = height."""
    da = DrawingArea(size, size, 0, 0)
    da.add_artist(mpatches.Rectangle((0, 0), size, size, facecolor=color, edgecolor="none"))
    return da


def _make_marker_swatch(marker, facecolor, edgecolor="#555555", size=LEGEND_SWATCH_PX):
    """Marker (circle/triangle) centered in an area the size of the color swatch,
    so that the icon column is aligned between the two groups."""
    da = DrawingArea(size, size, 0, 0)
    line = plt.Line2D([size / 2], [size / 2], marker=marker, linestyle="None",
                       markersize=7, markerfacecolor=facecolor, markeredgecolor=edgecolor,
                       markeredgewidth=1.0)
    da.add_artist(line)
    return da


def _make_row(swatch_da, label_text, fontsize=LEGEND_FONTSIZE):
    txt = TextArea(label_text, textprops=dict(fontsize=fontsize))
    return HPacker(children=[swatch_da, txt], align="center", pad=0, sep=5)


def _make_header(label_text, fontsize=LEGEND_FONTSIZE):
    """Bold header. It is an HPacker holding only text (no swatch), so the outer
    VPacker (align='left') places the header text at the same x position as
    the color squares of the rows below it."""
    txt = TextArea(label_text, textprops=dict(fontsize=fontsize, fontweight="bold"))
    return HPacker(children=[txt], align="left", pad=0, sep=0)


def _make_spacer(height=6):
    return DrawingArea(1, height, 0, 0)


def _build_combined_legend(ax, header1_label, group1_items, source_items):
    """group1_items: list of (color, label) for the first group (class/status).
    source_items: list of (marker, facecolor, edgecolor, label) for the Source group.
    Returns the AnchoredOffsetbox, already added to the axes."""
    rows = [_make_header(header1_label)]
    for color, label in group1_items:
        rows.append(_make_row(_make_color_swatch(color), label))

    rows.append(_make_spacer())
    rows.append(_make_header("Source"))
    for marker, facecolor, edgecolor, label in source_items:
        rows.append(_make_row(_make_marker_swatch(marker, facecolor, edgecolor), label))

    box = VPacker(children=rows, align="left", pad=0, sep=3)
    ao = AnchoredOffsetbox(loc="upper left", child=box, bbox_to_anchor=(1.01, 1),
                            bbox_transform=ax.transAxes, frameon=False,
                            pad=0, borderpad=0)
    ax.add_artist(ao)
    return ao


def plot_static_by_class(agg: pd.DataFrame, outlier_threshold: float, output_prefix: str) -> None:
    df_plot = agg[agg["volume"] <= outlier_threshold]
    df_out  = agg[agg["volume"] >  outlier_threshold]

    classes_ordered = [c for c in COLOR_CLASS if c in agg["mapped_class"].dropna().unique()]
    classes_ordered += sorted(set(agg["mapped_class"].dropna().unique()) - set(COLOR_CLASS))

    fig, ax = plt.subplots(figsize=(12, 7))

    for cls in classes_ordered:
        color = COLOR_CLASS.get(cls, "#999999")
        for source, (mmarker, _, _) in SOURCE_STYLE.items():
            sub = df_plot[
                (df_plot["mapped_class"] == cls) &
                (df_plot["source"] == source)
            ]
            if sub.empty:
                continue
            if source == "AFDB":
                ax.scatter(sub["avg_depth"], sub["volume"],
                           facecolors="white", edgecolors=color,
                           marker=mmarker, s=40, alpha=0.88,
                           linewidths=0.8, zorder=3, rasterized=True)
            else:
                ax.scatter(sub["avg_depth"], sub["volume"],
                           c=color, marker=mmarker,
                           s=40, alpha=0.72, linewidths=0,
                           zorder=3, rasterized=True)

    _annotate_outliers(ax, df_out, lambda r: COLOR_CLASS.get(r["mapped_class"], "#999999"))

    ax.set_xlabel("Average depth (Å)", fontsize=11)
    ax.set_ylabel("Total cavity volume (Å³)", fontsize=11)
    ax.set_title("MHC groove cavity characterization — by class", fontsize=12, pad=12)
    ax.set_xlim(0, 12)
    ax.set_ylim(0, 2500)

    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_bounds(0, 2500)
    ax.spines["bottom"].set_bounds(0, 12)
    ax.spines["left"].set_capstyle("butt")
    ax.spines["bottom"].set_capstyle("butt")
    ax.margins(x=0, y=0)

    ax.set_axisbelow(True)
    ax.grid(True, color="#AAAAAA", alpha=0.22, linewidth=0.55, linestyle="--")

    group1_items = [
        (COLOR_CLASS.get(cls, "#999"), f"{cls} (n={len(agg[agg['mapped_class'] == cls])})")
        for cls in classes_ordered
    ]
    sources_present = agg["source"].unique()
    source_items = []
    for src, (mmarker, _, label) in SOURCE_STYLE.items():
        if src not in sources_present:
            continue
        fc = "white" if src == "AFDB" else "#555555"
        source_items.append((mmarker, fc, "#555555", label))

    ao = _build_combined_legend(ax, "MHC class", group1_items, source_items)

    plt.tight_layout()
    out = f"{output_prefix}_by_class"
    plt.savefig(f"{out}.png", dpi=150, bbox_inches="tight", bbox_extra_artists=(ao,))
    plt.savefig(f"{out}.pdf", bbox_inches="tight", bbox_extra_artists=(ao,))
    plt.close()
    print(f"Figures saved: {out}.png / .pdf")


def plot_static_by_status(agg: pd.DataFrame, outlier_threshold: float, output_prefix: str) -> None:
    df_plot = agg[agg["volume"] <= outlier_threshold]
    df_out  = agg[agg["volume"] >  outlier_threshold]

    statuses_ordered = [s for s in COLOR_STATUS if s in agg["binding_status"].values]

    fig, ax = plt.subplots(figsize=(11, 7))

    for bstatus in statuses_ordered:
        color = COLOR_STATUS.get(bstatus, "#999999")
        for source, (mmarker, _, _) in SOURCE_STYLE.items():
            sub = df_plot[
                (df_plot["binding_status"] == bstatus) &
                (df_plot["source"] == source)
            ]
            if sub.empty:
                continue
            if source == "AFDB":
                ax.scatter(sub["avg_depth"], sub["volume"],
                           facecolors="white", edgecolors=color,
                           marker=mmarker, s=40, alpha=0.88,
                           linewidths=0.8, zorder=3, rasterized=True)
            else:
                ax.scatter(sub["avg_depth"], sub["volume"],
                           c=color, marker=mmarker,
                           s=40, alpha=0.72, linewidths=0,
                           zorder=3, rasterized=True)

    _annotate_outliers(ax, df_out, lambda r: COLOR_STATUS.get(r["binding_status"], "#999999"))


    ax.set_xlabel("Average depth (Å)", fontsize=11)
    ax.set_ylabel("Total cavity volume (Å³)", fontsize=11)
    ax.set_title("MHC groove cavity characterization", fontsize=12, pad=12)
    ax.set_xlim(0, 12)
    ax.set_ylim(0, 2500)

    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_bounds(0, 2500)
    ax.spines["bottom"].set_bounds(0, 12)
    ax.spines["left"].set_capstyle("butt")
    ax.spines["bottom"].set_capstyle("butt")
    ax.margins(x=0, y=0)

    ax.set_axisbelow(True)
    ax.grid(True, color="#AAAAAA", alpha=0.22, linewidth=0.55, linestyle="--")

    group1_items = [
        (COLOR_STATUS.get(bs, "#999"), f"{bs} (n={len(agg[agg['binding_status'] == bs])})")
        for bs in statuses_ordered
    ]
    sources_present = agg["source"].unique()
    source_items = []
    for src, (mmarker, _, label) in SOURCE_STYLE.items():
        if src not in sources_present:
            continue
        fc = "white" if src == "AFDB" else "#555555"
        source_items.append((mmarker, fc, "#555555", label))

    ao = _build_combined_legend(ax, "Binding status", group1_items, source_items)

    plt.tight_layout()
    out = f"{output_prefix}_by_status"
    plt.savefig(f"{out}.png", dpi=150, bbox_inches="tight", bbox_extra_artists=(ao,))
    plt.savefig(f"{out}.pdf", bbox_inches="tight", bbox_extra_artists=(ao,))
    plt.close()
    print(f"Figures saved: {out}.png / .pdf")


# ── Plot HTML — by class ──────────────────────────────────────────────────────

def plot_html_by_class(agg: pd.DataFrame, outlier_threshold: float, output_prefix: str) -> None:
    agg = agg.copy()
    agg["is_outlier"] = agg["volume"] > outlier_threshold
    classes_ordered = agg["mapped_class"].dropna().value_counts().index.tolist()

    fig = go.Figure()
    cls_in_legend = set()

    for cls in classes_ordered:
        color = COLOR_CLASS.get(cls, "#999999")
        sub_cls = agg[agg["mapped_class"] == cls]
        if sub_cls.empty:
            continue

        for source, (_, plotly_sym, src_label) in SOURCE_STYLE.items():
            sub = sub_cls[sub_cls["source"] == source]
            if sub.empty:
                continue

            normal   = sub[~sub["is_outlier"]]
            outliers = sub[sub["is_outlier"]]

            for df_sub, is_out in [(normal, False), (outliers, True)]:
                if df_sub.empty:
                    continue

                show = (cls not in cls_in_legend) and (not is_out) and (source == "PDB")
                if show:
                    cls_in_legend.add(cls)

                # AFDB: hollow (line only)
                if source == "AFDB":
                    marker_cfg = dict(
                        color="white", size=9 if is_out else 7,
                        symbol=plotly_sym,
                        line=dict(width=1.5 if is_out else 1.0, color=color),
                    )
                else:
                    marker_cfg = dict(
                        color=color, size=10 if is_out else 7,
                        symbol=plotly_sym,
                        line=dict(width=0.8 if is_out else 0, color="white"),
                    )

                fig.add_trace(go.Scatter(
                    x=df_sub["avg_depth"],
                    y=df_sub["volume"],
                    mode="markers",
                    name=cls,
                    legendgroup=f"class_{cls}",
                    showlegend=show,
                    marker=marker_cfg,
                    customdata=df_sub[[
                        "pdb_id", "mapped_class", "mapped_superclass",
                        "n_cavities", "binding_status", "source"
                    ]].values,
                    hovertemplate=(
                        "<b>%{customdata[0]}</b> (%{customdata[5]})<br>"
                        "Class: %{customdata[1]}<br>"
                        "Superclass: %{customdata[2]}<br>"
                        "Volume: %{y:.1f} Å³<br>"
                        "Mean depth: %{x:.2f} Å<br>"
                        "No. of cavities: %{customdata[3]}<br>"
                        "Binding status: %{customdata[4]}<extra></extra>"
                    ),
                ))

    # Ghost traces for the source legend
    for source, (_, plotly_sym, src_label) in SOURCE_STYLE.items():
        if source not in agg["source"].values:
            continue
        if source == "AFDB":
            mk = dict(color="white", size=8, symbol=plotly_sym,
                      line=dict(width=1.2, color="#555555"))
        else:
            mk = dict(color="#555555", size=8, symbol=plotly_sym)
        fig.add_trace(go.Scatter(
            x=[None], y=[None], mode="markers",
            name=src_label,
            legendgroup=f"source_{source}",
            legendgrouptitle=dict(text="Source") if source == "PDB" else None,
            showlegend=True,
            marker=mk,
            hoverinfo="skip",
        ))

    _add_html_reflines(fig, agg)

    fig.update_layout(
        title="MHC groove cavity characterization — by class",
        xaxis_title="mean depth (Å)",
        yaxis_title="total cavity volume (Å³)",
        xaxis=dict(range=[0, 12]),
        yaxis=dict(range=[0, agg["volume"].max() * 1.05]),
        legend=dict(
            title="MHC class", x=1.01, y=1, xanchor="left", yanchor="top",
            bgcolor="rgba(255,255,255,0.9)", bordercolor="#dddddd", borderwidth=1,
            groupclick="toggleitem",
        ),
        width=1150, height=720,
        plot_bgcolor="white", paper_bgcolor="white",
    )
    fig.update_xaxes(showgrid=True, gridcolor="#eeeeee", gridwidth=0.5)
    fig.update_yaxes(showgrid=True, gridcolor="#eeeeee", gridwidth=0.5)

    out = f"{output_prefix}_by_class.html"
    fig.write_html(out)
    print(f"Interactive HTML saved: {out}")


# ── Plot HTML — by status ─────────────────────────────────────────────────────

def plot_html_by_status(agg: pd.DataFrame, outlier_threshold: float, output_prefix: str) -> None:
    agg = agg.copy()
    agg["is_outlier"] = agg["volume"] > outlier_threshold
    statuses_ordered = [s for s in COLOR_STATUS if s in agg["binding_status"].values]

    fig = go.Figure()
    status_in_legend = set()

    for bstatus in statuses_ordered:
        color = COLOR_STATUS.get(bstatus, "#999999")
        sub_bs = agg[agg["binding_status"] == bstatus]

        for source, (_, plotly_sym, src_label) in SOURCE_STYLE.items():
            sub = sub_bs[sub_bs["source"] == source]
            if sub.empty:
                continue

            normal   = sub[~sub["is_outlier"]]
            outliers = sub[sub["is_outlier"]]

            for df_sub, is_out in [(normal, False), (outliers, True)]:
                if df_sub.empty:
                    continue

                show = (bstatus not in status_in_legend) and (not is_out) and (source == "PDB")
                if show:
                    status_in_legend.add(bstatus)

                if source == "AFDB":
                    marker_cfg = dict(
                        color="white", size=9 if is_out else 7,
                        symbol=plotly_sym,
                        line=dict(width=1.5 if is_out else 1.0, color=color),
                    )
                else:
                    marker_cfg = dict(
                        color=color, size=10 if is_out else 7,
                        symbol=plotly_sym,
                        line=dict(width=0.8 if is_out else 0, color="white"),
                    )

                fig.add_trace(go.Scatter(
                    x=df_sub["avg_depth"],
                    y=df_sub["volume"],
                    mode="markers",
                    name=bstatus,
                    legendgroup=f"status_{bstatus}",
                    showlegend=show,
                    marker=marker_cfg,
                    customdata=df_sub[[
                        "pdb_id", "mapped_class", "mapped_superclass",
                        "n_cavities", "binding_status", "source"
                    ]].values,
                    hovertemplate=(
                        "<b>%{customdata[0]}</b> (%{customdata[5]})<br>"
                        "Class: %{customdata[1]}<br>"
                        "Superclass: %{customdata[2]}<br>"
                        "Volume: %{y:.1f} Å³<br>"
                        "Mean depth: %{x:.2f} Å<br>"
                        "No. of cavities: %{customdata[3]}<br>"
                        "Binding status: %{customdata[4]}<extra></extra>"
                    ),
                ))

    # Ghost traces for the source legend
    for source, (_, plotly_sym, src_label) in SOURCE_STYLE.items():
        if source not in agg["source"].values:
            continue
        if source == "AFDB":
            mk = dict(color="white", size=8, symbol=plotly_sym,
                      line=dict(width=1.2, color="#555555"))
        else:
            mk = dict(color="#555555", size=8, symbol=plotly_sym)
        fig.add_trace(go.Scatter(
            x=[None], y=[None], mode="markers",
            name=src_label,
            legendgroup=f"source_{source}",
            legendgrouptitle=dict(text="Source") if source == "PDB" else None,
            showlegend=True,
            marker=mk,
            hoverinfo="skip",
        ))

    _add_html_reflines(fig, agg)

    fig.update_layout(
        title="MHC groove cavity characterization — by binding status",
        xaxis_title="mean depth (Å)",
        yaxis_title="total cavity volume (Å³)",
        xaxis=dict(range=[0, 12]),
        yaxis=dict(range=[0, agg["volume"].max() * 1.05]),
        legend=dict(
            title="Binding status", x=1.01, y=1, xanchor="left", yanchor="top",
            bgcolor="rgba(255,255,255,0.9)", bordercolor="#dddddd", borderwidth=1,
            groupclick="toggleitem",
        ),
        width=1100, height=700,
        plot_bgcolor="white", paper_bgcolor="white",
    )
    fig.update_xaxes(showgrid=True, gridcolor="#eeeeee", gridwidth=0.5)
    fig.update_yaxes(showgrid=True, gridcolor="#eeeeee", gridwidth=0.5)

    out = f"{output_prefix}_by_status.html"
    fig.write_html(out)
    print(f"Interactive HTML saved: {out}")


def _add_html_reflines(fig, agg):
    for y_val, label in [(500, "500 Å³"), (1500, "1500 Å³")]:
        fig.add_hline(
            y=y_val, line_dash="dash", line_color="#cccccc", line_width=0.8,
            annotation_text=label, annotation_font_size=10,
            annotation_font_color="#aaaaaa",
        )
    fig.add_vline(
        x=4, line_dash="dash", line_color="#ddccbb", line_width=0.8,
        annotation_text="4 Å", annotation_font_size=10,
        annotation_font_color="#bbaa99",
    )


# ── Tabular outputs ──────────────────────────────────────────────────────────

def save_outputs(agg: pd.DataFrame, stats: pd.DataFrame, output_prefix: str) -> None:
    measurements = agg[[
        "pdb_id", "source", "mapped_class", "mapped_superclass",
        "binding_status", "volume", "avg_depth", "n_cavities"
    ]].copy().sort_values(["source", "mapped_class", "pdb_id"])
    measurements.columns = [
        "pdb_id", "source", "mapped_class", "mapped_superclass",
        "binding_status", "volume_A3", "avg_depth_A", "n_cavities"
    ]

    csv_path = f"{output_prefix}_measurements.csv"
    measurements.to_csv(csv_path, index=False)
    print(f"Measurements saved (CSV): {csv_path}")

    txt_path = f"{output_prefix}_measurements.txt"
    with open(txt_path, "w") as f:
        f.write("# MHC Groove Cavity Measurements\n")
        f.write("# volume_A3: summed cavity volume (Å³)\n")
        f.write("# avg_depth_A: mean cavity depth (Å)\n")
        f.write("# n_cavities: number of detected cavities\n")
        f.write("# binding_status: binder + ligand | binder only | ligand only | no contacts | unknown\n")
        f.write("# source: PDB | AFDB\n")
        f.write("#\n")
        f.write(measurements.to_string(index=False))
        f.write("\n\n")
        f.write("# ── Statistics per class and source ──\n")
        f.write(stats.to_string())
        f.write("\n")
    print(f"Measurements saved (TXT): {txt_path}")


# ── Main ─────────────────────────────────────────────────────────────────────

def main(argv=None):
    args = parse_args(argv)

    # Validate the required inputs
    for label, path in [("--cavities", args.cavities), ("--annotations", args.annotations)]:
        if not Path(path).is_file():
            print(f"Error: file not found for {label}: {path}", file=sys.stderr)
            sys.exit(1)

    # AFDB: both or neither
    has_afdb = args.cavities_afdb is not None or args.annotations_afdb is not None
    if has_afdb:
        if args.cavities_afdb is None or args.annotations_afdb is None:
            print("Error: --cavities-afdb and --annotations-afdb must be given together.",
                  file=sys.stderr)
            sys.exit(1)
        for label, path in [
            ("--cavities-afdb",    args.cavities_afdb),
            ("--annotations-afdb", args.annotations_afdb),
        ]:
            if not Path(path).is_file():
                print(f"Error: file not found for {label}: {path}", file=sys.stderr)
                sys.exit(1)

    # Load PDB
    print(f"Loading PDB cavities:         {args.cavities}")
    print(f"Loading PDB annotations:       {args.annotations}")
    pdb_merged = load_pdb(args.cavities, args.annotations)

    frames = [pdb_merged]

    # Load AFDB (optional)
    if has_afdb:
        print(f"Loading AFDB cavities:        {args.cavities_afdb}")
        print(f"Loading AFDB annotations:      {args.annotations_afdb}")
        afdb_merged = load_afdb(args.cavities_afdb, args.annotations_afdb)
        frames.append(afdb_merged)

    merged_all = pd.concat(frames, ignore_index=True)

    agg   = aggregate(merged_all)
    stats = compute_stats(agg)

    print(f"\nStructures with valid cavities: {len(agg)}")
    print(f"Per source:\n{agg['source'].value_counts().to_string()}")
    print(f"\nPer class:\n{agg['mapped_class'].value_counts().to_string()}")
    print(f"\nPor binding status:\n{agg['binding_status'].value_counts().to_string()}")

    df_out = agg[agg["volume"] > args.outlier_threshold]
    print(f"\nVolume outliers (>{args.outlier_threshold} Å³): {len(df_out)}")
    if not df_out.empty:
        print(df_out[["pdb_id", "source", "mapped_class",
                      "binding_status", "volume", "avg_depth"]].to_string(index=False))

    print(f"\nStatistics per class and source:\n{stats.to_string()}\n")

    if not args.no_static:
        plot_static_by_class(agg, args.outlier_threshold, args.output_prefix)
        plot_static_by_status(agg, args.outlier_threshold, args.output_prefix)

    if not args.no_html:
        plot_html_by_class(agg, args.outlier_threshold, args.output_prefix)
        plot_html_by_status(agg, args.outlier_threshold, args.output_prefix)

    save_outputs(agg, stats, args.output_prefix)


# ---------------------------------------------------------------------------
# run.py interface
# ---------------------------------------------------------------------------
from analysis.common import paths as _paths  # noqa: E402

CAV = _paths.DATA / "cavity"


def add_arguments(p):
    p.add_argument("step", nargs="?", default="all", choices=["scatter", "violins", "all"],
                   help="scatter = volume x depth; violins = per-class violin of each metric")
    p.add_argument("--no-html", action="store_true", help="skip the interactive Plotly figures")
    p.add_argument("--no-static", action="store_true", help="skip the PNG/PDF figures")


def cli(args):
    out = _paths.results("cavities")
    argv = ["--cavities", str(CAV / "groove_cavities_summary.csv"),
            "--annotations", str(_paths.STEP9_CSV),
            "--cavities-afdb", str(CAV / "groove_cavities_summary_afdb.csv"),
            "--annotations-afdb", str(_paths.AFDB_ANNOT_CSV),
            "--output-prefix", str(out / "mhc_cavity_scatter")]
    argv += ["--no-html"] if args.no_html else []
    argv += ["--no-static"] if args.no_static else []
    if args.step in ("scatter", "all"):
        main(argv)
    if args.step in ("violins", "all"):
        from analysis.common.style import reset_rc
        from analysis.cavity.plots import violin_column
        for col, title in (("volume_A3", "Helix Cavity Volume (Å³)"),
                           ("avg_depth_A", "Helix Cavity Average Depth (Å)")):
            reset_rc()
            violin_column.main(["--input", str(out / "mhc_cavity_scatter_measurements.csv"),
                                "--column", col, "--title", title, "--output_dir", str(out)])


if __name__ == "__main__":
    main()
