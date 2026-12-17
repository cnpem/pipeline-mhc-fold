#!/usr/bin/env python3
"""Publication-quality 2D scatter plots of MHC helix geometry.

  Panel A -- by MHC class           Panel B -- by binding status

  X : Helix COM Distance (Å)       Y : Helical Residues (%)
  Marker : circle = PDB (filled) | triangle-up = AFDB (hollow, colored edge)

Style:
  - white axes background and minimalist dashed grid (light grey, alpha 0.22)
  - fixed color dictionaries (COLOR_CLASS / COLOR_STATUS / SOURCE_STYLE)
  - one left-aligned legend column built with matplotlib.offsetbox
    (DrawingArea/HPacker/VPacker), where each section title ("MHC Class",
    "Binding Status", "Source") starts at the same x-position as the color
    squares below it
  - spine capstyle="butt" + explicit spine bounds, for clean corners

Usage
-----
  python analysis/run.py helices scatter"""

import argparse
import os
import warnings
import logging

import numpy as np
import pandas as pd
import matplotlib
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.lines import Line2D
from matplotlib.offsetbox import DrawingArea, TextArea, HPacker, VPacker, AnchoredOffsetbox
import plotly.graph_objects as go

warnings.filterwarnings("ignore")
logging.getLogger("matplotlib.font_manager").setLevel(logging.ERROR)


# ==============================================================================
#  CONFIGURATION  --  every tuneable parameter lives here
# ==============================================================================

# -- Output ----------------------------------------------------------------
INDIVIDUAL_PLOTS      = True     # one PNG/PDF/HTML per panel
COMBINED_FIGURE       = True     # the two-panel + side-legend figure
SAVE_PDF              = True     # vector PDF (editable text, see pdf.fonttype)
SAVE_PNG              = True
SAVE_PNG_TRANSPARENT  = True    # also save a transparent-background PNG
DPI                   = 300

# -- Combined-figure canvas --------------------------------------------------
FIG_W = 12.0
FIG_H = 5.9

# -- Combined-figure axes positions (figure-fraction units, 0-1) -----------
AXES_BBOX_A = (0.055, 0.120, 0.330, 0.730)   # MHC Class scatter (left)
AXES_BBOX_B = (0.440, 0.120, 0.330, 0.730)   # Binding Status scatter (right)
SHARE_AXES_LIMITS = True   # force identical xlim/ylim on both scatter panels

# -- Combined-figure legend: ONE continuous left-aligned column ------------
#  (left, bottom, width, height) in figure-fraction units — used as the
#  bbox_to_anchor for the offsetbox legend (anchored at its upper-left).
LEGEND_BBOX = (0.800, AXES_BBOX_A[1] + AXES_BBOX_A[3])  # (0.800, 0.850): same top as axes A

#  Which sections appear, and in what order.
LEGEND_SECTIONS = ["mhc_class", "binding_status", "source"]

# -- Panel letters (A / B) and titles ---------------------------------------
PANEL_LABEL_DX   = -0.012
PANEL_LABEL_DY   = 0.030
FONT_SIZE_PANEL  = 13
TITLE_PAD        = 8      # points; gap between title text and axes top spine

# -- Individual-plot canvas & axes ------------------------------------------
INDIVIDUAL_FIGSIZE  = (4.6, 4.4)
INDIVIDUAL_AXES_BBOX = (0.16, 0.14, 0.68, 0.74)   # narrower — legend sits outside-right
INDIVIDUAL_PANEL_LABEL_DX = -0.04
INDIVIDUAL_PANEL_LABEL_DY = 0.050

# -- Individual-plot legend placement ---------------------------------------
#  The legend is a single-column offsetbox placed outside the axes (right).
LEGEND_LOC_A = "outside_right"
LEGEND_LOC_B = "outside_right"
LEGEND_OUTSIDE_XANCHOR = 1.03

# -- Legend appearance (used everywhere) ------------------------------------
LEGEND_SWATCH_PX  = 10     # side (points) of the square color swatch — square, not rectangle
LEGEND_ROW_SEP    = 5      # gap (points) between swatch and its label text
LEGEND_SECTION_SEP = 8     # vertical gap (points) between the end of one section and the next header

# -- Typography ---------------------------------------------------------------
FONT_FAMILY      = ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"]
BASE_FONTSIZE    = 11
FONT_SIZE_LABEL  = 10
FONT_SIZE_TICK   = 9
FONT_SIZE_TITLE  = 12
FONT_SIZE_LEGEND = 8

# -- Markers ------------------------------------------------------------------
#  PDB: solid filled circle.  AFDB: hollow triangle (white fill, colored
#  edge) — same visual language as the groove-cavity scatter plots.
SIZE_PDB          = 40
SIZE_AFDB         = 40
ALPHA_PDB         = 0.72
ALPHA_AFDB        = 0.88
EDGE_WIDTH_AFDB   = 0.8

# -- Aesthetic toggles ---------------------------------------------------------
ADD_JITTER       = False
JITTER_STD_X     = 0.06
JITTER_STD_Y     = 0.05
JITTER_SEED      = 42

# Minimalist dashed grid.
SHOW_GRID        = True
GRID_COLOR       = "#AAAAAA"
GRID_LINESTYLE   = "--"
GRID_LINEWIDTH   = 0.55
GRID_ALPHA       = 0.22

REMOVE_TOP_SPINE   = True
REMOVE_RIGHT_SPINE = True
SPINE_LINEWIDTH    = 0.9

AXES_PADDING_FRAC  = 1   # margin around data, as a fraction of data range

# -- KDE density contours (requires scipy) -------------------------------------
ADD_DENSITY        = False
DENSITY_LEVELS     = 4
DENSITY_ALPHA      = 0.18

# -- Error bars (needs per-point uncertainty columns in CSVs) ------------------
ADD_ERRORBARS      = False
ERRBAR_XCOL        = "helix_com_dist_err"
ERRBAR_YCOL        = "helix_pct_total_err"
ERRBAR_CAPSIZE     = 2.5
ERRBAR_LINEWIDTH   = 0.65
ERRBAR_ALPHA       = 0.40


# ==============================================================================
#  PALETTES
# ==============================================================================

from analysis.common.classes import COLOR_CLASS

COLOR_STATUS = {
    "binder + ligand":  "#E06010",
    "binder only":      "#2878C8",
    "ligand only":      "#158060",
    "no contacts":      "#808078",
    "unknown":          "#C0C0B8",
}

FALLBACK_COLOR = "#999999"   # used only if a class isn't in COLOR_CLASS

# source → (matplotlib marker, plotly symbol, label)
SOURCE_STYLE = {
    "PDB":  ("o", "circle",       "PDB"),
    "AFDB": ("^", "triangle-up",  "AFDB"),
}

_X_LABEL = "Helix COM Distance (\u00c5)"
_Y_LABEL = "Helical Residues (%)"


def get_class_color(cls):
    return COLOR_CLASS.get(cls, FALLBACK_COLOR)


# ==============================================================================
#  CLI
# ==============================================================================
def parse_args(argv=None):
    p = argparse.ArgumentParser()
    p.add_argument("--pdb-helices",  required=True, help="helix table of the PDB structures")
    p.add_argument("--afdb-helices", required=True, help="helix table of the AFDB models")
    p.add_argument("--pdb-annot",    required=True, help="PDB annotation (mapped_class per pdb_id)")
    p.add_argument("--afdb-annot",   required=True, help="AFDB annotation (mapped_class per UniProt ID)")
    p.add_argument("--out-dir",      required=True, help="output folder")
    return p.parse_args(argv)


# ==============================================================================
#  GLOBAL STYLE
# ==============================================================================
def apply_rcparams():
    plt.rcParams.update({
        "font.family":           FONT_FAMILY,
        "font.size":             BASE_FONTSIZE,
        "axes.linewidth":        SPINE_LINEWIDTH,
        "axes.spines.top":       not REMOVE_TOP_SPINE,
        "axes.spines.right":     not REMOVE_RIGHT_SPINE,
        "axes.labelsize":        FONT_SIZE_LABEL,
        "axes.titlesize":        FONT_SIZE_TITLE,
        "axes.titleweight":      "bold",
        "xtick.major.width":     0.8,
        "ytick.major.width":     0.8,
        "xtick.minor.width":     0.5,
        "ytick.minor.width":     0.5,
        "xtick.major.size":      4,
        "ytick.major.size":      4,
        "xtick.labelsize":       FONT_SIZE_TICK,
        "ytick.labelsize":       FONT_SIZE_TICK,
        "xtick.minor.visible":   False,
        "ytick.minor.visible":   False,
        "legend.frameon":        False,
        "pdf.fonttype":          42,   # editable text in Illustrator / Inkscape
        "ps.fonttype":           42,
        "svg.fonttype":          "none",
        "figure.facecolor":      "white",
        "axes.facecolor":        "white",
        "savefig.dpi":           DPI,
    })


# ==============================================================================
#  DATA HELPERS
# ==============================================================================
def extract_uniprot(filename):
    s = str(filename)
    if   s.startswith("AF-"): return s.split("-")[1].upper()
    elif s.startswith("AF_"): return s.split("_")[1].upper()
    raise ValueError(f"Unexpected AFDB filename: {s!r}")


def classify_binding_status(binder, ligand):
    """Maps binder/ligand yes-no flags onto the COLOR_STATUS keys.
    Missing/NaN annotation -> "unknown". AFDB rows carry binder="no",
    ligand="no" (hardcoded upstream), which naturally resolves to
    "no contacts" here — same convention as mhc_groove_scatter.py."""
    if pd.isna(binder) or pd.isna(ligand):
        return "unknown"
    b, l = str(binder).strip().lower(), str(ligand).strip().lower()
    if b == "yes" and l == "yes": return "binder + ligand"
    if b == "yes" and l == "no":  return "binder only"
    if b == "no"  and l == "yes": return "ligand only"
    if b == "no"  and l == "no":  return "no contacts"
    return "unknown"


def compute_data_limits(df, xcol, ycol, padding_frac=None):
    if padding_frac is None:
        padding_frac = AXES_PADDING_FRAC
    x_min, x_max = df[xcol].min(), df[xcol].max()
    y_min, y_max = df[ycol].min(), df[ycol].max()
    x_pad = (x_max - x_min) * padding_frac
    y_pad = (y_max - y_min) * padding_frac
    return (x_min - x_pad, x_max + x_pad), (y_min - y_pad, y_max + y_pad)


# ==============================================================================
#  DRAWING HELPERS
# ==============================================================================
def style_ax(ax):
    """White background, minimalist dashed grid, spines trimmed with no
    corner overshoot (capstyle='butt')."""
    ax.spines["top"].set_visible(not REMOVE_TOP_SPINE)
    ax.spines["right"].set_visible(not REMOVE_RIGHT_SPINE)
    for sp in ax.spines.values():
        sp.set_linewidth(SPINE_LINEWIDTH)
    ax.spines["left"].set_capstyle("butt")
    ax.spines["bottom"].set_capstyle("butt")
    ax.set_facecolor("white")
    ax.set_axisbelow(True)
    if SHOW_GRID:
        ax.grid(True, which="major", color=GRID_COLOR, linestyle=GRID_LINESTYLE,
                linewidth=GRID_LINEWIDTH, alpha=GRID_ALPHA, zorder=0)


def add_panel_label_fig(fig, bbox, letter, dx=None, dy=None):
    dx = PANEL_LABEL_DX if dx is None else dx
    dy = PANEL_LABEL_DY if dy is None else dy
    x = bbox[0] + dx
    y = bbox[1] + bbox[3] + dy
    fig.text(x, y, letter, fontsize=FONT_SIZE_PANEL, fontweight="bold",
             va="bottom", ha="left")


def maybe_jitter(x, y):
    if not ADD_JITTER:
        return x, y
    rng = np.random.default_rng(JITTER_SEED)
    return (x + rng.normal(0, JITTER_STD_X, x.shape),
            y + rng.normal(0, JITTER_STD_Y, y.shape))


def draw_density(ax, x, y, color):
    if not ADD_DENSITY or len(x) < 10:
        return
    try:
        from scipy.stats import gaussian_kde
        k = gaussian_kde(np.vstack([x, y]))
        xi = np.linspace(x.min(), x.max(), 120)
        yi = np.linspace(y.min(), y.max(), 120)
        Xi, Yi = np.meshgrid(xi, yi)
        Zi = k(np.vstack([Xi.ravel(), Yi.ravel()])).reshape(Xi.shape)
        ax.contourf(Xi, Yi, Zi, DENSITY_LEVELS, colors=[color], alpha=DENSITY_ALPHA, zorder=1)
    except Exception as e:
        warnings.warn(f"KDE failed: {e}")


def scatter_group(ax, xs, ys, source, color, xerr=None, yerr=None, zorder=3):
    """PDB -> solid filled circle. AFDB -> hollow triangle (white fill,
    colored edge) — matches the groove-cavity plots' visual language."""
    xs = np.asarray(xs, dtype=float)
    ys = np.asarray(ys, dtype=float)
    source = np.asarray(source, dtype=str)

    m_pdb = source == "PDB"
    if m_pdb.any():
        xi, yi = maybe_jitter(xs[m_pdb], ys[m_pdb])
        draw_density(ax, xi, yi, color)
        ax.scatter(xi, yi, marker=SOURCE_STYLE["PDB"][0], s=SIZE_PDB,
                   c=color, linewidths=0, alpha=ALPHA_PDB, zorder=zorder,
                   rasterized=True)
        if ADD_ERRORBARS and xerr is not None and yerr is not None:
            xe = xerr[m_pdb] if np.ndim(xerr) > 0 else xerr
            ye = yerr[m_pdb] if np.ndim(yerr) > 0 else yerr
            ax.errorbar(xi, yi, xerr=xe, yerr=ye, fmt="none", ecolor=color,
                        alpha=ERRBAR_ALPHA, capsize=ERRBAR_CAPSIZE,
                        elinewidth=ERRBAR_LINEWIDTH, zorder=zorder - 1)

    m_afdb = source == "AFDB"
    if m_afdb.any():
        xi, yi = maybe_jitter(xs[m_afdb], ys[m_afdb])
        draw_density(ax, xi, yi, color)
        ax.scatter(xi, yi, marker=SOURCE_STYLE["AFDB"][0], s=SIZE_AFDB,
                   facecolors="white", edgecolors=color, linewidths=EDGE_WIDTH_AFDB,
                   alpha=ALPHA_AFDB, zorder=zorder, rasterized=True)
        if ADD_ERRORBARS and xerr is not None and yerr is not None:
            xe = xerr[m_afdb] if np.ndim(xerr) > 0 else xerr
            ye = yerr[m_afdb] if np.ndim(yerr) > 0 else yerr
            ax.errorbar(xi, yi, xerr=xe, yerr=ye, fmt="none", ecolor=color,
                        alpha=ERRBAR_ALPHA, capsize=ERRBAR_CAPSIZE,
                        elinewidth=ERRBAR_LINEWIDTH, zorder=zorder - 1)


def _get_err(df):
    if not ADD_ERRORBARS:
        return None, None
    return (df[ERRBAR_XCOL].values if ERRBAR_XCOL in df.columns else None,
            df[ERRBAR_YCOL].values if ERRBAR_YCOL in df.columns else None)


def _save(fig, stem):
    if SAVE_PNG:
        fig.savefig(f"{stem}.png")
    if SAVE_PNG_TRANSPARENT:
        fig.savefig(f"{stem}_transparent.png", transparent=True)
    if SAVE_PDF:
        fig.savefig(f"{stem}.pdf")


def _save_individual(fig, stem, extra_artists=()):
    if SAVE_PNG:
        fig.savefig(f"{stem}.png", bbox_inches="tight", pad_inches=0.15,
                    bbox_extra_artists=extra_artists)
    if SAVE_PNG_TRANSPARENT:
        fig.savefig(f"{stem}_transparent.png", transparent=True,
                    bbox_inches="tight", pad_inches=0.15, bbox_extra_artists=extra_artists)
    if SAVE_PDF:
        fig.savefig(f"{stem}.pdf", bbox_inches="tight", pad_inches=0.15,
                    bbox_extra_artists=extra_artists)


# ==============================================================================
#  UNIFIED OFFSETBOX LEGEND  (one continuous, left-aligned column)
# ==============================================================================
#  Section titles are BOLD and start at the EXACT same x as the color
#  squares below them (not at the label text's x). This only works by
#  hand-building the legend with offsetbox primitives: each header row is
#  an HPacker containing ONLY the text (no swatch), while each entry row
#  is an HPacker containing [swatch, text]. The outer VPacker uses
#  align="left", which left-aligns every child HPacker — since the header
#  HPacker has no swatch taking up space, its text lands exactly where the
#  swatch of a normal row would start.
def _make_color_swatch(color, size=LEGEND_SWATCH_PX):
    da = DrawingArea(size, size, 0, 0)
    da.add_artist(mpatches.Rectangle((0, 0), size, size, facecolor=color, edgecolor="none"))
    return da


def _make_marker_swatch(marker, facecolor, edgecolor="#555555", size=LEGEND_SWATCH_PX):
    da = DrawingArea(size, size, 0, 0)
    line = Line2D([size / 2], [size / 2], marker=marker, linestyle="none",
                  markersize=7, markerfacecolor=facecolor, markeredgecolor=edgecolor,
                  markeredgewidth=1.0)
    da.add_artist(line)
    return da


def _make_row(swatch_da, label, fontsize=FONT_SIZE_LEGEND):
    txt = TextArea(label, textprops=dict(fontsize=fontsize))
    return HPacker(children=[swatch_da, txt], align="center", pad=0, sep=LEGEND_ROW_SEP)


def _make_header(label, fontsize=FONT_SIZE_LEGEND):
    txt = TextArea(label, textprops=dict(fontsize=fontsize, fontweight="bold"))
    return HPacker(children=[txt], align="left", pad=0, sep=0)


def _make_spacer(height=LEGEND_SECTION_SEP):
    return DrawingArea(1, height, 0, 0)


def _build_legend_box(sections, fontsize=FONT_SIZE_LEGEND):
    """sections: list of (title, items). Each item is a dict:
      {"kind": "square", "color": "#hex", "label": "..."}                for color-coded entries
      {"kind": "marker", "marker": "o"/"^", "facecolor": .., "edgecolor": .., "label": ..}  for shape entries
    """
    rows = []
    for i, (title, items) in enumerate(sections):
        if i > 0:
            rows.append(_make_spacer())
        rows.append(_make_header(title, fontsize))
        for it in items:
            if it["kind"] == "square":
                swatch = _make_color_swatch(it["color"])
            else:
                swatch = _make_marker_swatch(it["marker"], it["facecolor"], it.get("edgecolor", "#555555"))
            rows.append(_make_row(swatch, it["label"], fontsize))
    return VPacker(children=rows, align="left", pad=0, sep=3)


def attach_offsetbox_legend(target, sections, bbox_to_anchor, bbox_transform,
                             loc="upper left", fontsize=FONT_SIZE_LEGEND):
    """`target` must support .add_artist() — either an Axes or a Figure."""
    box = _build_legend_box(sections, fontsize=fontsize)
    ao = AnchoredOffsetbox(loc=loc, child=box, bbox_to_anchor=bbox_to_anchor,
                            bbox_transform=bbox_transform, frameon=False,
                            pad=0, borderpad=0)
    target.add_artist(ao)
    return ao


# ── Legend-content factories ──────────────────────────────────────────────────
def _mhc_items(classes):
    return [{"kind": "square", "color": get_class_color(cls), "label": cls}
            for cls in classes]


def _status_items(df):
    present = [s for s in COLOR_STATUS if s in df["binding_status"].values]
    return [{"kind": "square", "color": COLOR_STATUS[s], "label": s} for s in present]


def _source_items():
    items = []
    for src, (marker, _, label) in SOURCE_STYLE.items():
        facecolor = "white" if src == "AFDB" else "#555555"
        items.append({"kind": "marker", "marker": marker, "facecolor": facecolor,
                      "edgecolor": "#555555", "label": label})
    return items


def _build_legend_sections(df, classes):
    registry = {
        "mhc_class":      ("MHC Class", _mhc_items(classes)),
        "binding_status": ("Binding Status", _status_items(df)),
        "source":         ("Source", _source_items()),
    }
    return [registry[key] for key in LEGEND_SECTIONS if key in registry]


def _attach_panel_legend(ax, sections, loc, fontsize=FONT_SIZE_LEGEND):
    if loc == "outside_right":
        bbox_to_anchor = (LEGEND_OUTSIDE_XANCHOR, 1.0)
    else:
        bbox_to_anchor = (1.02, 1.0)
    return attach_offsetbox_legend(ax, sections, bbox_to_anchor=bbox_to_anchor,
                                   bbox_transform=ax.transAxes, loc="upper left",
                                   fontsize=fontsize)


# ==============================================================================
#  PANEL BUILDERS
# ==============================================================================
def build_panel_A(ax, df, classes, xlim=None, ylim=None, add_legend=False):
    """MHC Class scatter panel."""
    for cls in classes:
        sub = df[df["mapped_class"] == cls]
        if sub.empty:
            continue
        xe, ye = _get_err(sub)
        scatter_group(ax, sub["helix_com_dist"].values, sub["helix_pct_total"].values,
                      sub["source"].values, get_class_color(cls), xerr=xe, yerr=ye)
    ax.set_xlabel(_X_LABEL)
    ax.set_ylabel(_Y_LABEL)
    ax.set_title("MHC Class", pad=TITLE_PAD)
    style_ax(ax)
    if xlim is not None: ax.set_xlim(xlim)
    if ylim is not None: ax.set_ylim(ylim)
    ao = None
    if add_legend:
        sections = [("MHC Class", _mhc_items(classes)), ("Source", _source_items())]
        ao = _attach_panel_legend(ax, sections, LEGEND_LOC_A, FONT_SIZE_LEGEND)
    return ao


def build_panel_B(ax, df, xlim=None, ylim=None, add_legend=False):
    """Binding Status scatter panel."""
    present = [s for s in COLOR_STATUS if s in df["binding_status"].values]
    for st in present:
        sub = df[df["binding_status"] == st]
        xe, ye = _get_err(sub)
        scatter_group(ax, sub["helix_com_dist"].values, sub["helix_pct_total"].values,
                      sub["source"].values, COLOR_STATUS[st], xerr=xe, yerr=ye)
    ax.set_xlabel(_X_LABEL)
    ax.set_ylabel(_Y_LABEL)
    ax.set_title("Binding Status", pad=TITLE_PAD)
    style_ax(ax)
    if xlim is not None: ax.set_xlim(xlim)
    if ylim is not None: ax.set_ylim(ylim)
    ao = None
    if add_legend:
        sections = [("Binding Status", _status_items(df)), ("Source", _source_items())]
        ao = _attach_panel_legend(ax, sections, LEGEND_LOC_B, FONT_SIZE_LEGEND)
    return ao


# ==============================================================================
#  COMBINED FIGURE  (2 panels + one unified legend column, explicit bboxes)
# ==============================================================================
def build_combined(df, classes, out_dir):
    fig = plt.figure(figsize=(FIG_W, FIG_H))

    ax_A = fig.add_axes(AXES_BBOX_A)
    ax_B = fig.add_axes(AXES_BBOX_B)

    if SHARE_AXES_LIMITS:
        xlim, ylim = compute_data_limits(df, "helix_com_dist", "helix_pct_total")
    else:
        xlim = ylim = None

    build_panel_A(ax_A, df, classes, xlim=xlim, ylim=ylim, add_legend=False)
    build_panel_B(ax_B, df, xlim=xlim, ylim=ylim, add_legend=False)

    sections = _build_legend_sections(df, classes)
    ao = attach_offsetbox_legend(fig, sections, bbox_to_anchor=LEGEND_BBOX,
                                 bbox_transform=fig.transFigure, loc="upper left",
                                 fontsize=FONT_SIZE_LEGEND)

    add_panel_label_fig(fig, AXES_BBOX_A, "A")
    add_panel_label_fig(fig, AXES_BBOX_B, "B")

    stem = os.path.join(out_dir, "fig_combined_AB")
    _save(fig, stem)
    plt.close(fig)
    print(f"  Combined → fig_combined_AB.png" + (" + .pdf" if SAVE_PDF else ""))


# ==============================================================================
#  INDIVIDUAL PLOTS
# ==============================================================================
def build_individual(df, classes, out_dir):
    specs = [
        ("A", "plot1_by_class",
         lambda ax: build_panel_A(ax, df, classes, add_legend=True)),
        ("B", "plot2_binding_status",
         lambda ax: build_panel_B(ax, df, add_legend=True)),
    ]
    for letter, stem, builder in specs:
        fig = plt.figure(figsize=INDIVIDUAL_FIGSIZE)
        ax = fig.add_axes(INDIVIDUAL_AXES_BBOX)
        ao = builder(ax)
        add_panel_label_fig(fig, INDIVIDUAL_AXES_BBOX, letter,
                            dx=INDIVIDUAL_PANEL_LABEL_DX, dy=INDIVIDUAL_PANEL_LABEL_DY)
        path = os.path.join(out_dir, stem)
        _save_individual(fig, path, extra_artists=(ao,) if ao is not None else ())
        plt.close(fig)
        print(f"  Panel {letter} → {stem}.png" + (" + .pdf" if SAVE_PDF else ""))


# ==============================================================================
#  PLOTLY INTERACTIVE
# ==============================================================================
def _plotly_layout(title, width, height, margin_r, legend_title):
    return dict(title=title, template="simple_white",
                xaxis_title=_X_LABEL, yaxis_title=_Y_LABEL,
                width=width, height=height,
                legend=dict(title=legend_title, x=1.02, y=1, xanchor="left",
                            bordercolor="black", borderwidth=1),
                margin=dict(r=margin_r))


def _pm(color, symbols):
    return dict(color=color, size=8, symbol=symbols,
                line=dict(width=1, color="black"), opacity=ALPHA_PDB)


def save_plotly_A(df, classes, out_dir):
    fig = go.Figure()
    for cls in classes:
        sub = df[df["mapped_class"] == cls]
        if sub.empty:
            continue
        fig.add_trace(go.Scatter(
            x=sub["helix_com_dist"], y=sub["helix_pct_total"],
            mode="markers", name=cls,
            marker=_pm(get_class_color(cls), sub["symbol"].tolist()),
            customdata=sub[["source", "file"]].values, text=[cls] * len(sub),
            hovertemplate="<b>Class:</b> %{text}<br><b>Source:</b> %{customdata[0]}<br>"
                          "<b>File:</b> %{customdata[1]}<br>"
                          "<b>COM Dist:</b> %{x:.2f} \u00c5<br>"
                          "<b>Helical Res:</b> %{y:.2f}%<extra></extra>"))
    fig.update_layout(**_plotly_layout("Helix Geometry by MHC Class", 980, 640, 220, "MHC Class"))
    fig.write_html(os.path.join(out_dir, "plot1_by_class.html"))


def save_plotly_B(df, out_dir):
    present = [s for s in COLOR_STATUS if s in df["binding_status"].values]
    fig = go.Figure()
    for st in present:
        sub = df[df["binding_status"] == st]
        fig.add_trace(go.Scatter(
            x=sub["helix_com_dist"], y=sub["helix_pct_total"],
            mode="markers", name=st,
            marker=_pm(COLOR_STATUS[st], sub["symbol"].tolist()),
            customdata=sub[["source", "file", "binder", "ligand"]].values, text=[st] * len(sub),
            hovertemplate="<b>Status:</b> %{text}<br><b>Binder:</b> %{customdata[2]}<br>"
                          "<b>Ligand:</b> %{customdata[3]}<br>"
                          "<b>COM Dist:</b> %{x:.2f} \u00c5<br>"
                          "<b>Helical Res:</b> %{y:.2f}%<extra></extra>"))
    fig.update_layout(**_plotly_layout("Helix Geometry by Binding Status", 1020, 640, 250, "Binding Status"))
    fig.write_html(os.path.join(out_dir, "plot2_binding_status.html"))


# ==============================================================================
#  MAIN
# ==============================================================================
def main(argv=None):
    args = parse_args(argv)
    apply_rcparams()
    os.makedirs(args.out_dir, exist_ok=True)

    df_pdb_main   = pd.read_csv(args.pdb_helices)
    df_afdb_main  = pd.read_csv(args.afdb_helices)
    df_pdb_annot  = pd.read_csv(args.pdb_annot)
    df_afdb_annot = pd.read_csv(args.afdb_annot)

    df_pdb_main["pdb_id"]  = df_pdb_main["file"].str[:4].str.upper()
    df_pdb_annot["pdb_id"] = df_pdb_annot["pdb_id"].astype(str).str.upper()
    df_pdb = pd.merge(df_pdb_main,
                      df_pdb_annot[["pdb_id", "mapped_class", "binder", "ligand"]],
                      on="pdb_id", how="left")
    df_pdb["source"] = "PDB"

    df_afdb_main["uniprot_id"]  = df_afdb_main["file"].apply(extract_uniprot)
    df_afdb_annot["uniprot_id"] = df_afdb_annot["uniprot_id"].astype(str).str.upper()
    df_afdb = pd.merge(df_afdb_main,
                       df_afdb_annot[["uniprot_id", "mapped_class"]],
                       on="uniprot_id", how="left")
    df_afdb["source"] = "AFDB"
    df_afdb["binder"] = "no"
    df_afdb["ligand"] = "no"

    df = pd.concat([df_pdb, df_afdb], ignore_index=True)
    df = df.dropna(subset=["helix_pct_total", "helix_com_dist", "mapped_class"])
    df["binding_status"] = df.apply(lambda r: classify_binding_status(r["binder"], r["ligand"]), axis=1)
    df["symbol"] = df["source"].map({"PDB": "circle", "AFDB": "triangle-up"})

    n_pdb = (df["source"] == "PDB").sum()
    n_afdb = (df["source"] == "AFDB").sum()
    print(f"Structures: {len(df)}  ({n_pdb} PDB | {n_afdb} AFDB)")
    print("Binding-status distribution:")
    print(df["binding_status"].value_counts().to_string())
    print()

    classes = [c for c in COLOR_CLASS if c in df["mapped_class"].values]
    extra = sorted(set(df["mapped_class"].dropna().unique()) - set(COLOR_CLASS))
    classes += extra   # anything not in the manual palette falls back to FALLBACK_COLOR

    print("Palette (MHC Class):")
    for c in classes:
        origin = "manual" if c in COLOR_CLASS else "fallback"
        print(f"  {get_class_color(c)}  {c:20s}  ({origin})")
    print()

    if INDIVIDUAL_PLOTS:
        build_individual(df, classes, args.out_dir)
        save_plotly_A(df, classes, args.out_dir)
        save_plotly_B(df, args.out_dir)
        print("  Plotly HTML files saved.")

    if COMBINED_FIGURE:
        build_combined(df, classes, args.out_dir)

    print(f"\nDone. Outputs in: {args.out_dir}")


if __name__ == "__main__":
    main()