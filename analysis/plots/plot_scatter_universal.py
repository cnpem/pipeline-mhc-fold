#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
plot_scatter.py — Scatter plot universal (versão FULL: eixos + legenda)

Derivado de `pca_mhc_analysis_video.ipynb`. Mantém o mesmo estilo visual
(Nature-like, spines com alpha, sem ticks, legenda externa com contagem n).

Uso mínimo:
    python plot_scatter.py --csv dados.csv --x PC1 --y PC2 --title "PCA — MHC-I"

Outros exemplos:
    python plot_scatter.py --csv umap.csv --x UMAP1 --y UMAP2 \
        --title "UMAP" --xlabel "UMAP 1" --ylabel "UMAP 2" --prefix umap

    # destacar classes específicas (as demais ficam cinza)
    python plot_scatter.py --csv dados.csv --x PC1 --y PC2 --title "MR1 focus" \
        --highlight "MR1" "MR1 SC"

    # rótulos de centróide por classe
    python plot_scatter.py --csv dados.csv --x PC1 --y PC2 --title "PCA" --centroids

Os valores no bloco SETUP abaixo são os *defaults*; qualquer flag de CLI
sobrescreve o default correspondente.
"""

from __future__ import annotations

import argparse
import logging
import re
import warnings
from pathlib import Path

import matplotlib
import matplotlib.colors as mcolors
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.offsetbox import AnchoredOffsetbox, DrawingArea, HPacker, TextArea, VPacker

warnings.filterwarnings("ignore")
logging.getLogger("matplotlib.font_manager").setLevel(logging.ERROR)

try:
    from adjustText import adjust_text
    HAS_ADJUSTTEXT = True
except ImportError:
    HAS_ADJUSTTEXT = False


# ╔══════════════════════════════════════════════════════════════════════════════╗
# ║                       S E T U P  —  defaults, edite aqui                     ║
# ╚══════════════════════════════════════════════════════════════════════════════╝

# ── Entrada ───────────────────────────────────────────────────────────────────
CSV_PATH      = "pca_coordinates.csv"
X_COLUMN      = "PC1"
Y_COLUMN      = "PC2"
TITLE         = ""                 # "" = sem título
LABEL_COLUMN  = "mapped_class"     # coluna das classes (fixa no projeto)

# ── Saída ─────────────────────────────────────────────────────────────────────
OUTPUT_DIR    = Path("figures")
PREFIX        = "scatter"
SAVE_PDF      = True
SAVE_PNG      = True
SAVE_PNG_TRANSPARENT = False
DPI           = 300

FIG_W         = 7
FIG_H         = 6.25

# ── Moldura do gráfico (spines) ───────────────────────────────────────────────
# Spines top/right sempre ocultas (via rcParams); só bottom/left são desenhadas.
AXES_FRAME_ALPHA = 1.0    # 0.0 = invisível · 1.0 = totalmente opaco
SPINE_LW         = 0.8
SPINE_COLOR      = "black"
SHOW_TICKS       = True   # True = mostra ticks e números nos eixos

# ── Pontos ────────────────────────────────────────────────────────────────────
# Marcadores sólidos (fill = edge, mesma cor), sem transparência -- igual ao
# scatter de afdb_similarities/script.py.
POINT_SIZE      = 32
ALPHA_FULL      = 1.0     # alpha padrão (sem highlight)
ALPHA_HIGHLIGHT = 1.0     # alpha das classes destacadas
ALPHA_GREY      = 0.18    # alpha das classes não-destacadas
MARKER          = "o"
EDGE_LW         = 1.0
RASTERIZED      = True    # pontos rasterizados no PDF (arquivo mais leve)

# ── Destaque de classes ───────────────────────────────────────────────────────
HIGHLIGHT_CLASSES = None  # None = todas coloridas · ["MR1", "CD1"] = destaca só essas
GREY_COLOR        = "#C0C0C0"

# ── Rótulos de centróide ──────────────────────────────────────────────────────
SHOW_CENTROID_LABELS = False
CENTROID_FONTSIZE    = 8.5
CENTROID_FONTWEIGHT  = "bold"
CENTROID_LABEL_PAD   = 0.04
CENTROID_BBOX        = True
CENTROID_BBOX_ALPHA  = 0.55
CENTROID_BBOX_PAD    = 2
CENTROID_STAT        = "median"   # "median" ou "mean"

# ── Paleta de cores — mesma usada nos outros scripts do projeto ───────────────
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

# NOVO: ordem canônica por gene (mesma ordem usada em
# helices/legacy_dssp/plots/plot_heatmap.py::GENE_ORDER) -- HLA -> MR1 -> CD1 -> EPCR ->
# ZAG -> HFE -> FcRn -> MIC -> ULBP -> UL18 -> OMCP -> 2L. Usada por
# --class-order gene_order (tipicamente combinado com --label-column gene_name).
GENE_ORDER = [
    "HLA-A", "HLA-B", "HLA-C", "HLA-E", "HLA-F", "HLA-G",
    "MR1",
    "CD1a", "CD1b", "CD1c", "CD1d", "CD1e",
    "EPCR",
    "ZAG",
    "HFE",
    "FcRn",
    "MICA", "MICB",
    "ULBP",
    "UL18",
    "OMCP",
    "2L",
]

# NOVO: ordem canônica de classe/família MHC (agregada, não por gene
# individual -- ver GENE_ORDER acima para isso) para legenda e z-order.
# Ver CLAUDE.md, "Convenções de código" -> "Ordem canônica de classe/família
# MHC em plots". Usada por --class-order family_order (tipicamente combinado
# com --label-column mapped_class, o default).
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

# ── Grid ──────────────────────────────────────────────────────────────────────
# O grid sutil (alpha 0.25, cinza) fica sempre ativo via rcParams (axes.grid),
# igual a afdb_similarities/script.py.

# ── Legenda ───────────────────────────────────────────────────────────────────
# Legenda manual (offsetbox) com quadrados de cor, igual a
# afdb_similarities/script.py -- não usa mais ax.legend()/Patch.
SHOW_LEGEND      = True
LEGEND_OUTSIDE   = True
LEGEND_TITLE     = "MHC family"
LEGEND_SHOW_N    = True     # mostra "(n=123)" ao lado do nome da classe
LEGEND_FONTSIZE  = 8

# ── Layout / limites ──────────────────────────────────────────────────────────
PADDING_FRAC    = 0.06
AXES_BBOX_LEGEND_OUT = (0.07, 0.13, 0.64, 0.82)
AXES_BBOX_NO_LEGEND  = (0.09, 0.13, 0.87, 0.82)

# ── Título ────────────────────────────────────────────────────────────────────
# Tamanho = base_fontsize + 1 (igual a axes.titlesize em afdb_similarities/script.py)
TITLE_FONTWEIGHT = "bold"
TITLE_PAD        = 10
TITLE_LOC        = "left"   # "left" | "center" | "right"

# ── Ordenação das classes na legenda / z-order ────────────────────────────────
# "x_desc" = média de X decrescente (comportamento do notebook)
# "x_asc" | "alpha" | "count_desc" | "count_asc" | "palette"
CLASS_ORDER = "x_desc"

# ── Fonte ─────────────────────────────────────────────────────────────────────
FONT_FAMILY   = ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"]
BASE_FONTSIZE = 9


# ╔══════════════════════════════════════════════════════════════════════════════╗
# ║                              rcParams — estilo Nature                        ║
# ╚══════════════════════════════════════════════════════════════════════════════╝

def apply_rcparams(cfg):
    plt.rcParams.update({
        "figure.dpi":        120,
        "savefig.dpi":       cfg.dpi,
        "font.family":       "sans-serif",
        "font.sans-serif":   cfg.font_family,
        "font.size":         cfg.base_fontsize,
        "axes.titlesize":    cfg.base_fontsize + 1,
        "axes.titleweight":  "bold",
        "axes.labelsize":    cfg.base_fontsize,
        "xtick.labelsize":   cfg.base_fontsize - 1,
        "ytick.labelsize":   cfg.base_fontsize - 1,
        "axes.linewidth":    0.8,
        "axes.spines.top":   False,
        "axes.spines.right": False,
        "xtick.major.width": 0.8,
        "ytick.major.width": 0.8,
        "axes.grid":         True,
        "grid.alpha":        0.25,
        "grid.linewidth":    0.5,
        "grid.color":        "#b0b0b0",
        "axes.axisbelow":    True,
        "legend.frameon":    False,
        "legend.fontsize":   cfg.legend_fontsize,
        "savefig.bbox":      "tight",
        "pdf.fonttype":      42,      # texto editável em PDF
        "ps.fonttype":       42,
        "svg.fonttype":      "none",
        "figure.facecolor":  "white",
        "axes.facecolor":    "white",
    })


# ╔══════════════════════════════════════════════════════════════════════════════╗
# ║                                  Helpers                                     ║
# ╚══════════════════════════════════════════════════════════════════════════════╝

def make_qualitative_palette(n):
    """n cores distintas via tab20 + tab20b + tab20c (60); completa com HSV."""
    colors = []
    for cmap_name in ("tab20", "tab20b", "tab20c"):
        cmap = plt.get_cmap(cmap_name)
        colors.extend(mcolors.to_hex(cmap(i)) for i in range(cmap.N))
        if len(colors) >= n:
            break
    if len(colors) < n:
        extra = n - len(colors)
        hues = np.linspace(0, 1, extra, endpoint=False)
        colors.extend(mcolors.to_hex(mcolors.hsv_to_rgb([h, 0.65, 0.85])) for h in hues)
    return colors[:n]


def build_auto_palette(classes):
    """Cor automática determinística para classes sem cor manual em COLOR_CLASS."""
    uncovered = sorted(c for c in classes if c not in COLOR_CLASS)
    return dict(zip(uncovered, make_qualitative_palette(len(uncovered))))


def make_color_getter(auto_palette):
    def get_color(cls):
        if cls in COLOR_CLASS:
            return COLOR_CLASS[cls]
        return auto_palette.get(cls, FALLBACK_COLOR)
    return get_color


def col_to_label(col: str) -> str:
    """'PC1' → 'PC 1', 'UMAP2' → 'UMAP 2', 'umap_1' → 'UMAP 1'."""
    col = col.strip()
    m = re.match(r"([A-Za-z_]+?)[\s_-]?(\d+)$", col)
    if m:
        prefix = m.group(1).replace("_", "").upper()
        return f"{prefix} {m.group(2)}"
    return col


def order_classes(df, cfg):
    """Ordem das classes conforme CLASS_ORDER."""
    mode = cfg.class_order
    if mode == "alpha":
        return sorted(df[LABEL_COLUMN].dropna().unique().tolist())
    if mode == "palette":
        present = set(df[LABEL_COLUMN].dropna().unique())
        ordered = [c for c in COLOR_CLASS if c in present]
        ordered += sorted(present - set(ordered))
        return ordered
    if mode == "gene_order":
        present = set(df[LABEL_COLUMN].dropna().unique())
        ordered = [c for c in GENE_ORDER if c in present]
        ordered += sorted(present - set(ordered))
        return ordered
    if mode == "family_order":
        present = set(df[LABEL_COLUMN].dropna().unique())
        ordered = [c for c in FAMILY_ORDER if c in present]
        ordered += sorted(present - set(ordered))
        return ordered
    if mode in ("count_desc", "count_asc"):
        vc = df[LABEL_COLUMN].value_counts(ascending=(mode == "count_asc"))
        return vc.index.tolist()
    # x_desc / x_asc
    return (
        df.groupby(LABEL_COLUMN)[cfg.x]
        .mean()
        .sort_values(ascending=(mode == "x_asc"))
        .index.tolist()
    )


def compute_data_limits(df, cfg):
    """xlim/ylim com margem proporcional."""
    x_min, x_max = df[cfg.x].min(), df[cfg.x].max()
    y_min, y_max = df[cfg.y].min(), df[cfg.y].max()
    x_pad = (x_max - x_min) * cfg.padding_frac
    y_pad = (y_max - y_min) * cfg.padding_frac
    return (x_min - x_pad, x_max + x_pad), (y_min - y_pad, y_max + y_pad)


def get_centroids(df, cfg):
    """DataFrame com centróides por classe."""
    grp = df.groupby(LABEL_COLUMN)[[cfg.x, cfg.y]]
    cen = grp.median() if CENTROID_STAT == "median" else grp.mean()
    return cen.reset_index().rename(columns={LABEL_COLUMN: "class"})


def bbox_style(color):
    return dict(
        boxstyle=f"round,pad={CENTROID_BBOX_PAD / 72:.3f}",
        facecolor=color,
        alpha=CENTROID_BBOX_ALPHA,
        linewidth=0,
    )


def compute_label_positions(df, cfg, bbox):
    """Roda adjustText uma vez e devolve {classe: {'anchor':(x,y), 'pos':(x,y)}}.

    A posição não depende do highlight (só a cor depende), então é calculada
    uma vez só — labels não "tremem" entre variantes.
    """
    fig = plt.figure(figsize=(cfg.fig_w, cfg.fig_h))
    ax = fig.add_axes(bbox)
    xlim, ylim = compute_data_limits(df, cfg)
    ax.set_xlim(xlim)
    ax.set_ylim(ylim)

    centroids = get_centroids(df, cfg)
    texts, names, anchors = [], [], []
    for _, row in centroids.iterrows():
        anchor = (row[cfg.x], row[cfg.y] + CENTROID_LABEL_PAD)
        txt = ax.text(*anchor, row["class"],
                      fontsize=CENTROID_FONTSIZE, fontweight=CENTROID_FONTWEIGHT)
        texts.append(txt)
        names.append(row["class"])
        anchors.append(anchor)

    if HAS_ADJUSTTEXT:
        adjust_text(texts, ax=ax, expand_points=(1.4, 1.4), force_points=(0.3, 0.3))

    positions = {n: {"anchor": a, "pos": t.get_position()}
                 for n, t, a in zip(names, texts, anchors)}
    plt.close(fig)
    return positions


def draw_centroid_labels(ax, positions, get_color, highlight=None):
    """Desenha labels em posições já calculadas (sem re-rodar adjustText)."""
    for cls, info in positions.items():
        x, y = info["pos"]
        ax0, ay0 = info["anchor"]
        color = get_color(cls)
        if highlight is not None and cls not in highlight:
            color = GREY_COLOR
        if abs(x - ax0) > 1e-6 or abs(y - ay0) > 1e-6:
            ax.plot([ax0, x], [ay0, y], color="#777777", lw=0.6,
                    zorder=9, solid_capstyle="round")
        ax.text(
            x, y, cls,
            fontsize=CENTROID_FONTSIZE,
            fontweight=CENTROID_FONTWEIGHT,
            color="white" if CENTROID_BBOX else color,
            ha="center", va="bottom", zorder=10,
            bbox=bbox_style(color) if CENTROID_BBOX else None,
        )


def resolve_highlight(cls, get_color, highlight):
    """(color, alpha, zorder) para uma classe dado o highlight atual."""
    if highlight is None:
        return get_color(cls), ALPHA_FULL, 3
    if cls in highlight:
        return get_color(cls), ALPHA_HIGHLIGHT, 4
    return GREY_COLOR, ALPHA_GREY, 2


# ╔══════════════════════════════════════════════════════════════════════════════╗
# ║        Legenda manual via matplotlib.offsetbox -- mesma técnica de           ║
# ║        afdb_similarities/script.py (quadrados de cor, sem moldura)           ║
# ╚══════════════════════════════════════════════════════════════════════════════╝

def build_manual_legend(ax, sections, swatch_size=11, font_size=None, item_sep=5,
                         loc="upper left", bbox_to_anchor=(1.02, 1.0)):
    fontsize = font_size or plt.rcParams["font.size"]
    rows = []
    for title, entries in sections:
        title_box = TextArea(title, textprops=dict(fontsize=fontsize, fontweight="bold"))
        rows.append(HPacker(children=[title_box], align="left", pad=0, sep=0))
        for entry in entries:
            da = DrawingArea(swatch_size, swatch_size, 0, 0)
            rect = mpatches.Rectangle((0, 0), swatch_size, swatch_size,
                                       facecolor=entry["fill"], edgecolor=entry["edge"], linewidth=1.2)
            da.add_artist(rect)
            text_box = TextArea(entry["label"], textprops=dict(fontsize=fontsize))
            rows.append(HPacker(children=[da, text_box], align="center", pad=0, sep=item_sep))
    vbox = VPacker(children=rows, align="left", pad=0, sep=4)
    anchored = AnchoredOffsetbox(loc=loc, child=vbox, pad=0, frameon=False,
                                  bbox_to_anchor=bbox_to_anchor, bbox_transform=ax.transAxes, borderpad=0)
    ax.add_artist(anchored)
    return anchored


# ╔══════════════════════════════════════════════════════════════════════════════╗
# ║                              Figura FULL                                     ║
# ╚══════════════════════════════════════════════════════════════════════════════╝

def make_full_figure(df, cfg, classes_ordered, get_color, centroid_pos=None):
    fig = plt.figure(figsize=(cfg.fig_w, cfg.fig_h))
    axes_bbox = (AXES_BBOX_LEGEND_OUT if (cfg.show_legend and cfg.legend_outside)
                 else AXES_BBOX_NO_LEGEND)
    ax = fig.add_axes(axes_bbox)

    highlight = cfg.highlight

    # classes cinza primeiro, destacadas por cima
    if highlight is not None:
        plot_order = ([c for c in classes_ordered if c not in highlight]
                      + [c for c in classes_ordered if c in highlight])
    else:
        plot_order = classes_ordered

    for cls in plot_order:
        sub = df[df[LABEL_COLUMN] == cls]
        col, alpha, zo = resolve_highlight(cls, get_color, highlight)
        ax.scatter(
            sub[cfg.x], sub[cfg.y],
            s=POINT_SIZE, facecolor=col, edgecolor=col, alpha=alpha,
            marker=MARKER, linewidth=EDGE_LW,
            rasterized=RASTERIZED, zorder=zo, label=cls,
        )

    xlim, ylim = compute_data_limits(df, cfg)
    ax.set_xlim(xlim)
    ax.set_ylim(ylim)

    if not SHOW_TICKS:
        ax.set_xticks([])
        ax.set_yticks([])

    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        spine = ax.spines[side]
        spine.set_linewidth(SPINE_LW)
        spine.set_color(SPINE_COLOR)
        spine.set_alpha(AXES_FRAME_ALPHA)

    ax.set_xlabel(cfg.xlabel, labelpad=4, fontsize=cfg.base_fontsize)
    ax.set_ylabel(cfg.ylabel, labelpad=4, fontsize=cfg.base_fontsize)

    if cfg.title:
        ax.set_title(cfg.title, fontsize=cfg.base_fontsize + 1,
                     fontweight=TITLE_FONTWEIGHT, pad=TITLE_PAD, loc=TITLE_LOC)

    if cfg.show_centroids and centroid_pos:
        draw_centroid_labels(ax, centroid_pos, get_color, highlight=highlight)

    if cfg.show_legend:
        legend_entries = []
        for cls in classes_ordered:
            n = int((df[LABEL_COLUMN] == cls).sum())
            col, _, _ = resolve_highlight(cls, get_color, highlight)
            label = f"{cls}  (n={n})" if LEGEND_SHOW_N else cls
            legend_entries.append({"label": label, "fill": col, "edge": col})
        if cfg.legend_outside:
            build_manual_legend(ax, [(LEGEND_TITLE, legend_entries)],
                                 font_size=cfg.legend_fontsize,
                                 loc="upper left", bbox_to_anchor=(1.02, 1.0))
        else:
            build_manual_legend(ax, [(LEGEND_TITLE, legend_entries)],
                                 font_size=cfg.legend_fontsize,
                                 loc="upper right", bbox_to_anchor=(0.98, 0.98))

    return fig, ax


# ╔══════════════════════════════════════════════════════════════════════════════╗
# ║                                    CLI                                       ║
# ╚══════════════════════════════════════════════════════════════════════════════╝

def parse_args():
    p = argparse.ArgumentParser(
        description="Scatter plot universal (estilo Nature) colorido por classe.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    p.add_argument("--csv", default=CSV_PATH, help="CSV de entrada")
    p.add_argument("--x", default=X_COLUMN, help="coluna do eixo X")
    p.add_argument("--y", default=Y_COLUMN, help="coluna do eixo Y")
    p.add_argument("--title", default=TITLE, help="título da figura")
    p.add_argument("--xlabel", default=None,
                   help="label do eixo X (default: derivado do nome da coluna)")
    p.add_argument("--ylabel", default=None,
                   help="label do eixo Y (default: derivado do nome da coluna)")

    p.add_argument("--label-column", default=LABEL_COLUMN,
                   help="coluna categórica usada para colorir/agrupar os pontos "
                        "(default: mapped_class; use gene_name para plots por gene)")
    p.add_argument("--legend-title", default=None,
                   help="título da legenda (default: 'Binder class', ou o nome "
                        "de --label-column quando este não for mapped_class)")
    p.add_argument("--outdir", default=str(OUTPUT_DIR), help="pasta de saída")
    p.add_argument("--prefix", default=PREFIX, help="prefixo dos arquivos de saída")
    p.add_argument("--dpi", type=int, default=DPI)
    p.add_argument("--fig-w", type=float, default=FIG_W)
    p.add_argument("--fig-h", type=float, default=FIG_H)
    p.add_argument("--no-pdf", action="store_true", help="não salvar PDF")
    p.add_argument("--no-png", action="store_true", help="não salvar PNG")
    p.add_argument("--transparent", action="store_true",
                   default=SAVE_PNG_TRANSPARENT, help="PNG com fundo transparente")

    p.add_argument("--highlight", nargs="*", default=HIGHLIGHT_CLASSES,
                   help="classes a destacar; as demais ficam cinza")
    p.add_argument("--centroids", action="store_true", default=SHOW_CENTROID_LABELS,
                   help="mostrar rótulos de centróide por classe")
    p.add_argument("--no-legend", action="store_true", help="omitir a legenda")
    p.add_argument("--legend-inside", action="store_true",
                   help="legenda dentro do eixo (default: fora, à direita)")
    p.add_argument("--legend-fontsize", type=float, default=LEGEND_FONTSIZE)
    p.add_argument("--base-fontsize", type=float, default=BASE_FONTSIZE)
    p.add_argument("--padding-frac", type=float, default=PADDING_FRAC)
    p.add_argument("--class-order", default=CLASS_ORDER,
                   choices=["x_desc", "x_asc", "alpha", "count_desc",
                            "count_asc", "palette", "gene_order", "family_order"],
                   help="ordem das classes na legenda e no z-order "
                        "('gene_order' = ordem canônica por gene, ver GENE_ORDER; "
                        "'family_order' = ordem canônica por família/classe agregada, ver FAMILY_ORDER)")
    p.add_argument("--show", action="store_true", help="abrir a figura na tela")
    return p.parse_args()


class Config:
    """Agrupa os parâmetros resolvidos (defaults do SETUP + overrides da CLI)."""

    def __init__(self, args):
        self.csv = args.csv
        self.x = args.x
        self.y = args.y
        self.title = args.title
        self.xlabel = args.xlabel if args.xlabel is not None else col_to_label(args.x)
        self.ylabel = args.ylabel if args.ylabel is not None else col_to_label(args.y)

        self.outdir = Path(args.outdir)
        self.prefix = args.prefix
        self.dpi = args.dpi
        self.fig_w = args.fig_w
        self.fig_h = args.fig_h
        self.save_pdf = SAVE_PDF and not args.no_pdf
        self.save_png = SAVE_PNG and not args.no_png
        self.transparent = args.transparent

        self.highlight = set(args.highlight) if args.highlight else None
        self.show_centroids = args.centroids
        self.show_legend = SHOW_LEGEND and not args.no_legend
        self.legend_outside = LEGEND_OUTSIDE and not args.legend_inside
        self.legend_fontsize = args.legend_fontsize
        self.base_fontsize = args.base_fontsize
        self.font_family = FONT_FAMILY
        self.padding_frac = args.padding_frac
        self.class_order = args.class_order
        self.show = args.show


def main():
    args = parse_args()
    global LABEL_COLUMN, LEGEND_TITLE
    LABEL_COLUMN = args.label_column
    LEGEND_TITLE = args.legend_title if args.legend_title is not None else (
        "MHC family" if LABEL_COLUMN == "mapped_class" else LABEL_COLUMN
    )

    cfg = Config(args)
    apply_rcparams(cfg)

    # ── Carrega e valida ─────────────────────────────────────────────────────
    df = pd.read_csv(cfg.csv)
    missing = [c for c in (cfg.x, cfg.y, LABEL_COLUMN) if c not in df.columns]
    if missing:
        raise SystemExit(
            f"ERRO: coluna(s) ausente(s) no CSV: {missing}\n"
            f"Colunas disponíveis: {list(df.columns)}"
        )

    df = df.dropna(subset=[cfg.x, cfg.y, LABEL_COLUMN]).copy()
    classes_ordered = order_classes(df, cfg)

    auto_palette = build_auto_palette(df[LABEL_COLUMN].unique().tolist())
    get_color = make_color_getter(auto_palette)

    print(f"n = {len(df)} pontos  |  {cfg.x} × {cfg.y}")
    print(f"Classes ({LABEL_COLUMN}): {len(classes_ordered)} categorias")
    for c in classes_ordered:
        n = int((df[LABEL_COLUMN] == c).sum())
        src = "manual" if c in COLOR_CLASS else "auto"
        print(f"  {get_color(c)}  {c:20s}  n={n:<6d} ({src})")
    if cfg.highlight:
        unknown = cfg.highlight - set(classes_ordered)
        if unknown:
            print(f"⚠  classes de --highlight ausentes no CSV: {sorted(unknown)}")
    if cfg.show_centroids and not HAS_ADJUSTTEXT:
        print("⚠  adjustText não instalado — labels podem sobrepor "
              "(pip install adjustText)")

    # ── Posições dos centróides (calculadas uma única vez) ───────────────────
    centroid_pos = None
    if cfg.show_centroids:
        axes_bbox = (AXES_BBOX_LEGEND_OUT if (cfg.show_legend and cfg.legend_outside)
                     else AXES_BBOX_NO_LEGEND)
        centroid_pos = compute_label_positions(df, cfg, axes_bbox)

    # ── Plot ─────────────────────────────────────────────────────────────────
    fig, _ax = make_full_figure(df, cfg, classes_ordered, get_color, centroid_pos)

    cfg.outdir.mkdir(parents=True, exist_ok=True)
    if cfg.save_pdf:
        path_pdf = cfg.outdir / f"{cfg.prefix}_full.pdf"
        fig.savefig(path_pdf, dpi=cfg.dpi, facecolor="white")
        print(f"Saved: {path_pdf}")
    if cfg.save_png:
        path_png = cfg.outdir / f"{cfg.prefix}_full.png"
        fig.savefig(path_png, dpi=cfg.dpi,
                    facecolor="none" if cfg.transparent else "white",
                    transparent=cfg.transparent)
        print(f"Saved: {path_png}  "
              f"({int(cfg.fig_w * cfg.dpi)}×{int(cfg.fig_h * cfg.dpi)} px)")

    if cfg.show:
        plt.show()
    plt.close(fig)


if __name__ == "__main__":
    main()
