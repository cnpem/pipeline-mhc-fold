#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
plot_apo_bound_tm_vs_rmsd.py — qualidade do alinhamento apo-vs-bound

Scatter de tm_score_avg (y) vs rmsd (x), 1 ponto por estrutura apo (sem
binder/ligante), usando os pares ja calculados em
apo_bound_cavity_comparison_summary.csv (TMalign apo_groove vs bound_groove,
mesmo gene, candidato escolhido por menor RMSD sem gap/fragmentacao no
ligante). Colorido por mapped_class, mesma convencao visual do projeto (ver
CLAUDE.md) -- copia literal de plot_sc_vs_class_lowest_rmsd.py
(analysis/representatives/), so troca a fonte dos dados.

Uso:
    python3 plot_apo_bound_tm_vs_rmsd.py \\
        --summary apo_bound_cavity_comparison_summary.csv \\
        --output-prefix output/apo_bound_tm_vs_rmsd
"""

from __future__ import annotations

import argparse
import sys
import warnings
from pathlib import Path

import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.offsetbox import AnchoredOffsetbox, DrawingArea, HPacker, TextArea, VPacker

warnings.filterwarnings("ignore")


# ╔══════════════════════════════════════════════════════════════════════════════╗
# ║   Convenção visual única do projeto (ver CLAUDE.md) -- copiada literal de    ║
# ║   plot_sc_vs_class_lowest_rmsd.py                                             ║
# ╚══════════════════════════════════════════════════════════════════════════════╝

BASE_FONTSIZE = 14
FIG_W = 7
FIG_H = 5.42
AXES_BBOX_LEGEND_OUT = (0.07, 0.13, 0.64, 0.82)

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

CLASS_ORDER_CANONICAL = [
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


def order_classes_canonical(classes) -> list:
    present = set(classes)
    ordered = [c for c in CLASS_ORDER_CANONICAL if c in present]
    ordered += sorted(present - set(ordered))
    return ordered


def apply_rcparams():
    plt.rcParams.update({
        "figure.dpi": 120,
        "savefig.dpi": 300,
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"],
        "font.size": BASE_FONTSIZE,
        "axes.titlesize": BASE_FONTSIZE + 1,
        "axes.titleweight": "bold",
        "axes.labelsize": BASE_FONTSIZE,
        "xtick.labelsize": BASE_FONTSIZE - 1,
        "ytick.labelsize": BASE_FONTSIZE - 1,
        "legend.fontsize": BASE_FONTSIZE - 1,
        "legend.frameon": False,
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
        "svg.fonttype": "none",
        "figure.facecolor": "white",
        "axes.facecolor": "white",
    })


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
# ║                                    CLI                                       ║
# ╚══════════════════════════════════════════════════════════════════════════════╝

def parse_args():
    p = argparse.ArgumentParser(
        description="Apo (sem binder/ligante) vs melhor match bound (mesmo gene, menor RMSD): "
                     "tm_score_avg vs rmsd do alinhamento TMalign usado na comparacao de cavidade.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    p.add_argument("--summary", default="apo_bound_cavity_comparison_summary.csv",
        help="CSV gerado por apo_bound_cavity_comparison.py.")
    p.add_argument("--output-prefix", "-o", default="output/apo_bound_tm_vs_rmsd",
        help="Prefixo dos arquivos de saida.")
    return p.parse_args()


def main():
    args = parse_args()
    apply_rcparams()

    if not Path(args.summary).is_file():
        print(f"Erro: arquivo nao encontrado: {args.summary}", file=sys.stderr)
        sys.exit(1)

    output_dir = Path(args.output_prefix).parent
    if str(output_dir) not in ("", "."):
        output_dir.mkdir(parents=True, exist_ok=True)

    df = pd.read_csv(args.summary)
    df = df[df["status"] == "ok"].copy()
    df["tm_score_avg"] = df["tm_score_avg"].astype(float)
    df["rmsd"] = df["rmsd"].astype(float)

    print(f"{len(df)} pares apo-vs-bound carregados de {args.summary}")
    print(df[["apo_id", "bound_id", "gene_name", "mapped_class", "tm_score_avg", "rmsd"]].to_string(index=False))

    classes_ordered = order_classes_canonical(df["mapped_class"].unique())

    fig = plt.figure(figsize=(FIG_W, FIG_H))
    ax = fig.add_axes(AXES_BBOX_LEGEND_OUT)

    for cls in classes_ordered:
        color = COLOR_CLASS.get(cls, FALLBACK_COLOR)
        sub = df[df["mapped_class"] == cls]
        ax.scatter(sub["rmsd"], sub["tm_score_avg"], s=32, facecolor=color, edgecolor=color,
                   alpha=1.0, marker="o", linewidth=1.0, zorder=3)

    ax.set_xlabel("RMSD to best-matching bound structure (Å)")
    ax.set_ylabel("TM-score to best-matching bound structure")
    ax.set_title("Apo vs lowest-RMSD bound match (same protein)", pad=10, loc="left")

    legend_entries = [
        {
            "label": cls,
            "fill": COLOR_CLASS.get(cls, FALLBACK_COLOR),
            "edge": COLOR_CLASS.get(cls, FALLBACK_COLOR),
        }
        for cls in classes_ordered
    ]
    build_manual_legend(ax, [("MHC Family/Group", legend_entries)],
                         loc="upper left", bbox_to_anchor=(1.02, 1.0))

    png_path = f"{args.output_prefix}.png"
    pdf_path = f"{args.output_prefix}.pdf"
    fig.savefig(png_path)
    fig.savefig(pdf_path)
    print(f"\nSalvo: {png_path}")
    print(f"Salvo: {pdf_path}")


if __name__ == "__main__":
    main()
