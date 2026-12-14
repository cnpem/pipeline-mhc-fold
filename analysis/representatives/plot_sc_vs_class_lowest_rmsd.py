#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
plot_sc_vs_class_lowest_rmsd.py — SC constructs vs their respective MHC class

Para cada estrutura PDB cujo mapped_class é uma variante "single-chain" (SC) —
HLA Class Ia SC, MR1 SC, CD SC — acha, dentro do CSV pairwise de TMalign
(--tmalign, tm_score_avg/rmsd para TODOS os pares de estruturas do dataset
mhc_only, PDB + AFDB), a comparação com o MENOR RMSD contra uma estrutura da
sua classe base respectiva (HLA Class Ia, MR1, CD1). Plota um scatter de
tm_score (y) vs rmsd (x), um ponto por estrutura SC, colorido pelo seu próprio
mapped_class (a variante SC). Mesma lógica de uma análise anterior que fazia
isso para "estrutura AFDB vs menor RMSD contra PDB da mesma mapped_class" —
aqui adaptada para "estrutura SC vs menor RMSD contra a classe base".

O CSV de TMalign é upper-triangular (cada par aparece uma única vez, como
file1 OU como file2, nunca as duas) — o script busca nas duas direções.

Uso:
    python plot_sc_vs_class_lowest_rmsd.py \\
        --tmalign "tmalign_result_db_mhc_only_afdb_reviewed_new 1.csv" \\
        --annotations-pdb  /path/step9_annotations.csv \\
        [--annotations-afdb /path/afdb_mhc_annotations_reviewed.csv] \\
        [--output-prefix output/sc_vs_class]
"""

from __future__ import annotations

import argparse
import re
import sys
import warnings
from pathlib import Path

import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.offsetbox import AnchoredOffsetbox, DrawingArea, HPacker, TextArea, VPacker

warnings.filterwarnings("ignore")


# ╔══════════════════════════════════════════════════════════════════════════════╗
# ║   Convenção visual do projeto (ver CLAUDE.md, "Convenção visual única")      ║
# ╚══════════════════════════════════════════════════════════════════════════════╝

BASE_FONTSIZE = 14  # NOVO: aumentado de 9 (decisao do usuario, 2026-09-09, consistente com os violin plots)
FIG_W = 7
FIG_H = 5.42  # NOVO: reduzido de 6.25 pra bater a altura dos violin plots (decisao do usuario, 2026-09-09)
AXES_BBOX_LEGEND_OUT = (0.07, 0.13, 0.64, 0.82)

# Mesmos hex de plot_scatter_universal.py::COLOR_CLASS.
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

# Ordem canônica de família (ver CLAUDE.md).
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


# NOVO: SC -> classe base respectiva (só as 3 com sufixo "SC" -- CD chimera
# fica de fora, decisão explícita do usuário).
SC_TO_BASE_CLASS = {
    "HLA Class Ia SC": "HLA Class Ia",
    "MR1 SC":          "MR1",
    "CD SC":           "CD1",
}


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
# ║                          Identificação de estrutura                          ║
# ╚══════════════════════════════════════════════════════════════════════════════╝

AFDB_PATTERN = re.compile(r"AF[-_]([A-Z0-9]+)[-_]")


def identify(filename: str) -> tuple[str, str]:
    """('pdb', '13BR') ou ('afdb', 'P01889'), mesma convenção de
    helices/legacy_dssp/plots/violin.py::extract_key."""
    upper = filename.upper()
    m = AFDB_PATTERN.search(upper)
    if m:
        return "afdb", m.group(1)
    stem = re.match(r"^([^_]+)", filename)
    return "pdb", (stem.group(1).upper() if stem else filename.upper())


# ╔══════════════════════════════════════════════════════════════════════════════╗
# ║                                    CLI                                       ║
# ╚══════════════════════════════════════════════════════════════════════════════╝

def parse_args():
    p = argparse.ArgumentParser(
        description="SC (single-chain) constructs vs lowest-RMSD match within their own base MHC class.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    p.add_argument("--tmalign", default="tmalign_result_db_mhc_only_afdb_reviewed_new 1.csv",
        help="CSV pairwise de TMalign (colunas: file1, file2, tm_score_avg, rmsd, status).")
    p.add_argument("--annotations-pdb", "-a",
        default="/home/rocio.maidana/Documents/pMHCfold/version6/pdb_data/filter/step9/pdb/step9_annotations.csv",
        help="step9_annotations.csv (PDB) -- colunas pdb_id, mapped_class.")
    p.add_argument("--annotations-afdb", default=None,
        help="Anotação AFDB opcional (colunas uniprot_id, mapped_class) -- se fornecida, "
             "estruturas AFDB também entram como candidatas de match dentro da classe base.")
    p.add_argument("--output-prefix", "-o", default="output/sc_vs_class",
        help="Prefixo dos arquivos de saída.")
    return p.parse_args()


# ╔══════════════════════════════════════════════════════════════════════════════╗
# ║                                    Main                                      ║
# ╚══════════════════════════════════════════════════════════════════════════════╝

def main():
    args = parse_args()
    apply_rcparams()

    for label, path in [("--tmalign", args.tmalign), ("--annotations-pdb", args.annotations_pdb)]:
        if not Path(path).is_file():
            print(f"Erro: arquivo não encontrado para {label}: {path}", file=sys.stderr)
            sys.exit(1)

    output_dir = Path(args.output_prefix).parent
    if str(output_dir) not in ("", "."):
        output_dir.mkdir(parents=True, exist_ok=True)

    print(f"Carregando pares TMalign: {args.tmalign}")
    tm = pd.read_csv(args.tmalign)
    tm = tm[tm["status"] == "ok"].copy()

    print(f"Carregando anotações PDB: {args.annotations_pdb}")
    ann_pdb = pd.read_csv(args.annotations_pdb)
    ann_pdb["pdb_id"] = ann_pdb["pdb_id"].str.upper()
    class_lookup = {("pdb", pid): cls for pid, cls in zip(ann_pdb["pdb_id"], ann_pdb["mapped_class"])}

    if args.annotations_afdb and Path(args.annotations_afdb).is_file():
        print(f"Carregando anotações AFDB: {args.annotations_afdb}")
        ann_afdb = pd.read_csv(args.annotations_afdb)
        id_col = "uniprot_id" if "uniprot_id" in ann_afdb.columns else ann_afdb.columns[0]
        ann_afdb[id_col] = ann_afdb[id_col].str.upper()
        class_lookup.update({
            ("afdb", uid): cls for uid, cls in zip(ann_afdb[id_col], ann_afdb["mapped_class"])
        })
    else:
        print("Nenhuma anotação AFDB fornecida -- candidatas de match ficam restritas ao PDB.")

    # NOVO: identifica tipo/id de file1 e file2, mapeia mapped_class.
    id1 = tm["file1"].apply(identify)
    id2 = tm["file2"].apply(identify)
    tm["type1"], tm["id1"] = zip(*id1)
    tm["type2"], tm["id2"] = zip(*id2)
    tm["class1"] = list(zip(tm["type1"], tm["id1"]))
    tm["class1"] = tm["class1"].map(class_lookup)
    tm["class2"] = list(zip(tm["type2"], tm["id2"]))
    tm["class2"] = tm["class2"].map(class_lookup)

    # NOVO: matriz é upper-triangular (cada par só aparece uma vez) -- monta a
    # versão "longa" simétrica (cada estrutura vista como "self", buscando nas
    # duas direções) antes de filtrar por SC -> classe base.
    a = tm.rename(columns={
        "id1": "id_self", "class1": "class_self",
        "id2": "id_other", "class2": "class_other",
    })[["id_self", "class_self", "id_other", "class_other", "tm_score_avg", "rmsd"]]
    b = tm.rename(columns={
        "id2": "id_self", "class2": "class_self",
        "id1": "id_other", "class1": "class_other",
    })[["id_self", "class_self", "id_other", "class_other", "tm_score_avg", "rmsd"]]
    long_df = pd.concat([a, b], ignore_index=True)

    sc_classes = list(SC_TO_BASE_CLASS.keys())
    rows = []
    for sc_class, base_class in SC_TO_BASE_CLASS.items():
        candidates = long_df[
            (long_df["class_self"] == sc_class) & (long_df["class_other"] == base_class)
        ]
        if candidates.empty:
            print(f"Aviso: nenhum par {sc_class} vs {base_class} encontrado no CSV de TMalign.")
            continue
        best = candidates.loc[candidates.groupby("id_self")["rmsd"].idxmin()]
        rows.append(best)
        n_structs = best["id_self"].nunique()
        n_total = ann_pdb[ann_pdb["mapped_class"] == sc_class]["pdb_id"].nunique()
        print(f"{sc_class}: {n_structs}/{n_total} estruturas com match encontrado contra {base_class}")

    if not rows:
        print("Erro: nenhuma correspondência SC -> classe base encontrada. Abortando.", file=sys.stderr)
        sys.exit(1)

    result = pd.concat(rows, ignore_index=True)
    result = result.rename(columns={
        "id_self": "pdb_id", "class_self": "mapped_class",
        "id_other": "best_match_id", "class_other": "best_match_class",
        "tm_score_avg": "tm_score", "rmsd": "rmsd",
    }).sort_values(["mapped_class", "rmsd"])

    csv_path = f"{args.output_prefix}_measurements.csv"
    result.to_csv(csv_path, index=False)
    print(f"\nMedições salvas: {csv_path}")
    print(f"\n{result.to_string(index=False)}")

    # ── Scatter: tm_score (y) vs rmsd (x), 1 ponto por estrutura SC ──────────
    classes_ordered = order_classes_canonical(result["mapped_class"].unique())

    fig = plt.figure(figsize=(FIG_W, FIG_H))
    ax = fig.add_axes(AXES_BBOX_LEGEND_OUT)

    for cls in classes_ordered:
        color = COLOR_CLASS.get(cls, FALLBACK_COLOR)
        sub = result[result["mapped_class"] == cls]
        ax.scatter(sub["rmsd"], sub["tm_score"], s=32, facecolor=color, edgecolor=color,
                   alpha=1.0, marker="o", linewidth=1.0, zorder=3)

    ax.set_xlabel("RMSD to best-matching structure in base family (Å)")
    ax.set_ylabel("TM-score to best-matching structure in base family")
    ax.set_title("SC constructs vs lowest-RMSD match in base family", pad=10, loc="left")

    legend_entries = [
        {
            "label": cls,  # NOVO: removido "(n=...)" da legenda (decisao do usuario, 2026-09-09)
            "fill": COLOR_CLASS.get(cls, FALLBACK_COLOR),
            "edge": COLOR_CLASS.get(cls, FALLBACK_COLOR),
        }
        for cls in classes_ordered
    ]
    build_manual_legend(ax, [("MHC Family/Group", legend_entries)],
                         font_size=8, loc="upper left", bbox_to_anchor=(1.02, 1.0))

    out = f"{args.output_prefix}_scatter"
    fig.savefig(f"{out}.png", dpi=300)
    fig.savefig(f"{out}.pdf")
    plt.close(fig)
    print(f"\nFigura salva: {out}.png / .pdf")


if __name__ == "__main__":
    main()
