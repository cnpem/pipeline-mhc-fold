#!/usr/bin/env python3
"""
Violin plots de volume, área e profundidade média da cavidade do groove
(mhc_only), por classe (mapped_class) e por gene (gene_name).

Reaproveita o CSV já gerado por mhc_groove_cavity_characterization.py
(output/mhc_groove_cavity_cavity_measurements.csv), que já traz volume_A3,
area_A2, avg_depth_A, mapped_class e gene_name por pdb_id. Esse CSV já foi
gerado com os --exclude_ids/--exclude_class de outliers aplicados (ver
CLAUDE.md, regra global 2026-09-02: só 9C96,9LLU) e classes (CD SC,CD chimera)
— mas os filtros abaixo são mantidos por segurança/documentação (viram no-op
se o CSV já estiver limpo).

Estilo de violino (Nature-style) e paleta de classe idênticos a
analysis/helices/legacy_dssp/plots/violin.py, para consistência visual entre as
análises de hélice e de cavidade.

Uso:
    python plot_cavity_violins.py \\
        --input output/mhc_groove_cavity_cavity_measurements.csv \\
        --output_dir output/violins
"""

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.cm as cm
import matplotlib.colors as mcolors

# ── Exclusões padrão (ver CLAUDE.md, regra global 2026-09-02) — no-op se o CSV de entrada já estiver limpo ──
DEFAULT_EXCLUDE_IDS = "9C96,9LLU"
DEFAULT_EXCLUDE_CLASS = "CD SC,CD chimera"

BASE_FONT_SIZE = 14  # NOVO: aumentado de 9 -> 12 -> 14 (decisao do usuario, 2026-09-09)


def apply_nature_style(base_font_size=BASE_FONT_SIZE):
    plt.rcParams.update({
        "figure.dpi": 120,
        "savefig.dpi": 300,
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"],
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
        "svg.fonttype": "none",
        "figure.facecolor": "white",
        "axes.facecolor": "white",
    })


SUPTITLE_FONTSIZE = BASE_FONT_SIZE + 4
AXIS_LABEL_FONTSIZE = BASE_FONT_SIZE + 1

# NOVO: ordem/paleta canônicas de plot_scatter_universal.py (ver CLAUDE.md,
# "Convenções de código" -> "Convenção visual única para todo plot..."),
# não mais a ordem antiga de analysis/helices/legacy_dssp/plots/violin.py.
# CLASS_ORDER_CANONICAL é "top-down" (mais para menos relevante); o violino
# horizontal desenha da base (posição 0) pro topo, então ORDERED_CLASSES é a
# lista invertida.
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
ORDERED_CLASSES = list(reversed(CLASS_ORDER_CANONICAL))

GENE_ORDER_CANONICAL = [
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


def order_genes_canonical(genes) -> list:
    """Ordem canônica top-down (HLA primeiro, 'unknown' sempre por último)."""
    present = set(genes)
    has_unknown = "unknown" in present
    present.discard("unknown")
    ordered = [g for g in GENE_ORDER_CANONICAL if g in present]
    ordered += sorted(present - set(ordered))
    if has_unknown:
        ordered.append("unknown")
    return ordered


CLASS_COLORS = {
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


# NOVO: preenchimento sólido (hex direto) + contorno/mediana/quartis pretos,
# igual ao PNG de referência de analysis/helices/legacy_dssp/plots/output/ (conferido
# pixel a pixel: fill = hex exato de CLASS_COLORS, edge = preto). O esquema
# pastel via derive_fill_edge (função acima) NÃO bate com esse PNG de
# referência, apesar do código atual de helices/legacy_dssp/plots/violin.py usar
# derive_fill_edge -- ou seja, esse script mudou depois de gerar o PNG de
# referência, ou o PNG veio de uma versão anterior (ver CLAUDE.md).
EDGE_COLOR_VIOLIN = "black"
CLASS_FILL_EDGE = {name: (hexcode, EDGE_COLOR_VIOLIN) for name, hexcode in CLASS_COLORS.items()}

# NOVO: mesmo fallback de plot_scatter_universal.py::FALLBACK_COLOR
FALLBACK_COLOR = "#888888"
FALLBACK_FILL_EDGE = (FALLBACK_COLOR, EDGE_COLOR_VIOLIN)

GENE_UNKNOWN_HEX = "#C0C0B8"


def build_gene_fill_edge(genes_ordered: list) -> dict:
    """
    Gera fill sólido (hex direto, edge preto) para uma lista de genes
    ordenada. 'unknown' sempre recebe cinza.
    """
    genes = [g for g in genes_ordered if g != "unknown"]
    n = max(len(genes), 1)
    cmap_name = "tab20" if n <= 20 else "gist_ncar"
    cmap = plt.get_cmap(cmap_name, n)
    palette = {}
    for i, g in enumerate(genes):
        hexcode = mcolors.to_hex(cmap(i))
        palette[g] = (hexcode, EDGE_COLOR_VIOLIN)
    palette["unknown"] = (GENE_UNKNOWN_HEX, EDGE_COLOR_VIOLIN)
    return palette


def draw_violin(ax, values, position, face_color, edge_color):
    """Draw one full violin (horizontal) at given y-position."""
    values = np.asarray(values, dtype=float)
    values = values[~np.isnan(values)]
    if len(values) == 0:
        return False
    try:
        parts = ax.violinplot(values, positions=[position], vert=False,
                               widths=0.8, showmedians=True, showextrema=True)
    except Exception as e:
        print(f"  Warning: could not draw violin at position {position}: {e}")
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


def plot_violin_by_group(df, column, title, output_dir, *, group_col,
                          group_order, fill_edge_palette, ylabel, label=None):
    # NOVO: 'title' segue usado so pro nome do arquivo (distingue by Family/
    # by Gene, precisa ficar); 'label' (eixo X + titulo em negrito acima do
    # plot) agora e so o nome da metrica, sem "by Family"/"by Gene" repetido
    # -- decisao do usuario, 2026-09-09 (o eixo Y ja mostra Family/Gene).
    if label is None:
        label = title
    present = [g for g in group_order if g in df[group_col].unique()]
    if not present:
        print(f"Sem dados para nenhum grupo de '{group_col}'. Pulando '{title}'.")
        return

    vals = df[column].dropna()
    if vals.empty:
        print(f"Coluna '{column}' sem dados numéricos válidos.")
        return
    vmin, vmax = vals.min(), vals.max()
    pad = (vmax - vmin) * 0.05
    xlim = (vmin - pad, vmax + pad)

    # NOVO: piso de altura levantado de 4.5 para 5.36 (== altura do violin de
    # helice em helices/current/violins/, 13 classes: 0.32*13+1.2) para que
    # o "by Family" (12 classes, falta ULBP sem dado de cavidade) saia com a
    # mesma altura dos violin plots de helice em vez de mais achatado --
    # decisao do usuario, 2026-09-09.
    fig_height = max(5.36, 0.32 * len(present) + 1.2)
    fig, ax = plt.subplots(figsize=(5.5, fig_height))  # NOVO: largura reduzida de 7 (decisao do usuario, 2026-09-09)

    for i, grp in enumerate(present):
        grp_vals = df.loc[df[group_col] == grp, column].values
        fill, edge = fill_edge_palette.get(grp, FALLBACK_FILL_EDGE)
        draw_violin(ax, grp_vals, position=i, face_color=fill, edge_color=edge)

    ax.set_ylim(-0.6, len(present) - 1 + 0.6)
    ax.set_yticks(range(len(present)))
    ax.set_yticklabels(present, fontsize=BASE_FONT_SIZE - 1)
    ax.set_ylabel(ylabel, fontsize=AXIS_LABEL_FONTSIZE)
    ax.set_xlabel(label, fontsize=AXIS_LABEL_FONTSIZE)
    ax.set_xlim(xlim)
    style_axis_common(ax)

    fig.suptitle(label, fontsize=SUPTITLE_FONTSIZE, fontweight="bold", y=1.02)

    plt.tight_layout()

    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    safe_name = title.replace(" ", "_").replace("/", "-").replace("(", "").replace(")", "")
    out_path = output_dir / f"violin_{safe_name}.png"
    plt.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close()
    print(f"Salvo: {out_path}")


# ── Métricas a plotar ────────────────────────────────────────────────────────
METRICS = [
    ("volume_A3", "Cavity Volume (Å³)"),
    ("area_A2", "Cavity Area (Å²)"),
    ("avg_depth_A", "Cavity Mean Depth (Å)"),
]


def parse_args():
    parser = argparse.ArgumentParser(
        description="Violin plots de volume/área/profundidade da cavidade do groove (mhc_only), por classe e por gene.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("--input", "-i",
        default="output/mhc_groove_cavity_cavity_measurements.csv",
        help="CSV de medições de cavidade (saída de mhc_groove_cavity_characterization.py).")
    parser.add_argument("--output_dir", "-o", default="output/violins",
        help="Diretório onde salvar os PNGs.")
    parser.add_argument("--exclude_ids", default=DEFAULT_EXCLUDE_IDS,
        help="Comma-separated pdb_ids a excluir (default: lista de outliers de hélice confirmados; passe '' para não excluir).")
    parser.add_argument("--exclude_class", default=DEFAULT_EXCLUDE_CLASS,
        help="Comma-separated mapped_class a excluir (default: 'CD SC,CD chimera'; passe '' para não excluir).")
    return parser.parse_args()


def main():
    args = parse_args()
    apply_nature_style()

    input_path = Path(args.input)
    if not input_path.is_file():
        print(f"Erro: arquivo não encontrado: {input_path}", file=sys.stderr)
        sys.exit(1)

    df = pd.read_csv(input_path)

    n_before = len(df)
    if args.exclude_ids:
        ids_to_drop = {i.strip().upper() for i in args.exclude_ids.split(",") if i.strip()}
        mask = df["pdb_id"].astype(str).str.upper().isin(ids_to_drop)
        if mask.any():
            print(f"Excluindo {mask.sum()} linha(s) por --exclude_ids: {sorted(ids_to_drop & set(df.loc[mask, 'pdb_id'].str.upper()))}")
        df = df[~mask]

    if args.exclude_class:
        classes_to_drop = {c.strip() for c in args.exclude_class.split(",") if c.strip()}
        mask = df["mapped_class"].isin(classes_to_drop)
        if mask.any():
            print(f"Excluindo {mask.sum()} linha(s) por --exclude_class: {sorted(classes_to_drop)}")
        df = df[~mask]

    if n_before != len(df):
        print(f"Linhas antes da exclusão: {n_before} -> depois: {len(df)}")

    if "gene_name" not in df.columns:
        df["gene_name"] = "unknown"
    else:
        df["gene_name"] = df["gene_name"].fillna("unknown")

    for col, _ in METRICS:
        df[col] = pd.to_numeric(df[col], errors="coerce")

    # NOVO: ordem canônica (ver CLAUDE.md) em vez de frequência; a paleta é
    # atribuída na ordem "top-down" (HLA primeiro), a posição no violino é a
    # lista invertida (base do gráfico = menos relevante).
    genes_topdown = order_genes_canonical(df["gene_name"].dropna().unique())
    gene_fill_edge = build_gene_fill_edge(genes_topdown)
    genes_ordered = list(reversed(genes_topdown))

    for col, label in METRICS:
        plot_violin_by_group(
            df, col, f"{label} by Family", args.output_dir,
            group_col="mapped_class", group_order=ORDERED_CLASSES,
            fill_edge_palette=CLASS_FILL_EDGE, ylabel="Family/Group", label=label,
        )
        plot_violin_by_group(
            df, col, f"{label} by Gene", args.output_dir,
            group_col="gene_name", group_order=genes_ordered,
            fill_edge_palette=gene_fill_edge, ylabel="Protein", label=label,
        )


if __name__ == "__main__":
    main()
