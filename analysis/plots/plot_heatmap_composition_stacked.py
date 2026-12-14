#!/usr/bin/env python3
"""
Heatmap combinado: composicao de AA individual (20 residuos) empilhado
diretamente acima do heatmap por grupo de polaridade (5 grupos) -- mesmas
colunas (classe/gene), alinhadas entre os dois paineis, separadas so por um
espaco em branco (decisao do usuario, 2026-09-10). Le o mesmo arquivo
helix_statistics_*.txt de plot_heatmap.py/plot_heatmap_grouped_polarity.py,
reusando a logica dos dois (import direto, sem duplicar).

Uso:
    python plot_heatmap_composition_stacked.py \\
        --input current/helix_statistics_class.txt \\
        --output current/heatmap_aa_composition_stacked.png \\
        --title-top "Amino Acid Composition per Family" \\
        --title-bottom "Amino Acid Polarity Composition per Family"
"""

import sys
import argparse
from pathlib import Path

import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt

sys.path.insert(0, str(Path(__file__).parent / "legacy_dssp" / "plots"))
from plot_heatmap import (  # noqa: E402
    parse_txt, AA_ORDER, ORDERED_CLASSES, GENE_ORDER,
    GROUP_COLORS as AA_GROUP_COLORS, BASE_FONT_SIZE,
)
from plot_heatmap_grouped_polarity import (  # noqa: E402
    GROUP_ORDER, build_grouped_dataframe, GROUP_COLORS as POLARITY_GROUP_COLORS,
)


def order_classes(index):
    """Mesmo criterio de plot_heatmap.py/plot_heatmap_grouped_polarity.py:
    escolhe a lista canonica (classe ou gene) pela que mais bate."""
    class_matches = sum(1 for c in index if c in ORDERED_CLASSES)
    gene_matches = sum(1 for c in index if c in GENE_ORDER)
    canonical = GENE_ORDER if gene_matches > class_matches else ORDERED_CLASSES
    ordered = [c for c in canonical if c in index]
    ordered += [c for c in index if c not in ordered]
    return ordered


def _style_heatmap_axis(ax, group_colors, x_labels=True):
    for tick_label in ax.get_yticklabels():
        key = tick_label.get_text()
        if key in group_colors:
            tick_label.set_color(group_colors[key])
    plt.setp(ax.get_yticklabels(), rotation=0, fontsize=BASE_FONT_SIZE - 1)
    if x_labels:
        plt.setp(ax.get_xticklabels(), rotation=45, ha="right", fontsize=BASE_FONT_SIZE - 1)
    else:
        # NOVO: labels de classe removidos do painel de cima (decisao do
        # usuario, 2026-09-10) -- ja aparecem no painel de baixo, os dois
        # compartilham as mesmas colunas.
        ax.tick_params(axis="x", labelbottom=False, bottom=False)
    cbar = ax.collections[0].colorbar
    cbar.ax.tick_params(labelsize=BASE_FONT_SIZE - 1)
    cbar.set_label(cbar.ax.get_ylabel(), fontsize=BASE_FONT_SIZE)


def plot_stacked(data, title_top, title_bottom, output_path):
    aa_df = pd.DataFrame.from_dict(data, orient="index")[AA_ORDER]
    group_df = build_grouped_dataframe(data)

    ordered = order_classes(aa_df.index)
    aa_df = aa_df.loc[ordered].T
    group_df = group_df.loc[ordered].T

    n_cols = aa_df.shape[1]
    fig_width = max(6, 0.25 * n_cols + 3)  # NOVO: 0.45 -> 0.35 -> 0.25, mais estreito ainda (decisao do usuario, 2026-09-10)

    # NOVO: altura do painel de AA individual reduzida (nao mais 14in fixos
    # como em plot_heatmap.py) pra caber empilhado com o painel de grupo
    # logo abaixo, so separados por espaco em branco -- decisao do usuario,
    # 2026-09-10. height_ratios nao e proporcional 1:1 ao numero de linhas
    # (20 vs 5): o painel de baixo ganha mais altura relativa por linha pra
    # ficar legivel mesmo compacto.
    fig = plt.figure(figsize=(fig_width, 14))  # NOVO: 11 -> 14, mais alto (decisao do usuario, 2026-09-10)
    gs = fig.add_gridspec(
        nrows=2, ncols=1,
        height_ratios=[len(AA_ORDER), len(GROUP_ORDER) * 1.6],
        hspace=0.15,
    )
    ax_top = fig.add_subplot(gs[0])
    ax_bottom = fig.add_subplot(gs[1])

    sns.heatmap(
        aa_df, cmap="viridis", linewidths=0.5, linecolor="white",
        cbar_kws={"label": "Composition (%)", "fraction": 0.04, "aspect": 40},
        ax=ax_top,
    )
    # NOVO: titulos removidos dos dois paineis (decisao do usuario, 2026-09-10)
    _style_heatmap_axis(ax_top, AA_GROUP_COLORS, x_labels=False)

    sns.heatmap(
        group_df, cmap="viridis", linewidths=0.5, linecolor="white",
        cbar_kws={"label": "Composition (%)", "fraction": 0.04, "aspect": 40},
        ax=ax_bottom,
    )
    _style_heatmap_axis(ax_bottom, POLARITY_GROUP_COLORS, x_labels=True)

    fig.savefig(output_path, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved: {output_path}")


def main():
    parser = argparse.ArgumentParser(
        description="Stacked heatmap: individual AA composition above polarity-group composition."
    )
    parser.add_argument("--input", required=True,
        help="Path to helix_statistics_*.txt file (output of get_helix_aminoacids_v2.py).")
    parser.add_argument("--output", required=True,
        help="Path for the output PNG file.")
    parser.add_argument("--title-top", default="Amino Acid Composition per Family")
    parser.add_argument("--title-bottom", default="Amino Acid Polarity Composition per Family")
    args = parser.parse_args()

    data = parse_txt(args.input)
    if not data:
        raise ValueError(f"No groups found in {args.input}. Check file format.")

    plot_stacked(data, args.title_top, args.title_bottom, args.output)


if __name__ == "__main__":
    main()
