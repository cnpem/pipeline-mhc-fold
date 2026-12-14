#!/usr/bin/env python3
"""
Gera o heatmap hierárquico (representatives-pairwise) reusando as funções
internas de MHCXGraph.scripts.create_heatmaps, mas corrigindo o bug conhecido
de sns.clustermap que quebra com muitas estruturas (mesmo com o
component_count_matrix.csv/distance_matrix.csv já salvos corretamente pelo
`MHCXGraph heatmap`): set_xticklabels()/set_yticklabels() sem set_xticks()/
set_yticks() explícito antes causa "FixedLocator locations != labels" quando o
matplotlib decide auto-espaçar os ticks (acontece a partir de ~40 labels).

Uso:
    python render_heatmap_fixed.py -i output-pairwise-representatives -n representatives_pairwise_heatmap_v2
"""
import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd
import seaborn as sns

from MHCXGraph.scripts.create_heatmaps import (
    build_component_matrix,
    build_ratio_matrix,
    calculate_linkage,
    create_distance_matrix,
)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--input-dir", "-i", required=True)
    p.add_argument("--name", "-n", default="heatmap")
    p.add_argument("--fig-size", type=float, default=None,
                   help="Tamanho da figura (quadrada); default escala com o número de estruturas.")
    args = p.parse_args()

    input_dir = Path(args.input_dir)
    component_matrix_path = input_dir / "component_count_matrix.csv"

    distance_dataframe = create_distance_matrix(component_matrix_path)
    distance_dataframe.to_csv(input_dir / "distance_matrix.csv")

    labels = distance_dataframe.index.tolist()
    n = len(labels)
    linkage_matrix = calculate_linkage(distance_dataframe)

    comp_df = pd.read_csv(component_matrix_path)
    comp_df_full = build_component_matrix(comp_df)
    ratio_df_full = build_ratio_matrix(comp_df)

    fig_size = args.fig_size or max(10, n * 0.32)

    cluster_grid = sns.clustermap(
        ratio_df_full,
        cmap="viridis",
        row_linkage=linkage_matrix,
        col_linkage=linkage_matrix,
        figsize=(fig_size, fig_size),
        # NOVO: dendrograma da esquerda (linhas) removido visualmente --
        # ratio mantido simetrico (0.15/0.15, igual ao original) porque
        # `heatmap_axis.set_aspect("equal")` mais abaixo depende dessa
        # proporcao pra alinhar o heatmap com o dendrograma de cima; reduzir
        # so o ratio da linha (tentativa anterior) desalinhava os dois,
        # deixando "pontas soltas" nas folhas do dendrograma de cima. O
        # dendrograma da esquerda so e escondido via set_visible(False) logo
        # abaixo, sem mudar nenhuma proporcao de layout (decisao do
        # usuario, 2026-09-09).
        dendrogram_ratio=0.15,
        # NOVO: colorbar mais estreita (0.05 -> 0.02 de largura da figura) e
        # fontes maiores (decisao do usuario, 2026-09-09).
        cbar_pos=(0.06, 0.8, 0.02, 0.18),  # NOVO: mais perto do heatmap (0.02 -> 0.10), aproveitando o espaco do dendrograma escondido (decisao do usuario, 2026-09-09)
        cbar_kws={"label": "Similarity index"},
    )
    cluster_grid.ax_row_dendrogram.set_visible(False)
    cluster_grid.cax.tick_params(labelsize=12)
    cluster_grid.cax.set_ylabel("Similarity index", fontsize=14)

    row_order = cluster_grid.dendrogram_row.reordered_ind
    ordered_labels = [labels[i] for i in row_order]

    component_ordered = comp_df_full.reindex(index=ordered_labels, columns=ordered_labels)

    heatmap_axis = cluster_grid.ax_heatmap
    # NOVO: fixa os ticks explicitamente antes de setar os labels -- sem isso,
    # sns.clustermap pode auto-reduzir o número de ticks (FixedLocator) e o
    # set_xticklabels() com N labels quebra (bug reportado em MHCXGraph
    # create_heatmaps.py, acontece a partir de ~40 estruturas).
    heatmap_axis.set_xticks([i + 0.5 for i in range(n)])
    heatmap_axis.set_yticks([i + 0.5 for i in range(n)])
    heatmap_axis.set_xticklabels(ordered_labels, fontsize=12, rotation=90)
    heatmap_axis.set_yticklabels(ordered_labels, fontsize=12, rotation=0)
    # NOVO: forca a matriz n x n a ser desenhada com celulas quadradas --
    # sem isso, o painel do heatmap fica retangular mesmo com figsize
    # quadrado, porque sns.clustermap reserva espaco assimetrico pros
    # dendrogramas (so em cima/esquerda) e pra colorbar (so a direita).
    heatmap_axis.set_aspect("equal")

    for row_index in range(n):
        for col_index in range(n):
            value = component_ordered.iloc[row_index, col_index]
            heatmap_axis.text(
                col_index + 0.5, row_index + 0.5, f"{int(value)}",
                horizontalalignment="center", verticalalignment="center",
                fontsize=8, color="black",
            )

    out_file = input_dir / args.name
    if not str(out_file).endswith((".png", ".pdf")):
        out_file = out_file.with_suffix(".png")
    cluster_grid.fig.savefig(out_file, dpi=300, bbox_inches="tight")
    plt.close(cluster_grid.fig)
    print(f"Heatmap salvo: {out_file}")


if __name__ == "__main__":
    main()
