#!/usr/bin/env python3
"""Barras horizontais da distribuicao de alelos HLA a 4 digitos (so
estruturas resolvidas sem empate e sem redundancia), top N por gene."""

import csv
from collections import Counter, defaultdict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BASE_FONT_SIZE = 14
BAR_COLOR = "#2a78d6"
TOP_N = 12

plt.rcParams.update({
    "font.size": BASE_FONT_SIZE,
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"],
    "axes.facecolor": "white",
    "figure.facecolor": "white",
    "axes.spines.top": False,
    "axes.spines.right": False,
})

with open("output/hla_allele_distribution_4digit_final.csv", newline="") as fh:
    rows = list(csv.DictReader(fh))

by_gene = defaultdict(Counter)
n_total_by_gene = Counter()
for r in rows:
    if r["is_redundant_excluded"] == "yes":
        continue
    n_total_by_gene[r["gene_name"]] += 1
    allele = r["allele_4digit_or_tie"]
    if allele and "|" not in allele and r["confidence"] in (
        "stated_in_title", "sequence_exact_unique", "sequence_closest_unique", "sequence_unique",
        "rcsb_metadata_resolved",
    ):
        by_gene[r["gene_name"]][allele] += 1

panel_genes = [g for g in ["HLA-A", "HLA-B", "HLA-C"] if g in by_gene]

fig, axes = plt.subplots(1, len(panel_genes), figsize=(5.6 * len(panel_genes), 7.2))

for ax, gene in zip(axes, panel_genes):
    counts = by_gene[gene].most_common(TOP_N)
    labels = [a for a, _ in counts]
    values = [c for _, c in counts]
    n_resolved = sum(by_gene[gene].values())
    n_total = n_total_by_gene[gene]
    y = range(len(labels))
    ax.barh(y, values, color=BAR_COLOR, height=0.68)
    ax.set_yticks(list(y))
    ax.set_yticklabels(labels)
    ax.invert_yaxis()
    ax.set_xlabel("Número de estruturas")
    ax.set_title(f"{gene}\n(top {len(labels)} de {n_resolved} resolvidas / {n_total} total)",
                  pad=10, loc="left", fontsize=BASE_FONT_SIZE)
    for yi, v in zip(y, values):
        ax.text(v + max(values) * 0.02, yi, f"{v}", va="center", ha="left",
                 fontsize=BASE_FONT_SIZE - 3, color="#333333")
    ax.set_xlim(0, max(values) * 1.18)
    ax.tick_params(axis="y", length=0)

fig.suptitle("Distribuição de alelos HLA a 4 dígitos (subtipo) — só estruturas resolvidas sem empate, sem redundantes",
              fontsize=BASE_FONT_SIZE + 1, y=1.04, x=0.02, ha="left")
fig.text(0.02, -0.03,
          "Resolução a 4 dígitos só é confiável quando o título do PDB declara o subtipo, ou quando o match de\n"
          "sequência não empata com múltiplos subtipos idênticos na região cristalizada (alfa1-alfa2). Para alelos\n"
          "comuns (A*02, A*24, A*03...) a maioria das estruturas SEM subtipo no título fica com empate grande\n"
          "(>5 subtipos idênticos nos resíduos 1-180) e não entra neste gráfico — ver coluna 'confidence' no CSV.",
          fontsize=BASE_FONT_SIZE - 4, color="#555555")

fig.tight_layout(rect=[0, 0.07, 1, 0.94])
fig.savefig("output/hla_allele_distribution_4digit.png", dpi=200, bbox_inches="tight")
fig.savefig("output/hla_allele_distribution_4digit.pdf", bbox_inches="tight")
print("Salvo: output/hla_allele_distribution_4digit.png")
