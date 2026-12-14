"""Histograma de tamanho das cadeias de ligante classificadas como peptideo (v6).
Segue a convencao visual do projeto (ver plot_scatter_universal.py / plot_cavity_violins.py):
fonte Liberation Sans, BASE_FONTSIZE=14, spines top/right ocultas, grid sutil,
preenchimento solido + contorno preto, dpi=300.

# NOVO: exclui PDBs redundantes (analysis/redundancy/removal_index.csv, 95 IDs)
# + 9C96/9LLU (ja removidos fisicamente do dataset, mantidos aqui so como salvaguarda).
"""
import csv
import os
import matplotlib.pyplot as plt

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
CLASSIFICATION_CSV = os.path.join(BASE_DIR, "ligand_peptide_classification.csv")
REDUNDANCY_CSV = os.path.join(BASE_DIR, "..", "redundancy", "removal_index.csv")

with open(REDUNDANCY_CSV) as f:
    EXCLUDE_IDS = {row["PDB_ID"] for row in csv.DictReader(f)}
EXCLUDE_IDS |= {"9C96", "9LLU"}

rows = list(csv.DictReader(open(CLASSIFICATION_CSV)))
peptide_lengths = [
    int(r["n_residues"]) for r in rows
    if r["is_peptide"] == "True" and r["pdb"] not in EXCLUDE_IDS
]
counts_by_len = {}
for n in peptide_lengths:
    counts_by_len[n] = counts_by_len.get(n, 0) + 1
lo, hi = min(counts_by_len), max(counts_by_len)
DATA = [(n, counts_by_len.get(n, 0)) for n in range(lo, hi + 1)]

FONT_FAMILY = ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"]
BASE_FONTSIZE = 14
DPI = 300
FILL_COLOR = "#2878C8"   # HLA Class Ia, COLOR_CLASS
EDGE_COLOR = "black"

plt.rcParams.update({
    "figure.dpi":        120,
    "savefig.dpi":       DPI,
    "font.family":       "sans-serif",
    "font.sans-serif":   FONT_FAMILY,
    "font.size":         BASE_FONTSIZE,
    "axes.titlesize":    BASE_FONTSIZE + 1,
    "axes.titleweight":  "bold",
    "axes.labelsize":    BASE_FONTSIZE,
    "xtick.labelsize":   BASE_FONTSIZE - 1,
    "ytick.labelsize":   BASE_FONTSIZE - 1,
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
    "savefig.bbox":      "tight",
    "pdf.fonttype":      42,
    "ps.fonttype":       42,
    "svg.fonttype":      "none",
    "figure.facecolor":  "white",
    "axes.facecolor":    "white",
})

lengths = [d[0] for d in DATA]
counts = [d[1] for d in DATA]
total = sum(counts)

fig, ax = plt.subplots(figsize=(7, 5.42))

bars = ax.bar(lengths, counts, width=0.72, color=FILL_COLOR, edgecolor=EDGE_COLOR, linewidth=0.9)

for x, c in zip(lengths, counts):
    if c >= 20:
        ax.text(x, c + total * 0.01, str(c), ha="center", va="bottom", fontsize=BASE_FONTSIZE - 3)

ax.set_xlabel("Peptide length (residues)")
ax.set_ylabel("Number of ligand chains")
ax.set_title(f"Peptide ligand length distribution, redundancy-excluded (n={total})", pad=10, loc="left")
ax.set_xticks(lengths)

fig.savefig("/home/rocio.maidana/Documents/pMHCfold/version6/analysis/ligands/peptide_length_histogram.png",
            dpi=DPI, facecolor="white")
print("saved")
