"""
Variante de render_glyco_freq_chimerax.py: colore cada site so por
presenca/ausencia de glicosilacao (matiz = tipo de acucar dominante,
igual ao script original), descartando a variacao de intensidade por
frequencia (decisao do usuario, 2026-09-17) -- todo site presente usa a
mesma saturacao maxima da cor da categoria; sem site = cinza, igual antes.

Mesma logica de alinhamento/orientacao/legenda de tipo de acucar do
script original -- ver header de render_glyco_freq_chimerax.py pros
detalhes que nao mudaram aqui (matchmaker contra 3H7B, SAVED_VIEWS, etc).

Saidas (pasta separada, nao sobrescreve a rodada por frequencia):
  output_representative_renders_presence/<gene>_glyco_presence.png
  output_representative_renders_presence/all_genes_glyco_presence_grid.png (via assemble_grid_presence.py)
  output_representative_renders_presence/legend.png
  output_representative_renders_presence/interactive/*.cxc

Uso:
    python3 render_glyco_presence_chimerax.py
    chimerax --nogui --offscreen --script output_representative_renders_presence/_batch_render_all.cxc --exit
    python3 assemble_grid_presence.py
"""

import csv
import json
from pathlib import Path
from collections import defaultdict

ANALYSIS_DIR = Path("/home/rocio.maidana/Documents/pMHCfold/version6/analysis/glycosylation")
MHC_ONLY_DIR = Path("/home/rocio.maidana/Documents/pMHCfold/version6/pdb_data/filter/step9/pdb/1_mhc_only")
OUT_DIR = ANALYSIS_DIR / "output_representative_renders_presence"
INTERACTIVE_DIR = OUT_DIR / "interactive"
OUT_DIR.mkdir(exist_ok=True)
INTERACTIVE_DIR.mkdir(exist_ok=True)

gene_rep = json.loads((ANALYSIS_DIR / "gene_rep_glyco.json").read_text())

ORIENTATION_ANCHOR_PDB = "3h7b"
SAVED_VIEWS = {
    "view_2026-09-15_v3_flipv_helix2_top": "-1,1.2246e-16,1.3168e-41,0.55471,1.2246e-16,1,1.2246e-16,-2.8858,1.4997e-32,1.2246e-16,-1,-83.568",
}
ACTIVE_VIEW = "view_2026-09-15_v3_flipv_helix2_top"

BASE_COLOR = {
    "NAG only (truncated)": (33, 105, 219),      # blue  (SNFG GlcNAc)
    "Fucosylated": (222, 36, 36),                 # red   (SNFG Fucose)
    "High-mannose/branched": (36, 163, 66),       # green (SNFG Mannose)
    "Other extension": (196, 141, 15),            # gold
}
GRAY = (215, 215, 215)  # residuos sem glicosilacao


def hexcol(base):
    return f"#{base[0]:02x}{base[1]:02x}{base[2]:02x}"


rows = list(csv.DictReader(open(ANALYSIS_DIR / "glyco_frequency_by_gene_representative.csv")))
by_gene = defaultdict(list)
for r in rows:
    by_gene[r["gene"]].append(r)

GENE_ORDER = ["HLA-A", "HLA-B", "CD1a", "CD1b", "CD1c", "CD1d", "MR1", "EPCR", "ZAG",
              "HFE", "FcRn", "MICA", "MICB", "ULBP", "2L"]
genes = [g for g in GENE_ORDER if g in by_gene] + [g for g in by_gene if g not in GENE_ORDER]

anchor_path = MHC_ONLY_DIR / f"{ORIENTATION_ANCHOR_PDB}_mhc_groove.pdb"
open_color_lines = [
    f'open "{anchor_path}"',
    "rename #1 orientation_anchor",
    "hide #1 models",
]
model_num = 2
gene_to_model = {}

for gene in genes:
    rep = gene_rep.get(gene)
    if rep is None:
        print(f"skip {gene}: sem representante")
        continue
    pdb_path = MHC_ONLY_DIR / f"{rep.lower()}_mhc_groove.pdb"
    if not pdb_path.exists():
        print(f"skip {gene}: pdb nao encontrado {pdb_path}")
        continue

    items = by_gene[gene]
    m = f"#{model_num}"
    gene_to_model[gene] = model_num

    open_color_lines.append(f'open "{pdb_path}"')
    open_color_lines.append(f'rename {m} "{gene} ({rep})"')
    open_color_lines.append(f"matchmaker {m}/A to #1/A")
    open_color_lines.append(f"hide {m} atoms")
    open_color_lines.append(f"show {m} cartoon")
    open_color_lines.append(f"cartoon style {m}/A width 1.4 thickness 1.0")
    open_color_lines.append(f"color {m}/A {hexcol(GRAY)}")
    open_color_lines.append("lighting soft")

    for r in items:
        resnum = r["ref_resnum"]
        cat = r["dominant_category"]
        base = BASE_COLOR.get(cat, (128, 128, 128))
        col = hexcol(base)  # saturacao maxima sempre -- so presenca/ausencia
        open_color_lines.append(f"color {m}/A:{resnum} {col}")
        open_color_lines.append(f"show {m}/A:{resnum} atoms")
        open_color_lines.append(f"style {m}/A:{resnum} stick")
        open_color_lines.append(f"color {m}/A:{resnum} {col} atoms")

    model_num += 1

n_models = model_num - 2
last_model = model_num - 1
all_spec = f"#2-{last_model}" if n_models > 1 else "#2"

(OUT_DIR / "gene_render_order.json").write_text(
    json.dumps([{"gene": g, "rep": gene_rep[g]} for g in gene_to_model], indent=2)
)

common_header = [
    "set bgColor white",
    "graphics silhouettes true",
    f"view matrix camera {SAVED_VIEWS[ACTIVE_VIEW]}",
]

batch_lines = list(open_color_lines) + common_header
batch_lines.append(f"hide {all_spec} models")
for gene, mnum in gene_to_model.items():
    m = f"#{mnum}"
    batch_lines.append(f"show {m} models")
    batch_lines.append("view")
    batch_lines.append(f'save "{OUT_DIR}/{gene}_glyco_presence.png" width 1600 height 1600 supersample 3')
    batch_lines.append(f"hide {m} models")
batch_lines.append("close all")

batch_path = OUT_DIR / "_batch_render_all.cxc"
batch_path.write_text("\n".join(batch_lines) + "\n")
print(f"wrote {batch_path} ({n_models} modelos alinhados contra a ancora {ORIENTATION_ANCHOR_PDB})")

interactive_all_lines = list(open_color_lines) + common_header
interactive_all_lines.append(f"tile {all_spec} independentRotation false columns 4 spacingFactor 1.3")
interactive_all_lines.append("view")
(INTERACTIVE_DIR / "all_genes_glyco_presence_interactive.cxc").write_text(
    "\n".join(interactive_all_lines) + "\n"
)

for gene, mnum in gene_to_model.items():
    lines = list(open_color_lines) + common_header
    for g2, m2 in gene_to_model.items():
        if m2 != mnum:
            lines.append(f"hide #{m2} models")
    lines.append("view")
    (INTERACTIVE_DIR / f"{gene}_glyco_presence_interactive.cxc").write_text("\n".join(lines) + "\n")

print(f"wrote {n_models} arquivos interativos individuais + 1 combinado em {INTERACTIVE_DIR}")

# ----------------------------------------------------------------------
# legenda -- so categoria de acucar (matiz), sem barra de intensidade
# ----------------------------------------------------------------------

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches

CATEGORY_LABELS = {
    "NAG only (truncated)": "NAG only (truncated) -- só a raiz do glicano foi modelada",
    "Fucosylated": "Fucosylated -- árvore contém FUC (core-fucosilação)",
    "High-mannose/branched": "High-mannose/branched -- contém MAN/BMA, sem FUC",
    "Other extension": "Other extension -- outras extensões (GLC/NDG)",
}

fig, ax = plt.subplots(figsize=(6.5, 2.3))
ax.axis("off")

y = 0.85
for cat, label in CATEGORY_LABELS.items():
    base = BASE_COLOR[cat]
    ax.add_patch(mpatches.Rectangle((0.02, y - 0.09), 0.08, 0.15,
                                     transform=ax.transAxes, color=hexcol(base)))
    ax.text(0.13, y, label, transform=ax.transAxes, va="center", fontsize=11)
    y -= 0.24

ax.add_patch(mpatches.Rectangle((0.02, y - 0.09), 0.08, 0.15,
                                 transform=ax.transAxes, color=hexcol(GRAY)))
ax.text(0.13, y, "Sem glicosilação nesse site (nenhuma estrutura do gene)",
        transform=ax.transAxes, va="center", fontsize=11)

ax.set_xlim(0, 1)
ax.set_ylim(0, 1)
fig.suptitle("Legenda -- presença/ausência de glicosilação por posição (sem intensidade por frequência)",
             fontsize=11, y=0.98)
fig.tight_layout()
legend_path = OUT_DIR / "legend.png"
fig.savefig(legend_path, dpi=200, bbox_inches="tight")
plt.close(fig)
print(f"wrote {legend_path}")

print()
print("Este script so ESCREVE os .cxc -- nao roda o ChimeraX sozinho.")
print("Pra gerar os PNGs (batch, offscreen), rodar a parte:")
print(f'    chimerax --nogui --offscreen --script "{batch_path}" --exit')
print("Pra abrir interativo (GUI normal), abrir/arrastar qualquer .cxc de:")
print(f"    {INTERACTIVE_DIR}")
