"""
Gera os .cxc do ChimeraX que colorem cada representante de gene pela
frequencia/tipo de glicosilacao (saida de aggregate_glyco_frequency.py),
com todas as representantes estruturalmente ALINHADAS numa orientacao
comum antes de renderizar (via `matchmaker`, contra a mesma referencia
fixa usada em todo o resto do projeto para o metodo alignment_based:
HLA-A/3H7B -- ver helices/current/get_mhc_helices_alignment_based.py).

Sem isso, cada representante abre na orientacao cristalografica original
dela (arbitraria, sem relacao entre estruturas), entao comparar visualmente
"onde" a glicosilacao cai no groove entre genes fica sem sentido -- foi
o que o usuario reportou como estruturas "desalinhadas".

Cor de cada residuo colorido = 2 componentes independentes:
  MATIZ (qual cor)      -- BASE_COLOR[dominant_category], a categoria de
                            composicao do glicano naquele site (Fucosylated/
                            High-mannose/NAG only/Other -- ver header de
                            aggregate_glyco_frequency.py pra definicao)
  INTENSIDADE (saturacao) -- NAO e a `frequency` bruta do CSV (0-1,
                            comparavel entre genes). E normalizada por
                            dentro de cada gene:
                                intensity = MIN_INTENSITY + (1-MIN_INTENSITY)
                                            * (freq / max_freq_do_gene)
                            onde max_freq_do_gene = maior frequencia entre
                            os sites DAQUELE MESMO GENE, e MIN_INTENSITY=0.35
                            e um piso pra site com 1 so observacao nao ficar
                            invisivel. Por isso o hotspot de cada gene sempre
                            aparece na cor mais saturada da imagem dele,
                            mesmo que o valor absoluto de frequencia varie
                            muito entre genes (ex.: EPCR bate 55% no pico,
                            HLA-A bate so ~1% no pico, mas as duas imagens
                            mostram o respectivo pico igualmente saturado --
                            a intensidade so e comparavel DENTRO de um gene,
                            nunca ENTRE genes diferentes).

Visualizacao final (view fixa + rotulo + legenda) e responsabilidade de
outros 2 scripts que rodam DEPOIS deste, nessa ordem:
  1. este script escreve os .cxc (nao renderiza nada sozinho)
  2. `chimerax --nogui --offscreen --script output_representative_renders/_batch_render_all.cxc --exit`
     -- renderiza 1 PNG por gene (output_representative_renders/<gene>_glyco_freq.png)
  3. `python3 assemble_grid_with_labels.py`
     -- monta a grade combinada com rotulo "Gene (PDB)" e "(n=glicosiladas/total)"
     embaixo de cada estrutura (output_representative_renders/all_genes_glyco_freq_grid.png)

Tambem gera:
  output_representative_renders/legend.png       -- legenda de cor separada
  output_representative_renders/interactive/*.cxc -- versoes sem save/close,
      pra abrir no ChimeraX normal e continuar mexendo (ja alinhadas entre si)
  output_representative_renders/gene_render_order.json -- ordem final dos
      genes renderizados, consumido por assemble_grid_with_labels.py

Uso:
    python3 render_glyco_freq_chimerax.py
"""

import csv
import json
from pathlib import Path
from collections import defaultdict

ANALYSIS_DIR = Path("/home/rocio.maidana/Documents/pMHCfold/version6/analysis/glycosylation")
MHC_ONLY_DIR = Path("/home/rocio.maidana/Documents/pMHCfold/version6/pdb_data/filter/step9/pdb/1_mhc_only")
OUT_DIR = ANALYSIS_DIR / "output_representative_renders"
INTERACTIVE_DIR = OUT_DIR / "interactive"
OUT_DIR.mkdir(exist_ok=True)
INTERACTIVE_DIR.mkdir(exist_ok=True)

# estrutura GLICOSILADA (com mais sites) de cada gene -- decisao do usuario,
# 2026-09-15: mostrar uma estrutura real do gene em vez da representante
# top1-TM-score generica (que podia nem ter glicosilacao nenhuma). Escrito
# por map_glyco_to_representatives.py.
gene_rep = json.loads((ANALYSIS_DIR / "gene_rep_glyco.json").read_text())

# ancora de ORIENTACAO (nao de conteudo/numeracao) -- sempre a mesma
# referencia fixa usada no metodo alignment_based do projeto inteiro
# (HLA-A/3H7B). E aberta so pra alinhar todo mundo contra ela (matchmaker)
# e definir a pose comum; nunca aparece nos PNGs finais (fica oculta).
# Antes de 2026-09-15 o proprio model #1 (a antiga representante de
# REFERENCE_GENE) fazia esse papel -- separado agora porque gene_rep pode
# apontar pra qualquer PDB por gene (nao necessariamente um com fold
# proximo o bastante da pose fixa em SAVED_VIEWS).
ORIENTATION_ANCHOR_PDB = "3h7b"

# View fixa ("top do groove"), capturada uma vez via `view matrix` depois de
# alinhar tudo contra a referencia (ver instrucoes no fim deste arquivo) --
# mesmo padrao SAVED_VIEWS/ACTIVE_VIEW usado em plots/pdbs/render_mhc_classes_chimerax.py.
# Sem isso, a orientacao dependeria da pose crua do PDB da referencia (arbitraria,
# do jeito que o cristalografo depositou), nao de uma escolha deliberada.
SAVED_VIEWS = {
    # pose original (antes de qualquer `turn`), helix2 em cima
    "view_2026-09-15_v1_helix2_top": "1,0,0,2.2725,0,1,0,-2.8869,0,0,1,149.67",
    # v1 + `turn x 180` (flip vertical pedido pelo usuario), helix1 em cima
    "view_2026-09-15_v2_flipv_helix1_top": "1,0,0,2.2725,0,-1,1.2246e-16,-2.8847,-0,-1.2246e-16,-1,-91.323",
    # v2 + `turn z 180` -- mantem a "virada" da v2 (nao e so voltar pra v1),
    # com helix2 em cima de novo -- escolha final, confirmada colorindo
    # helix1/helix2 na 3H7B antes de fixar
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


def blend(base, intensity):
    r = round(255 + (base[0] - 255) * intensity)
    g = round(255 + (base[1] - 255) * intensity)
    b = round(255 + (base[2] - 255) * intensity)
    return f"#{r:02x}{g:02x}{b:02x}"


rows = list(csv.DictReader(open(ANALYSIS_DIR / "glyco_frequency_by_gene_representative.csv")))
by_gene = defaultdict(list)
for r in rows:
    by_gene[r["gene"]].append(r)

GENE_ORDER = ["HLA-A", "HLA-B", "CD1a", "CD1b", "CD1c", "CD1d", "MR1", "EPCR", "ZAG",
              "HFE", "FcRn", "MICA", "MICB", "ULBP", "2L"]
genes = [g for g in GENE_ORDER if g in by_gene] + [g for g in by_gene if g not in GENE_ORDER]

# ----------------------------------------------------------------------
# monta os comandos comuns: abre a ancora de orientacao (#1, oculta, nunca
# aparece nos PNGs), depois os N genes (#2 em diante) -- todos alinhados
# contra a ancora (matchmaker), coloridos por frequencia/tipo de acucar
# ----------------------------------------------------------------------

anchor_path = MHC_ONLY_DIR / f"{ORIENTATION_ANCHOR_PDB}_mhc_groove.pdb"
open_color_lines = [
    f'open "{anchor_path}"',
    "rename #1 orientation_anchor",
    "hide #1 models",  # nunca visivel -- so existe pra alinhar/orientar os outros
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
    max_freq = max(float(r["frequency"]) for r in items) or 1.0
    MIN_INTENSITY = 0.35  # piso pra sites com 1 so observacao continuarem visiveis

    m = f"#{model_num}"
    gene_to_model[gene] = model_num

    open_color_lines.append(f'open "{pdb_path}"')
    open_color_lines.append(f'rename {m} "{gene} ({rep})"')
    # alinha contra a ancora de orientacao (#1, oculta) -- essencial pra
    # todas ficarem na mesma orientacao/pose, independente de qual PDB
    # cada gene usa como sua propria referencia de numeracao
    open_color_lines.append(f"matchmaker {m}/A to #1/A")
    open_color_lines.append(f"hide {m} atoms")
    open_color_lines.append(f"show {m} cartoon")
    open_color_lines.append(f"cartoon style {m}/A width 1.4 thickness 1.0")
    open_color_lines.append(f"color {m}/A #{GRAY[0]:02x}{GRAY[1]:02x}{GRAY[2]:02x}")
    open_color_lines.append("lighting soft")

    for r in items:
        resnum = r["ref_resnum"]
        cat = r["dominant_category"]
        freq = float(r["frequency"])
        base = BASE_COLOR.get(cat, (128, 128, 128))
        intensity = MIN_INTENSITY + (1 - MIN_INTENSITY) * (freq / max_freq)
        hexcol = blend(base, intensity)
        open_color_lines.append(f"color {m}/A:{resnum} {hexcol}")
        open_color_lines.append(f"show {m}/A:{resnum} atoms")
        open_color_lines.append(f"style {m}/A:{resnum} stick")
        open_color_lines.append(f"color {m}/A:{resnum} {hexcol} atoms")

    model_num += 1

n_models = model_num - 2  # exclui a ancora de orientacao (#1)
last_model = model_num - 1
all_spec = f"#2-{last_model}" if n_models > 1 else "#2"

# ordem final (so os genes com representante+pdb encontrados), pra
# assemble_grid_with_labels.py montar a grade rotulada na mesma ordem
(OUT_DIR / "gene_render_order.json").write_text(
    json.dumps([{"gene": g, "rep": gene_rep[g]} for g in gene_to_model], indent=2)
)

common_header = [
    "set bgColor white",
    "graphics silhouettes true",
    f"view matrix camera {SAVED_VIEWS[ACTIVE_VIEW]}",  # orientacao fixa (top do groove)
]

# ----------------------------------------------------------------------
# 1) .cxc de batch (offscreen): abre todos alinhados, salva 1 PNG por gene
#    (so o modelo daquele gene visivel de cada vez). A grade combinada com
#    rotulo de gene embaixo de cada estrutura e montada depois, a partir
#    desses PNGs individuais, por assemble_grid_with_labels.py (PIL) --
#    nao usa `tile` do ChimeraX pra isso (dificil rotular por tile).
# ----------------------------------------------------------------------

batch_lines = list(open_color_lines) + common_header
batch_lines.append(f"hide {all_spec} models")
for gene, mnum in gene_to_model.items():
    m = f"#{mnum}"
    batch_lines.append(f"show {m} models")
    batch_lines.append("view")
    batch_lines.append(f'save "{OUT_DIR}/{gene}_glyco_freq.png" width 1600 height 1600 supersample 3')
    batch_lines.append(f"hide {m} models")
batch_lines.append("close all")

batch_path = OUT_DIR / "_batch_render_all.cxc"
batch_path.write_text("\n".join(batch_lines) + "\n")
print(f"wrote {batch_path} ({n_models} modelos alinhados contra a ancora {ORIENTATION_ANCHOR_PDB})")

# ----------------------------------------------------------------------
# 2) versao interativa combinada (sem save/close) -- todos os genes juntos,
#    ja alinhados e em grade, pra abrir no ChimeraX normal
# ----------------------------------------------------------------------

interactive_all_lines = list(open_color_lines) + common_header
interactive_all_lines.append(f"tile {all_spec} independentRotation false columns 4 spacingFactor 1.3")
interactive_all_lines.append("view")
(INTERACTIVE_DIR / "all_genes_glyco_freq_interactive.cxc").write_text(
    "\n".join(interactive_all_lines) + "\n"
)

# ----------------------------------------------------------------------
# 3) versoes interativas individuais (sem save/close) -- 1 por gene, ja
#    alinhadas contra a referencia, com os outros modelos ocultos
# ----------------------------------------------------------------------

for gene, mnum in gene_to_model.items():
    lines = list(open_color_lines) + common_header
    for g2, m2 in gene_to_model.items():
        if m2 != mnum:
            lines.append(f"hide #{m2} models")
    lines.append("view")
    (INTERACTIVE_DIR / f"{gene}_glyco_freq_interactive.cxc").write_text("\n".join(lines) + "\n")

print(f"wrote {n_models} arquivos interativos individuais + 1 combinado em {INTERACTIVE_DIR}")

# ----------------------------------------------------------------------
# 4) legenda de cor, imagem separada (matplotlib -- categoria de acucar =
#    matiz, intensidade = frequencia normalizada pelo pico do gene)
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

fig, ax = plt.subplots(figsize=(6.5, 3.2))
ax.axis("off")

y = 0.9
for cat, label in CATEGORY_LABELS.items():
    base = BASE_COLOR[cat]
    hexcol = blend(base, 1.0)
    ax.add_patch(mpatches.Rectangle((0.02, y - 0.05), 0.08, 0.09,
                                     transform=ax.transAxes, color=hexcol))
    ax.text(0.13, y, label, transform=ax.transAxes, va="center", fontsize=11)
    y -= 0.18

# barra de intensidade (frequencia), usando o azul como exemplo
grad_ax_y = y - 0.08
n = 100
for i in range(n):
    frac = i / (n - 1)
    intensity = 0.35 + (1 - 0.35) * frac
    hexcol = blend(BASE_COLOR["NAG only (truncated)"], intensity)
    ax.add_patch(mpatches.Rectangle((0.02 + i * (0.5 / n), grad_ax_y - 0.05),
                                     0.5 / n + 0.001, 0.08,
                                     transform=ax.transAxes, color=hexcol, linewidth=0))
ax.text(0.02, grad_ax_y - 0.12, "menor freq.", transform=ax.transAxes, fontsize=9, ha="left")
ax.text(0.52, grad_ax_y - 0.12, "maior freq. (pico do gene)", transform=ax.transAxes, fontsize=9, ha="left")
ax.text(0.02, grad_ax_y + 0.10, "Intensidade da cor = frequência (normalizada por gene)",
        transform=ax.transAxes, fontsize=11)

ax.set_xlim(0, 1)
ax.set_ylim(0, 1)
fig.suptitle("Legenda -- glicosilação por posição na estrutura representante",
             fontsize=12, y=0.98)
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
