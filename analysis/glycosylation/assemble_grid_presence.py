#!/usr/bin/env python3
"""
Monta a grade combinada dos renders de glicosilacao por gene (variante
presenca/ausencia -- ver render_glyco_presence_chimerax.py), com o nome
do gene/classe escrito embaixo de cada estrutura. Copia direta da logica
de assemble_grid_with_labels.py, so trocando os paths pra pasta/sufixo
"_presence".

Pre-requisito: rodar render_glyco_presence_chimerax.py e depois o batch
render (`chimerax --nogui --offscreen --script _batch_render_all.cxc --exit`)
pra gerar os PNGs individuais antes de rodar este script.

Uso:
    python3 assemble_grid_presence.py
"""

import csv
import json
from collections import defaultdict
from pathlib import Path
from PIL import Image, ImageChops, ImageDraw, ImageFont

ANALYSIS_DIR = Path("/home/rocio.maidana/Documents/pMHCfold/version6/analysis/glycosylation")
OUT_DIR = ANALYSIS_DIR / "output_representative_renders_presence"

COLUMNS = 4
PADDING = 4
LABEL_HEIGHT = 170
FONT_SIZE = 72
FONT_SIZE_SUB = 56
AUTOCROP_MARGIN = 20  # px de respiro mantido em volta da estrutura apos recortar o fundo branco


def autocrop_whitespace(im, margin=AUTOCROP_MARGIN):
    # NOVO: recorta a margem branca em torno da estrutura (mesma escala,
    # nao redimensiona) pra reduzir o espaco vazio entre as estruturas na grade
    bg = Image.new(im.mode, im.size, (255, 255, 255))
    diff = ImageChops.difference(im, bg)
    bbox = diff.getbbox()
    if bbox is None:
        return im
    left, top, right, bottom = bbox
    left = max(0, left - margin)
    top = max(0, top - margin)
    right = min(im.width, right + margin)
    bottom = min(im.height, bottom + margin)
    return im.crop((left, top, right, bottom))

order = json.loads((OUT_DIR / "gene_render_order.json").read_text())

freq_rows = list(csv.DictReader(open(ANALYSIS_DIR / "glyco_frequency_by_gene_representative.csv")))
gene_glyco_pdbs = defaultdict(set)
gene_total = {}
for r in freq_rows:
    gene_glyco_pdbs[r["gene"]].update(r["pdbs"].split(";"))
    gene_total[r["gene"]] = int(r["gene_total"])

def font_path_bold():
    return "/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf"

def font_path_regular():
    return "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf"

try:
    font = ImageFont.truetype(font_path_bold(), FONT_SIZE)
    font_sub = ImageFont.truetype(font_path_regular(), FONT_SIZE_SUB)
except OSError:
    font = ImageFont.load_default()
    font_sub = font

images = []
for entry in order:
    gene, rep = entry["gene"], entry["rep"]
    path = OUT_DIR / f"{gene}_glyco_presence.png"
    if not path.exists():
        print(f"AVISO: {path} nao existe -- rodar o batch render primeiro. Pulando {gene}.")
        continue
    images.append((gene, rep, autocrop_whitespace(Image.open(path).convert("RGB"))))

if not images:
    raise SystemExit("Nenhum PNG individual encontrado -- rodar o batch render primeiro.")

cell_w = max(im.width for _, _, im in images)
cell_h = max(im.height for _, _, im in images)
rows = (len(images) + COLUMNS - 1) // COLUMNS

grid_w = COLUMNS * cell_w + (COLUMNS + 1) * PADDING
grid_h = rows * (cell_h + LABEL_HEIGHT) + (rows + 1) * PADDING

canvas = Image.new("RGB", (grid_w, grid_h), "white")
draw = ImageDraw.Draw(canvas)

def draw_centered(text, cell_x, cell_y_top, fnt, fill="black"):
    bbox = draw.textbbox((0, 0), text, font=fnt)
    text_w = bbox[2] - bbox[0]
    text_h = bbox[3] - bbox[1]
    text_x = cell_x + (cell_w - text_w) // 2
    draw.text((text_x, cell_y_top), text, fill=fill, font=fnt)
    return text_h

for i, (gene, rep, im) in enumerate(images):
    row, col = divmod(i, COLUMNS)
    cell_x = PADDING + col * (cell_w + PADDING)
    cell_y = PADDING + row * (cell_h + LABEL_HEIGHT + PADDING)
    x = cell_x + (cell_w - im.width) // 2
    y = cell_y + (cell_h - im.height)  # alinhado embaixo, pra rotulo ficar na mesma linha
    canvas.paste(im, (x, y))

    label = f"{gene} ({rep})"
    n_glyco = len(gene_glyco_pdbs.get(gene, set()))
    total = gene_total.get(gene, "?")
    sub_label = f"(n={n_glyco}/{total})"

    line_y = cell_y + cell_h + 12
    h1 = draw_centered(label, cell_x, line_y, font)
    line_y += h1 + 16
    draw_centered(sub_label, cell_x, line_y, font_sub, fill="#444444")

out_path = OUT_DIR / "all_genes_glyco_presence_grid.png"
canvas.save(out_path)
print(f"wrote {out_path} ({len(images)} genes, {COLUMNS} colunas x {rows} linhas)")
