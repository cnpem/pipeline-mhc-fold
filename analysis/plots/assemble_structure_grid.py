#!/usr/bin/env python3
"""
Monta o PNG final em grade a partir dos renders individuais gerados por
render_structure_grid_chimerax.py (le render_order.json + <PDB_ID>.png em
--out-dir), com o rotulo de cada estrutura escrito embaixo dela. Mesma
logica de autocrop/grid/fonte ja usada em
glycosylation/assemble_grid_presence.py, generalizada pra ler o label
pronto do JSON em vez de recalcular gene/representante.

Pre-requisito: rodar render_structure_grid_chimerax.py e depois o batch
render (`chimerax --nogui --offscreen --script _batch_render_all.cxc --exit`)
pra gerar os PNGs individuais antes de rodar este script.

Uso:
    python3 assemble_structure_grid.py --out-dir output_teste --columns 4
"""

import argparse
import json
from pathlib import Path
from PIL import Image, ImageChops, ImageDraw, ImageFont

FONT_BOLD = "/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf"
FONT_REGULAR = "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf"


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--out-dir", required=True, type=Path, help="pasta com render_order.json + PNGs individuais")
    p.add_argument("--columns", type=int, default=4, help="numero de colunas do grid (default: 4)")
    p.add_argument("--padding", type=int, default=4, help="padding entre celulas em px (default: 4)")
    p.add_argument("--label-height", type=int, default=100, help="altura reservada pro rotulo em px (default: 100)")
    p.add_argument("--font-size", type=int, default=44, help="tamanho de fonte do rotulo (default: 44)")
    p.add_argument("--autocrop-margin", type=int, default=20,
                   help="respiro em px mantido em volta da estrutura apos recortar o fundo branco (default: 20)")
    p.add_argument("--grid-name", default="structure_grid.png", help="nome do arquivo final (default: structure_grid.png)")
    return p.parse_args()


def autocrop_whitespace(im, margin):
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


def main():
    args = parse_args()
    order_path = args.out_dir / "render_order.json"
    if not order_path.exists():
        raise SystemExit(f"{order_path} nao existe -- rodar render_structure_grid_chimerax.py primeiro.")
    order = json.loads(order_path.read_text())

    try:
        font = ImageFont.truetype(FONT_BOLD, args.font_size)
    except OSError:
        font = ImageFont.load_default()

    images = []
    for entry in order:
        path = Path(entry["png_path"])
        if not path.exists():
            print(f"AVISO: {path} nao existe -- rodar o batch render primeiro. Pulando {entry['pdb_id']}.")
            continue
        images.append((entry["label"], autocrop_whitespace(Image.open(path).convert("RGB"), args.autocrop_margin)))

    if not images:
        raise SystemExit("Nenhum PNG individual encontrado -- rodar o batch render primeiro.")

    cell_w = max(im.width for _, im in images)
    cell_h = max(im.height for _, im in images)
    columns = args.columns
    rows = (len(images) + columns - 1) // columns

    grid_w = columns * cell_w + (columns + 1) * args.padding
    grid_h = rows * (cell_h + args.label_height) + (rows + 1) * args.padding

    canvas = Image.new("RGB", (grid_w, grid_h), "white")
    draw = ImageDraw.Draw(canvas)

    def draw_centered(text, cell_x, cell_y_top, fnt, fill="black"):
        bbox = draw.textbbox((0, 0), text, font=fnt)
        text_w = bbox[2] - bbox[0]
        text_h = bbox[3] - bbox[1]
        text_x = cell_x + (cell_w - text_w) // 2
        draw.text((text_x, cell_y_top), text, fill=fill, font=fnt)
        return text_h

    for i, (label, im) in enumerate(images):
        row, col = divmod(i, columns)
        cell_x = args.padding + col * (cell_w + args.padding)
        cell_y = args.padding + row * (cell_h + args.label_height + args.padding)
        x = cell_x + (cell_w - im.width) // 2
        y = cell_y + (cell_h - im.height)  # alinhado embaixo, pra rotulo ficar na mesma linha
        canvas.paste(im, (x, y))

        line_y = cell_y + cell_h + 12
        draw_centered(label, cell_x, line_y, font)

    out_path = args.out_dir / args.grid_name
    canvas.save(out_path)
    print(f"wrote {out_path} ({len(images)} estruturas, {columns} colunas x {rows} linhas)")


if __name__ == "__main__":
    main()
