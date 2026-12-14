#!/usr/bin/env python3
"""
Script generico: dado um CSV com pdb_id (+ coluna de classe/gene opcional),
alinha todas as estruturas contra uma ancora fixa (matchmaker, mesma logica
de orientacao ja usada em glycosylation/render_glyco_presence_chimerax.py e
umap/pdbs/render_mhc_classes_chimerax.py) e colore a cadeia MHC em cor solida
por classe (paleta COLOR_CLASS do projeto, ver plot_scatter_universal.py --
duplicada aqui por convencao, scripts de analise nao importam uns dos outros).

Nao tem nenhuma logica de glicosilacao/cavidade/etc -- so alinhamento +
render + label. Pensado pra qualquer conjunto ad-hoc de PDBs que precise
virar um grid PNG rotulado (ex: "quero ver essas 20 estruturas lado a lado").

Este script so ESCREVE o .cxc de batch render -- nao roda o ChimeraX sozinho.

Uso:
    python3 render_structure_grid_chimerax.py \\
        --csv minha_lista.csv --pdb-col pdb_id --label-col mapped_class \\
        --out-dir output_teste

    chimerax --nogui --offscreen --script output_teste/_batch_render_all.cxc --exit

    python3 assemble_structure_grid.py --out-dir output_teste

CSV de entrada: precisa ter pelo menos uma coluna com o pdb_id (4
caracteres, case-insensitive). A coluna de label (default: mesma usada pra
cor) e opcional -- se ausente, so o pdb_id aparece no rotulo.
"""

import argparse
import csv
import json
from pathlib import Path

DEFAULT_PDB_DIR = Path(
    "/home/rocio.maidana/Documents/pMHCfold/version6/pdb_data/filter/step9/pdb/1_mhc_only"
)
DEFAULT_PDB_SUFFIX = "_mhc_groove.pdb"
DEFAULT_CHAIN = "A"

# mesma paleta fixa do projeto (plot_scatter_universal.py e as demais
# analises de helice/cavidade/glicosilacao) -- duplicada aqui por convencao.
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

# mesma ancora/orientacao ja usada nos renders de glicosilacao, pra manter o
# groove na mesma pose em qualquer grid gerado por este script.
DEFAULT_ANCHOR_PDB = "3h7b"
DEFAULT_VIEW_MATRIX = (
    "-1,1.2246e-16,1.3168e-41,0.55471,"
    "1.2246e-16,1,1.2246e-16,-2.8858,"
    "1.4997e-32,1.2246e-16,-1,-83.568"
)


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--csv", required=True, type=Path, help="CSV de entrada com a lista de estruturas")
    p.add_argument("--pdb-col", default="pdb_id", help="coluna do CSV com o pdb_id (default: pdb_id)")
    p.add_argument("--label-col", default=None,
                    help="coluna do CSV usada no rotulo e na cor (default: mapped_class se existir)")
    p.add_argument("--color-col", default=None,
                    help="coluna usada so pra cor, se diferente da usada no rotulo (default: mesma de --label-col)")
    p.add_argument("--pdb-dir", type=Path, default=DEFAULT_PDB_DIR,
                    help=f"pasta com os PDBs de origem (default: {DEFAULT_PDB_DIR})")
    p.add_argument("--pdb-suffix", default=DEFAULT_PDB_SUFFIX,
                    help=f"sufixo do nome de arquivo apos o pdb_id em minusculo (default: {DEFAULT_PDB_SUFFIX})")
    p.add_argument("--chain", default=DEFAULT_CHAIN, help=f"cadeia a colorir/exibir (default: {DEFAULT_CHAIN})")
    p.add_argument("--out-dir", required=True, type=Path, help="pasta de saida (PNGs individuais + .cxc + JSON de ordem)")
    p.add_argument("--anchor", default=DEFAULT_ANCHOR_PDB,
                    help=f"pdb_id usado como referencia de alinhamento/orientacao (default: {DEFAULT_ANCHOR_PDB})")
    p.add_argument("--view-matrix", default=DEFAULT_VIEW_MATRIX,
                    help="matriz de camera ChimeraX ('view matrix camera ...'), mesma pose pra todas as estruturas")
    p.add_argument("--image-size", type=int, default=1600, help="largura/altura do PNG individual em px (default: 1600)")
    p.add_argument("--supersample", type=int, default=3, help="supersample do save do ChimeraX (default: 3)")
    return p.parse_args()


def hexcol(rgb):
    return f"#{rgb[0]:02x}{rgb[1]:02x}{rgb[2]:02x}"


def main():
    args = parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)

    rows = list(csv.DictReader(open(args.csv)))
    if not rows:
        raise SystemExit(f"CSV vazio: {args.csv}")

    label_col = args.label_col
    if label_col is None and "mapped_class" in rows[0]:
        label_col = "mapped_class"
    color_col = args.color_col or label_col

    anchor_path = args.pdb_dir / f"{args.anchor.lower()}{args.pdb_suffix}"
    if not anchor_path.exists():
        raise SystemExit(f"Ancora nao encontrada: {anchor_path}")

    open_color_lines = [
        f'open "{anchor_path}"',
        "rename #1 orientation_anchor",
        "hide #1 models",
    ]

    model_num = 2
    order = []  # [{pdb_id, label, model_num}]
    skipped = []

    for row in rows:
        pdb_id = row[args.pdb_col].strip()
        if not pdb_id:
            continue
        pdb_path = args.pdb_dir / f"{pdb_id.lower()}{args.pdb_suffix}"
        if not pdb_path.exists():
            skipped.append((pdb_id, f"arquivo nao encontrado: {pdb_path}"))
            continue

        label_value = row.get(label_col, "") if label_col else ""
        color_value = row.get(color_col, "") if color_col else ""
        color = COLOR_CLASS.get(color_value, FALLBACK_COLOR)

        m = f"#{model_num}"
        open_color_lines.append(f'open "{pdb_path}"')
        open_color_lines.append(f'rename {m} "{pdb_id.upper()}"')
        open_color_lines.append(f"matchmaker {m}/{args.chain} to #1/{args.chain}")
        open_color_lines.append(f"hide {m} atoms")
        open_color_lines.append(f"show {m} cartoon")
        open_color_lines.append(f"cartoon style {m}/{args.chain} width 1.4 thickness 1.0")
        open_color_lines.append(f"color {m}/{args.chain} {color}")
        open_color_lines.append("lighting soft")

        label = f"{pdb_id.upper()} - {label_value}" if label_value else pdb_id.upper()
        order.append({"pdb_id": pdb_id.upper(), "label": label, "model_num": model_num})
        model_num += 1

    if not order:
        raise SystemExit("Nenhuma estrutura valida encontrada -- confira --pdb-col/--pdb-dir/--pdb-suffix.")

    if skipped:
        print(f"[AVISO] {len(skipped)} estrutura(s) pulada(s):")
        for pdb_id, reason in skipped:
            print(f"  {pdb_id}: {reason}")

    n_models = len(order)
    last_model = model_num - 1
    all_spec = f"#2-{last_model}" if n_models > 1 else "#2"

    common_header = [
        "set bgColor white",
        "graphics silhouettes true",
        f"view matrix camera {args.view_matrix}",
    ]

    batch_lines = list(open_color_lines) + common_header
    batch_lines.append(f"hide {all_spec} models")
    for entry in order:
        m = f"#{entry['model_num']}"
        batch_lines.append(f"show {m} models")
        batch_lines.append("view")
        png_path = args.out_dir / f"{entry['pdb_id']}.png"
        batch_lines.append(
            f'save "{png_path}" width {args.image_size} height {args.image_size} supersample {args.supersample}'
        )
        entry["png_path"] = str(png_path)
        batch_lines.append(f"hide {m} models")
    batch_lines.append("close all")

    batch_path = args.out_dir / "_batch_render_all.cxc"
    batch_path.write_text("\n".join(batch_lines) + "\n")

    (args.out_dir / "render_order.json").write_text(json.dumps(order, indent=2))

    print(f"wrote {batch_path} ({n_models} estruturas alinhadas contra a ancora {args.anchor})")
    print(f"wrote {args.out_dir / 'render_order.json'}")
    print()
    print("Pra gerar os PNGs (batch, offscreen):")
    print(f'    chimerax --nogui --offscreen --script "{batch_path}" --exit')
    print("Depois, pra montar o grid final:")
    print(f"    python3 assemble_structure_grid.py --out-dir {args.out_dir}")


if __name__ == "__main__":
    main()
