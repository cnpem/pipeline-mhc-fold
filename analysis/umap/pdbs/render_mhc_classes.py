"""
Script PyMOL: carrega, alinha e colore estruturas MHC por classe funcional,
para renderizacao final com PNG em alta resolucao.

Portado de version3_09-07-2026/plots/pdbs/render_mhc_classes.py para a v6
(2026-09-08). Unica mudanca de logica: proporcao da helice alpha (fita/oval
achatada, largura != espessura) ajustada pra bater com a mesma ideia visual
do "cartoon style protein modeHelix default arrows true width 2.5
thickness 1" usado no ChimeraX em version6/analysis/pmhcxgraph_mhc_only/
chimerax_pair_visualization/view_pair_contacts.py (ver
CARTOON_CYLINDRICAL_HELICES/CARTOON_OVAL_LENGTH/CARTOON_OVAL_WIDTH abaixo --
NAO e cilindro redondo, e oval achatada, mesma forma que o ChimeraX usa por
padrao). ANNOTATIONS_CSV tambem passou a apontar direto pro
step9_annotations do pipeline (fonte unica), em vez de uma copia local que
na v3 estava desatualizada com o path do script.

USO (dentro do PyMOL):
    run render_mhc_classes.py
    setup()
    # -> ajuste manualmente a orientacao da cena na janela do PyMOL
    render_all()

USO (linha de comando, sem GUI para rotacionar manualmente -- so faz sentido
se voce ja tiver uma orientacao fixa definida, ex.: via cmd.orient global):
    pymol -cq render_mhc_classes.py -d "setup(); render_all()"
"""

import os
import glob
import csv
from pymol import cmd

# ─────────────────────────────────────────────────────────────────
# CONFIGURACAO -- ajuste os caminhos abaixo
# ─────────────────────────────────────────────────────────────────
PDB_DIR         = "/home/rocio.maidana/Documents/pMHCfold/version6/analysis/plots/pdbs/input"
ANNOTATIONS_CSV = "/home/rocio.maidana/Documents/pMHCfold/version6/pdb_data/filter/step9/pdb/step9_annotations.csv"
OUTPUT_DIR      = "/home/rocio.maidana/Documents/pMHCfold/version6/analysis/plots/pdbs/saida_png"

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

DEFAULT_COLOR = "gray70"  # usado quando nao ha classe mapeada para a estrutura

# NOVO: helice alpha como fita/oval achatada (largura != espessura), mesmo
# efeito visual do "cartoon style protein modeHelix default arrows true
# width 2.5 thickness 1" do ChimeraX em view_pair_contacts.py -- NAO e um
# cilindro redondo (isso seria cartoon_cylindrical_helices=1, raio igual em
# todas as direcoes, que da uma forma diferente da do ChimeraX). O
# equivalente correto no PyMOL e manter cartoon_cylindrical_helices=0 (secao
# oval, ja e o padrao do PyMOL) e ajustar cartoon_oval_length/
# cartoon_oval_width pra bater com a proporcao largura:espessura do ChimeraX
# (2.5:1), em vez dos valores default do PyMOL (mais finos/achatados).
CARTOON_CYLINDRICAL_HELICES = 0
CARTOON_OVAL_LENGTH = 2.5  # equivalente a "width" do ChimeraX
CARTOON_OVAL_WIDTH = 1.0   # equivalente a "thickness" do ChimeraX

# guarda os nomes dos objetos carregados entre chamadas de funcao
_OBJECT_NAMES = []


# ─────────────────────────────────────────────────────────────────
# 1. ANOTACAO: pdb_id (4 letras) -> mapped_class
# ─────────────────────────────────────────────────────────────────
def _load_annotation_map(csv_path):
    ann_map = {}
    with open(csv_path, newline="", encoding="utf-8") as f:
        reader = csv.DictReader(f)
        if "pdb_id" not in reader.fieldnames or "mapped_class" not in reader.fieldnames:
            raise ValueError(
                f"Colunas 'pdb_id' e/ou 'mapped_class' nao encontradas em {csv_path}. "
                f"Colunas disponiveis: {reader.fieldnames}"
            )
        for row in reader:
            pdb_id = str(row["pdb_id"]).strip().upper()[:4]
            mapped_class = str(row["mapped_class"]).strip()
            if pdb_id and mapped_class:
                ann_map[pdb_id] = mapped_class
    return ann_map


# ─────────────────────────────────────────────────────────────────
# 2. SETUP: carregar, alinhar, colorir -- roda uma unica vez
# ─────────────────────────────────────────────────────────────────
def setup():
    global _OBJECT_NAMES
    _OBJECT_NAMES = []

    os.makedirs(OUTPUT_DIR, exist_ok=True)
    ann_map = _load_annotation_map(ANNOTATIONS_CSV)

    pdb_files = sorted(glob.glob(os.path.join(PDB_DIR, "*.pdb")))
    if not pdb_files:
        raise RuntimeError(f"Nenhum arquivo .pdb encontrado em {PDB_DIR}")

    cmd.reinitialize()

    # NOVO: helice alpha como fita/oval achatada (largura != espessura,
    # ver comentario da constante acima) -- configuracao global, aplicada
    # uma unica vez (nao e por objeto).
    cmd.set("cartoon_cylindrical_helices", CARTOON_CYLINDRICAL_HELICES)
    cmd.set("cartoon_oval_length", CARTOON_OVAL_LENGTH)
    cmd.set("cartoon_oval_width", CARTOON_OVAL_WIDTH)

    # --- carregar tudo ---
    for pdb_file in pdb_files:
        obj_name = os.path.splitext(os.path.basename(pdb_file))[0]
        cmd.load(pdb_file, obj_name)
        _OBJECT_NAMES.append(obj_name)
    print(f"[INFO] {len(_OBJECT_NAMES)} estruturas carregadas.")

    # --- alinhar tudo contra a primeira estrutura carregada ---
    reference = _OBJECT_NAMES[0]
    for obj_name in _OBJECT_NAMES[1:]:
        try:
            rmsd = cmd.align(obj_name, reference)
            print(f"[ALIGN] {obj_name} vs {reference}: RMSD = {rmsd[0]:.3f} A ({rmsd[1]} atomos)")
        except Exception as e:
            print(f"[AVISO] Falha ao alinhar {obj_name}: {e}")

    # --- colorir: chain A por classe primeiro, depois ligante por atomo ---
    unmatched = []
    for obj_name in _OBJECT_NAMES:
        pdb_id_4 = obj_name.strip().upper()[:4]
        mapped_class = ann_map.get(pdb_id_4)

        cmd.hide("everything", obj_name)
        cmd.show("cartoon", f"{obj_name} and chain A")

        if mapped_class and mapped_class in COLOR_CLASS:
            hexcolor = COLOR_CLASS[mapped_class].replace("#", "0x")
            cmd.color(hexcolor, f"{obj_name} and chain A")
        else:
            unmatched.append(obj_name)
            cmd.color(DEFAULT_COLOR, f"{obj_name} and chain A")

        ligand_sel = f"{obj_name} and not chain A"
        if cmd.count_atoms(ligand_sel) > 0:
            cmd.show("spheres", ligand_sel)
            cmd.util.cbaw(ligand_sel)  # carbono branco, heteroatomos em cor CPK

    if unmatched:
        print(f"[AVISO] {len(unmatched)} estruturas sem classe mapeada (cor neutra): {unmatched}")

    cmd.zoom("all", buffer=5)
    print("[SETUP OK] Ajuste a orientacao da cena manualmente na janela do PyMOL.")
    print("Quando estiver com a orientacao desejada, rode: render_all()")


# ─────────────────────────────────────────────────────────────────
# 3. RENDER: uma estrutura por vez, sem alterar a camera
# ─────────────────────────────────────────────────────────────────
def render_all(output_dir=None):
    if not _OBJECT_NAMES:
        raise RuntimeError("Nenhuma estrutura carregada. Rode setup() primeiro.")

    out_dir = output_dir or OUTPUT_DIR
    os.makedirs(out_dir, exist_ok=True)

    cmd.bg_color("white")
    cmd.set("ray_trace_mode", 3)
    cmd.set("antialias", 2)
    cmd.set("ray_trace_gain", 0.5)

    for obj_name in _OBJECT_NAMES:
        cmd.hide("everything", "all")
        cmd.show("cartoon", f"{obj_name} and chain A")

        ligand_sel = f"{obj_name} and not chain A"
        if cmd.count_atoms(ligand_sel) > 0:
            cmd.show("spheres", ligand_sel)

        cmd.ray(2400, 2400)
        pdb_id_4 = obj_name.strip().upper()[:4]
        png_path = os.path.join(out_dir, f"{pdb_id_4}.png")
        cmd.png(png_path, dpi=300)
        print(f"[SALVO] {png_path}")

    print("[FIM] Renderizacao concluida.")
