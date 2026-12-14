"""
ChimeraX script: visualiza os contatos conservados do grafo pairwise
MHCXGraph entre MR1 (4PJA) e CD1d (6V7Y), sobre as estruturas completas
(5_mhc_complex). Mesma logica/convencoes de view_pair_contacts.py (pasta
atual), adaptado pra rodar sem interacao (nogui/offscreen) e pra esse par
especifico.

Gotcha deste par: o grafo pairwise 4PJA_MR1_vs_6V7Y_CD1d so tem 1
componente (comp=0, frame=0) -- ao contrario de outros pares (ex:
24ST_HLA-B vs 4PJA_MR1, que tem comp 0-3). O filtro generico "comp>0"
usado nos outros scripts dessa pasta (pra excluir o maior componente comum
e focar em conexoes mais especificas) deixaria esse par com ZERO residuos
destacados. Por isso aqui a selecao explicita SELECTED_COMP_FRAMES={0:[0]}
inclui o unico componente existente -- e o mapeamento primario completo
(52 residuos de cada lado), nao um subconjunto "especial" como nos outros
pares.

Nenhum dos dois lados tem TCR na estrutura escolhida (4PJA e mhc_only puro,
sem binder no frame; 6V7Y tem nanobody 1D5, nao TCR) -- essa visualizacao e
sobre a similaridade estrutural do grafo pairwise em si (MR1 vs CD1d),
motivada pela pergunta de quao parecido MR1 e CD1d sao entre si (ambos
reconhecidos por TCR semi-invariante em celulas MAIT/NKT, respectivamente,
mas o binder nao esta nesses frames especificos do dataset).

Como rodar:
  chimerax --nogui --offscreen --exit --script view_mr1_cd1d.py
"""

import csv
import json
import os
import re
from chimerax.core.commands import run

# ============================== CONFIG ==================================

MHC_COMPLEX_DIR = "/home/rocio.maidana/Documents/pMHCfold/version6/pdb_data/filter/step9/pdb/5_mhc_complex"
MHC_ONLY_DIR = "/home/rocio.maidana/Documents/pMHCfold/version6/pdb_data/filter/step9/pdb/1_mhc_only"
STEP9_ANNOTATIONS_CSV = "/home/rocio.maidana/Documents/pMHCfold/version6/pdb_data/filter/step9/pdb/step9_annotations.csv"

STRUCT1_ID = "4pja"
STRUCT2_ID = "6v7y"

GRAPH_JSON = (
    "/home/rocio.maidana/Documents/pMHCfold/version6/analysis/pmhcxgraph_mhc_only/"
    "output-pairwise-representatives/PAIRWISE/4PJA_MR1_vs_6V7Y_CD1d/"
    "graph_representatives-pairwise_4PJA_MR1_6V7Y_CD1d.json"
)

MHC_CHAIN = "A"

# este par so tem comp=0/frame=0 no json (unico caso na pasta) -- ver
# gotcha no docstring. SELECTED_COMP_FRAMES explicito em vez do filtro
# generico MIN_COMP/MIN_FRAME (que daria zero residuos aqui).
MIN_COMP = 0
MIN_FRAME = 0
SELECTED_COMP_FRAMES = {0: [0]}

CARTOON_TRANSPARENCY_BG_PCT = 85
CARTOON_TRANSPARENCY_HIGHLIGHT_PCT = 0

LIGAND_COLOR = "grey"
LIGAND_ATOM_RADIUS_OFFSET = -0.5
LIGAND_TRANSPARENCY_PCT = 70
LIGAND_MAX_RESIDUES = 30

SHOW_BINDER = True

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

CARTOON_WIDTH = 2.5
CARTOON_THICKNESS = 1
LABEL_HEIGHT = 1.0

RENDER_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "renders")
SAVE_WIDTH = 4000
SAVE_HEIGHT = 3200
SAVE_SUPERSAMPLE = 4

RENDER_NAME = "mr1_cd1d"

# mesma orientacao compartilhada usada em todos os pares desde 2026-09-08
# (decisao do usuario, ver view_pair_contacts.py)
SAVED_VIEWS = {
    "3OX8_6V7Y": (
        "0.95137,0.27707,0.13457,21.72,"
        "0.26213,-0.9577,0.11872,17.584,"
        "0.16177,-0.077678,-0.98377,-126.67"
    ),
}
ACTIVE_VIEW = "3OX8_6V7Y"

# ============================ FIM CONFIG =================================


def find_ligand_chain(pdb_path, mhc_chain, max_residues=LIGAND_MAX_RESIDUES):
    residues_by_chain = {}
    with open(pdb_path) as f:
        for line in f:
            if line.startswith("ATOM") or line.startswith("HETATM"):
                chain = line[21]
                if chain and chain != mhc_chain:
                    resnum = line[22:26]
                    residues_by_chain.setdefault(chain, set()).add(resnum)
    for chain, resnums in residues_by_chain.items():
        if len(resnums) <= max_residues:
            return chain
    return None


def find_binder_chains(pdb_path, mhc_chain, ligand_chain):
    chains = set()
    with open(pdb_path) as f:
        for line in f:
            if line.startswith("ATOM"):
                chain = line[21]
                if chain and chain != mhc_chain and chain != ligand_chain:
                    chains.add(chain)
    return sorted(chains)


def get_annotation_row(struct_id, csv_path):
    with open(csv_path, newline="") as f:
        for row in csv.DictReader(f):
            if row["pdb_id"].lower() == struct_id.lower():
                return row
    return None


def load_ca_residues(pdb_path, chain=None):
    chains = {}
    with open(pdb_path) as f:
        for line in f:
            if line.startswith("ATOM") and line[12:16].strip() == "CA":
                c = line[21]
                resnum = int(line[22:26])
                resname = line[17:20]
                chains.setdefault(c, {})[resnum] = resname
    if chain is not None:
        return chains.get(chain, {})
    return chains


def find_mhc_chain(struct_id, mhc_complex_path, mhc_only_dir, default=MHC_CHAIN):
    mhc_only_path = os.path.join(mhc_only_dir, f"{struct_id}_mhc_groove.pdb")
    if not os.path.exists(mhc_only_path):
        return default
    ref = load_ca_residues(mhc_only_path, chain="A")
    if not ref:
        return default
    best_chain, best_score = default, 0
    for chain, resmap in load_ca_residues(mhc_complex_path).items():
        score = sum(1 for resnum, resname in ref.items() if resmap.get(resnum) == resname)
        if score > best_score:
            best_score, best_chain = score, chain
    return best_chain


def get_mapped_class(struct_id, csv_path):
    row = get_annotation_row(struct_id, csv_path)
    return row["mapped_class"] if row else None


def load_highlight_residues(graph_json_path, min_comp, min_frame, selected_comp_frames=None):
    with open(graph_json_path) as f:
        data = json.load(f)

    original_graphs = data["original_graphs"]
    protein_names = {idx: g["name"] for idx, g in original_graphs.items()}

    residues_by_protein = {name: set() for name in protein_names.values()}

    for comp_key, comp_val in data.items():
        if comp_key == "original_graphs":
            continue
        comp_idx = comp_val["comp"]
        if selected_comp_frames:
            if comp_idx not in selected_comp_frames:
                continue
        elif comp_idx <= min_comp:
            continue
        for frame_key, frame_val in comp_val["frames"].items():
            frame_idx = int(frame_key)
            if selected_comp_frames:
                if frame_idx not in selected_comp_frames[comp_idx]:
                    continue
            elif frame_idx <= min_frame:
                continue
            for edge in frame_val["nodes"]:
                for protein_idx_str, node in zip(protein_names.keys(), edge):
                    chain, resname, resnum = node.split(":")
                    resnum = int(re.sub(r"\D", "", resnum))
                    residues_by_protein[protein_names[protein_idx_str]].add(resnum)

    return residues_by_protein


def resnums_to_spec(model_num, chain, resnums):
    if not resnums:
        return None
    nums = ",".join(str(n) for n in sorted(resnums))
    return f"#{model_num}/{chain}:{nums}"


def main():
    residues_by_protein = load_highlight_residues(
        GRAPH_JSON, MIN_COMP, MIN_FRAME, selected_comp_frames=SELECTED_COMP_FRAMES
    )
    if SELECTED_COMP_FRAMES:
        print(f"Residuos selecionados (selecao explicita comp/frame: {SELECTED_COMP_FRAMES}):")
    else:
        print("Residuos selecionados (comp>%d, frame>%d):" % (MIN_COMP, MIN_FRAME))
    for name, resnums in residues_by_protein.items():
        print(f"  {name}: {len(resnums)} residuos -> {sorted(resnums)}")

    protein_names = list(residues_by_protein.keys())
    name1 = next(n for n in protein_names if n.lower().startswith(STRUCT1_ID))
    name2 = next(n for n in protein_names if n.lower().startswith(STRUCT2_ID))

    struct1_path = f"{MHC_COMPLEX_DIR}/{STRUCT1_ID}_mhc_complex.pdb"
    struct2_path = f"{MHC_COMPLEX_DIR}/{STRUCT2_ID}_mhc_complex.pdb"

    mhc_chain1 = find_mhc_chain(STRUCT1_ID, struct1_path, MHC_ONLY_DIR)
    mhc_chain2 = find_mhc_chain(STRUCT2_ID, struct2_path, MHC_ONLY_DIR)
    print(f"Cadeia MHC no 5_mhc_complex: {STRUCT1_ID}={mhc_chain1}, {STRUCT2_ID}={mhc_chain2}")

    mapped_class1 = get_mapped_class(STRUCT1_ID, STEP9_ANNOTATIONS_CSV)
    mapped_class2 = get_mapped_class(STRUCT2_ID, STEP9_ANNOTATIONS_CSV)
    struct1_color = COLOR_CLASS.get(mapped_class1, FALLBACK_COLOR)
    struct2_color = COLOR_CLASS.get(mapped_class2, FALLBACK_COLOR)
    print(f"Cor {STRUCT1_ID} -> mapped_class={mapped_class1} -> {struct1_color}")
    print(f"Cor {STRUCT2_ID} -> mapped_class={mapped_class2} -> {struct2_color}")

    run(session, f"open {struct1_path}")  # noqa: F821
    run(session, f"open {struct2_path}")  # noqa: F821

    model1, model2 = "#1", "#2"

    run(session, "set bgcolor white")
    run(session, "light soft")
    run(session, "graphics silhouettes false")

    run(session, f"cartoon {model1} {model2}")
    run(
        session,
        "cartoon style protein modeHelix default arrows true "
        f"width {CARTOON_WIDTH} thickness {CARTOON_THICKNESS}",
    )
    run(session, "cartoon suppressBackboneDisplay false")
    run(session, f"color {model1} {struct1_color}")
    run(session, f"color {model2} {struct2_color}")
    run(session, f"transparency {model1} {model2} {CARTOON_TRANSPARENCY_BG_PCT} cartoons")

    run(session, f"hide {model1} {model2} atoms")

    lig_chain1 = find_ligand_chain(struct1_path, mhc_chain1)
    lig_chain2 = find_ligand_chain(struct2_path, mhc_chain2)
    for model_num, lig_chain in ((1, lig_chain1), (2, lig_chain2)):
        if lig_chain is None:
            continue
        lig_spec = f"#{model_num}/{lig_chain}"
        run(session, f"show {lig_spec} atoms")
        run(session, f"style {lig_spec} sphere")
        run(session, f"size {lig_spec} atomRadius {LIGAND_ATOM_RADIUS_OFFSET}")
        run(session, f"color {lig_spec} {LIGAND_COLOR}")
        run(session, f"transparency {lig_spec} {LIGAND_TRANSPARENCY_PCT} target a")

    binder_chains1 = find_binder_chains(struct1_path, mhc_chain1, lig_chain1)
    binder_chains2 = find_binder_chains(struct2_path, mhc_chain2, lig_chain2)
    binder_specs = [f"#{n}/{c}" for n, chains in ((1, binder_chains1), (2, binder_chains2)) for c in chains]
    if binder_specs:
        binder_spec = " ".join(binder_specs)
        print(f"Binder detectado: {binder_spec} (SHOW_BINDER={SHOW_BINDER})")
        if not SHOW_BINDER:
            run(session, f"hide {binder_spec} cartoons")
    else:
        print("Nenhum binder detectado nesse par.")

    spec1 = resnums_to_spec(1, mhc_chain1, residues_by_protein[name1])
    spec2 = resnums_to_spec(2, mhc_chain2, residues_by_protein[name2])

    for spec in (spec1, spec2):
        if spec is None:
            continue
        run(session, f"transparency {spec} {CARTOON_TRANSPARENCY_HIGHLIGHT_PCT} cartoons")
        run(session, f"select {spec}")
        run(session, "show sel atoms")
        run(session, "style sel stick")
        run(session, "transparency sel 0 atoms")
        run(session, "color sel byhetero")
        run(session, f"label sel residues height {LABEL_HEIGHT}")

    run(session, "select clear")

    saved_matrix = SAVED_VIEWS.get(ACTIVE_VIEW)
    if saved_matrix:
        run(session, f"view matrix camera {saved_matrix}")
    else:
        run(session, "view orient")

    os.makedirs(RENDER_DIR, exist_ok=True)
    run(
        session,
        f"save {RENDER_DIR}/{RENDER_NAME}.png "
        f"width {SAVE_WIDTH} height {SAVE_HEIGHT} supersample {SAVE_SUPERSAMPLE}",
    )
    print(f"Salvo em {RENDER_DIR}/{RENDER_NAME}.png")

    run(session, "close session")


main()
