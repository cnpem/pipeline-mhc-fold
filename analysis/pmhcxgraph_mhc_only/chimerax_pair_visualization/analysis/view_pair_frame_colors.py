"""
ChimeraX script (ANALISE): visualiza os contatos do grafo pairwise
MHCXGraph entre duas estruturas, sobre as respectivas estruturas completas
(5_mhc_complex) -- mas em vez de destacar tudo com a mesma cor (como
view_pair_contacts.py), aqui cada combinacao (componente, frame) que passa
no filtro MIN_COMP/MIN_FRAME recebe uma COR DIFERENTE, pra visualizar de
onde vem cada contato.

Como rodar:
  ChimeraX --script view_pair_frame_colors.py
  (ou dentro do ChimeraX: open view_pair_frame_colors.py)

Script separado (nao e o mesmo que view_pair_contacts.py, que fica na pasta
acima) porque o objetivo aqui e analise por componente/frame, nao so
visualizacao dos contatos conservados. Funcoes auxiliares duplicadas de
proposito (convencao do projeto: scripts de analise nao importam uns dos
outros).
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

STRUCT1_ID = "24st"
STRUCT2_ID = "4pja"

GRAPH_JSON = (
    "/home/rocio.maidana/Documents/pMHCfold/version6/analysis/pmhcxgraph_mhc_only/"
    "output-pairwise-representatives/PAIRWISE/24ST_HLA-B_vs_4PJA_MR1/"
    "graph_representatives-pairwise_24ST_HLA-B_4PJA_MR1.json"
)

# filtro generico comp > MIN_COMP e frame > MIN_FRAME (0-based, igual ao
# json) -- cada (comp, frame) que sobra vira um grupo com cor propria.
MIN_COMP = 0
MIN_FRAME = 0

# Cadeia da MHC no mhc_only/json (sempre "A" nesse dataset) -- fallback se
# find_mhc_chain nao achar o mhc_only ou nao bater com nenhuma cadeia.
MHC_CHAIN = "A"

CARTOON_TRANSPARENCY_BG_PCT = 85  # residuos NAO destacados
CARTOON_TRANSPARENCY_HIGHLIGHT_PCT = 0  # residuos destacados (qualquer grupo)

LIGAND_COLOR = "grey"
LIGAND_ATOM_RADIUS_OFFSET = -0.5
LIGAND_TRANSPARENCY_PCT = 70
LIGAND_MAX_RESIDUES = 30

SHOW_BINDER = True

# cores fixas por mapped_class, mesma paleta de COLOR_CLASS do projeto (ver
# plot_scatter_universal.py) -- usada so pro cartoon base de cada estrutura.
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

# paleta qualitativa pros grupos (comp, frame) -- Okabe-Ito (colorblind-safe)
# + Category10, ciclica se tiver mais grupos que cores.
FRAME_COLOR_PALETTE = [
    "#E69F00", "#56B4E9", "#009E73", "#D55E00", "#CC79A7",
    "#0072B2", "#F0E442", "#999999",
    "#1f77b4", "#ff7f0e", "#2ca02c", "#d62728", "#9467bd",
]

CARTOON_WIDTH = 2.5
CARTOON_THICKNESS = 1

LABEL_HEIGHT = 1.0

RENDER_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "renders")
SAVE_WIDTH = 4000
SAVE_HEIGHT = 3200
SAVE_SUPERSAMPLE = 4

# mesma orientacao usada em view_pair_contacts.py (decisao do usuario:
# todos os pares usam essa mesma referencia por enquanto)
SAVED_VIEWS = {
    "1T7V_1W0V": (
        "0.95664,0.2843,0.063278,9.9418,"
        "0.27127,-0.9488,0.16185,24.373,"
        "0.10605,-0.13767,-0.98479,-126.85"
    ),
}
ACTIVE_VIEW = "1T7V_1W0V"

# ============================ FIM CONFIG =================================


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
    """Ver nota em view_pair_contacts.py: NAO usar a coluna 'chain' do csv
    (nao confiavel, ex: 24ST). Aqui por identidade de sequencia contra o
    mhc_only (sempre cadeia A)."""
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


def get_mapped_class(struct_id, csv_path):
    row = get_annotation_row(struct_id, csv_path)
    return row["mapped_class"] if row else None


def load_comp_frame_groups(graph_json_path, min_comp, min_frame):
    """Le o grafo pairwise e retorna {(comp, frame): {protein_name:
    set(resnum)}} pra cada combinacao que passa em comp > min_comp e
    frame > min_frame."""
    with open(graph_json_path) as f:
        data = json.load(f)

    original_graphs = data["original_graphs"]
    protein_names = {idx: g["name"] for idx, g in original_graphs.items()}

    groups = {}
    for comp_key, comp_val in data.items():
        if comp_key == "original_graphs":
            continue
        comp_idx = comp_val["comp"]
        if comp_idx <= min_comp:
            continue
        for frame_key, frame_val in comp_val["frames"].items():
            frame_idx = int(frame_key)
            if frame_idx <= min_frame:
                continue
            residues_by_protein = {name: set() for name in protein_names.values()}
            for edge in frame_val["nodes"]:
                for protein_idx_str, node in zip(protein_names.keys(), edge):
                    _, _, resnum = node.split(":")
                    resnum = int(re.sub(r"\D", "", resnum))
                    residues_by_protein[protein_names[protein_idx_str]].add(resnum)
            groups[(comp_idx, frame_idx)] = residues_by_protein

    return groups


def resnums_to_spec(model_num, chain, resnums):
    if not resnums:
        return None
    nums = ",".join(str(n) for n in sorted(resnums))
    return f"#{model_num}/{chain}:{nums}"


def main():
    groups = load_comp_frame_groups(GRAPH_JSON, MIN_COMP, MIN_FRAME)
    print(f"Grupos (comp>{MIN_COMP}, frame>{MIN_FRAME}): {sorted(groups.keys())}")
    if not groups:
        print(
            "AVISO: nenhum (comp, frame) passou no filtro -- confira "
            "MIN_COMP/MIN_FRAME contra os comps/frames que existem de fato "
            "nesse GRAPH_JSON (ver print acima, ou inspecionar o json)."
        )

    struct1_path = f"{MHC_COMPLEX_DIR}/{STRUCT1_ID}_mhc_complex.pdb"
    struct2_path = f"{MHC_COMPLEX_DIR}/{STRUCT2_ID}_mhc_complex.pdb"

    mhc_chain1 = find_mhc_chain(STRUCT1_ID, struct1_path, MHC_ONLY_DIR)
    mhc_chain2 = find_mhc_chain(STRUCT2_ID, struct2_path, MHC_ONLY_DIR)
    print(f"Cadeia MHC no 5_mhc_complex: {STRUCT1_ID}={mhc_chain1}, {STRUCT2_ID}={mhc_chain2}")

    mapped_class1 = get_mapped_class(STRUCT1_ID, STEP9_ANNOTATIONS_CSV)
    mapped_class2 = get_mapped_class(STRUCT2_ID, STEP9_ANNOTATIONS_CSV)
    struct1_color = COLOR_CLASS.get(mapped_class1, FALLBACK_COLOR)
    struct2_color = COLOR_CLASS.get(mapped_class2, FALLBACK_COLOR)
    print(f"Cor base {STRUCT1_ID} -> mapped_class={mapped_class1} -> {struct1_color}")
    print(f"Cor base {STRUCT2_ID} -> mapped_class={mapped_class2} -> {struct2_color}")

    run(session, f"open {struct1_path}")  # noqa: F821 -- session e global do ChimeraX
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

    # ligante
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

    # binder
    binder_chains1 = find_binder_chains(struct1_path, mhc_chain1, lig_chain1)
    binder_chains2 = find_binder_chains(struct2_path, mhc_chain2, lig_chain2)
    binder_specs = [f"#{n}/{c}" for n, chains in ((1, binder_chains1), (2, binder_chains2)) for c in chains]
    if binder_specs:
        binder_spec = " ".join(binder_specs)
        print(f"Binder detectado: {binder_spec} (SHOW_BINDER={SHOW_BINDER})")
        if not SHOW_BINDER:
            run(session, f"hide {binder_spec} cartoons")
        run(session, f"alias binderon show {binder_spec} cartoons")
        run(session, f"alias binderoff hide {binder_spec} cartoons")
        print("Digite 'binderon' / 'binderoff' pra mostrar/esconder o binder.")
    else:
        print("Nenhum binder detectado nesse par.")

    # residuos de cada (comp, frame) -- uma cor por grupo
    name_to_model = {}
    protein_names_seen = set()
    for group in groups.values():
        protein_names_seen.update(group.keys())
    name1 = next((n for n in protein_names_seen if n.lower().startswith(STRUCT1_ID)), None)
    name2 = next((n for n in protein_names_seen if n.lower().startswith(STRUCT2_ID)), None)
    if name1:
        name_to_model[name1] = (1, mhc_chain1)
    if name2:
        name_to_model[name2] = (2, mhc_chain2)

    all_highlight_specs = []
    legend = []
    for i, (comp_frame, group) in enumerate(sorted(groups.items())):
        color = FRAME_COLOR_PALETTE[i % len(FRAME_COLOR_PALETTE)]
        comp_idx, frame_idx = comp_frame
        legend.append((comp_idx, frame_idx, color))
        for protein_name, resnums in group.items():
            if protein_name not in name_to_model:
                continue
            model_num, chain = name_to_model[protein_name]
            spec = resnums_to_spec(model_num, chain, resnums)
            if spec is None:
                continue
            all_highlight_specs.append(spec)
            run(session, f"transparency {spec} {CARTOON_TRANSPARENCY_HIGHLIGHT_PCT} cartoons")
            run(session, f"select {spec}")
            run(session, "show sel atoms")
            run(session, "style sel stick")
            run(session, "transparency sel 0 atoms")
            run(session, f"color sel {color}")  # carbono = cor do grupo (comp,frame)
            run(session, "color sel byhetero")  # heteroatomos (O/N/S...) mantem cor do elemento
            run(session, f"label sel residues height {LABEL_HEIGHT}")

    run(session, "select clear")

    print("Legenda comp/frame -> cor:")
    for comp_idx, frame_idx, color in legend:
        print(f"  comp{comp_idx} frame{frame_idx} -> {color}")

    highlight_spec = " ".join(all_highlight_specs)
    if highlight_spec:
        run(session, f"alias labelson label {highlight_spec} residues height {LABEL_HEIGHT}")
        run(session, f"alias labelsoff ~label {highlight_spec}")
        print("Digite 'labelson' / 'labelsoff' pra ligar/desligar so a legenda dos residuos destacados.")

    os.makedirs(RENDER_DIR, exist_ok=True)
    run(
        session,
        f"alias savehi save {RENDER_DIR}/$1.png "
        f"width {SAVE_WIDTH} height {SAVE_HEIGHT} supersample {SAVE_SUPERSAMPLE}",
    )
    print(f"Pronto -- digite 'savehi <nome>' pra salvar em {RENDER_DIR}/<nome>.png")

    run(session, "alias getview view matrix")
    print("Depois de ajustar a orientacao na mao, digite 'getview' -- copia a "
          "primeira linha ('view matrix camera ...') que aparecer no Log, "
          "adiciona uma entrada nova em SAVED_VIEWS e aponta ACTIVE_VIEW pra ela.")

    # =========================== ORIENTAÇÃO ==============================
    saved_matrix = SAVED_VIEWS.get(ACTIVE_VIEW)
    if saved_matrix:
        run(session, f"view matrix camera {saved_matrix}")
    else:
        run(session, "view orient")
    # ======================================================================


main()
