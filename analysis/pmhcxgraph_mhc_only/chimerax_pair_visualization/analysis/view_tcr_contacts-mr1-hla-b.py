"""
ChimeraX script (ANALISE): igual a view_pair_frame_colors.py (residuos
destacados coloridos por grupo comp/frame), mas ADICIONA linhas tracejadas
(distance monitors do ChimeraX) entre os atomos exatos que fazem contato
all-atom (<= CUTOFF_A) entre cada residuo destacado e o binder/TCR daquela
mesma estrutura -- so desenha quando ha contato de verdade, nao um por
residuo destacado.

Como rodar:
  ChimeraX --script view_tcr_contacts.py
  (ou dentro do ChimeraX: open view_tcr_contacts.py)

Reusa a logica de deteccao de contato de check_tcr_contacts.py (mesma pasta),
so que aqui alem de reportar a distancia, tambem desenha ela na cena via
`distance atom1 atom2`. Funcoes duplicadas de proposito (convencao do
projeto: scripts de analise nao importam uns dos outros).
"""

import csv
import json
import math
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

MIN_COMP = 0
MIN_FRAME = 0

MHC_CHAIN = "A"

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

FRAME_COLOR_PALETTE = [
    "#E69F00", "#56B4E9", "#009E73", "#D55E00", "#CC79A7",
    "#0072B2", "#F0E442", "#999999",
    "#1f77b4", "#ff7f0e", "#2ca02c", "#d62728", "#9467bd",
]

CARTOON_WIDTH = 2.5
CARTOON_THICKNESS = 1

LABEL_HEIGHT = 1.0  # so residuos EM CONTATO com o TCR tem label (destacado + residuo do TCR)

# contato all-atom entre residuo destacado e o binder/TCR da mesma estrutura
CUTOFF_A = 5.0
CONTACT_LINE_COLOR = "black"
CONTACT_LINE_RADIUS = 0.06
CONTACT_LINE_DASHES = 8

RENDER_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "renders")
SAVE_WIDTH = 4000
SAVE_HEIGHT = 3200
SAVE_SUPERSAMPLE = 4

SAVED_VIEWS = {
    "1T7V_1W0V": (
        "0.95664,0.2843,0.063278,9.9418,"
        "0.27127,-0.9488,0.16185,24.373,"
        "0.10605,-0.13767,-0.98479,-126.85"
    ),
}
ACTIVE_VIEW = "1T7V_1W0V"

# ============================ FIM CONFIG =================================


def parse_atoms(pdb_path):
    atoms = []
    with open(pdb_path) as f:
        for line in f:
            if line.startswith("ATOM") or line.startswith("HETATM"):
                atoms.append({
                    "chain": line[21],
                    "resnum": int(line[22:26]),
                    "resname": line[17:20].strip(),
                    "atom": line[12:16].strip(),
                    "xyz": (float(line[30:38]), float(line[38:46]), float(line[46:54])),
                })
    return atoms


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


def dist3(a, b):
    return math.sqrt((a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2 + (a[2] - b[2]) ** 2)


def closest_atom_pair(atoms, chain, resnum, target_chains, cutoff):
    """Par de atomos (residuo destacado, atomo do binder) com menor distancia,
    se <= cutoff. Retorna None se nao houver contato dentro do cutoff."""
    res_atoms = [a for a in atoms if a["chain"] == chain and a["resnum"] == resnum]
    target_atoms = [a for a in atoms if a["chain"] in target_chains]
    best = None
    best_d = float("inf")
    for ra in res_atoms:
        for ta in target_atoms:
            d = dist3(ra["xyz"], ta["xyz"])
            if d < best_d:
                best_d = d
                best = (ra, ta, d)
    if best is None or best_d > cutoff:
        return None
    return best


def main():
    groups = load_comp_frame_groups(GRAPH_JSON, MIN_COMP, MIN_FRAME)
    print(f"Grupos (comp>{MIN_COMP}, frame>{MIN_FRAME}): {sorted(groups.keys())}")

    struct1_path = f"{MHC_COMPLEX_DIR}/{STRUCT1_ID}_mhc_complex.pdb"
    struct2_path = f"{MHC_COMPLEX_DIR}/{STRUCT2_ID}_mhc_complex.pdb"

    mhc_chain1 = find_mhc_chain(STRUCT1_ID, struct1_path, MHC_ONLY_DIR)
    mhc_chain2 = find_mhc_chain(STRUCT2_ID, struct2_path, MHC_ONLY_DIR)
    print(f"Cadeia MHC no 5_mhc_complex: {STRUCT1_ID}={mhc_chain1}, {STRUCT2_ID}={mhc_chain2}")

    mapped_class1 = get_mapped_class(STRUCT1_ID, STEP9_ANNOTATIONS_CSV)
    mapped_class2 = get_mapped_class(STRUCT2_ID, STEP9_ANNOTATIONS_CSV)
    struct1_color = COLOR_CLASS.get(mapped_class1, FALLBACK_COLOR)
    struct2_color = COLOR_CLASS.get(mapped_class2, FALLBACK_COLOR)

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
        if not SHOW_BINDER:
            run(session, f"hide {binder_spec} cartoons")
        run(session, f"alias binderon show {binder_spec} cartoons")
        run(session, f"alias binderoff hide {binder_spec} cartoons")

    # residuos destacados, uma cor por (comp, frame)
    protein_names_seen = set()
    for group in groups.values():
        protein_names_seen.update(group.keys())
    name1 = next((n for n in protein_names_seen if n.lower().startswith(STRUCT1_ID)), None)
    name2 = next((n for n in protein_names_seen if n.lower().startswith(STRUCT2_ID)), None)
    name_to_model = {}
    if name1:
        name_to_model[name1] = (1, mhc_chain1)
    if name2:
        name_to_model[name2] = (2, mhc_chain2)

    # todos os residuos destacados ficam visiveis (stick, cor por comp/frame),
    # mas SEM LABEL nenhum por padrao -- so os que tiverem contato de verdade
    # com o TCR (loop de contatos abaixo) ganham label, em LABEL_HEIGHT.
    # (pedido do usuario, 2026-09-08: antes era so fonte menor, agora e
    # remover o label dos que nao interagem por completo.)
    no_contact_label_specs = []
    for i, (comp_frame, group) in enumerate(sorted(groups.items())):
        color = FRAME_COLOR_PALETTE[i % len(FRAME_COLOR_PALETTE)]
        for protein_name, resnums in group.items():
            if protein_name not in name_to_model:
                continue
            model_num, chain = name_to_model[protein_name]
            spec = resnums_to_spec(model_num, chain, resnums)
            if spec is None:
                continue
            no_contact_label_specs.append(spec)
            run(session, f"transparency {spec} {CARTOON_TRANSPARENCY_HIGHLIGHT_PCT} cartoons")
            run(session, f"select {spec}")
            run(session, "show sel atoms")
            run(session, "style sel stick")
            run(session, "transparency sel 0 atoms")
            run(session, f"color sel {color}")
            run(session, "color sel byhetero")
    run(session, "select clear")

    # linhas tracejadas so entre quem tem contato de verdade (<= CUTOFF_A) --
    # residuo destacado COM contato tem o label reaumentado pra LABEL_HEIGHT
    # (comeca pequeno, LABEL_HEIGHT_NO_CONTACT, no loop anterior); residuo do
    # TCR em contato tambem entra com LABEL_HEIGHT (nunca teve label pequeno).
    contacts_drawn = []
    contact_label_specs = []
    for struct_id, model_num, mhc_chain, binder_chains, pdb_path, protein_name in (
        (STRUCT1_ID, 1, mhc_chain1, binder_chains1, struct1_path, name1),
        (STRUCT2_ID, 2, mhc_chain2, binder_chains2, struct2_path, name2),
    ):
        if not binder_chains or protein_name is None:
            continue
        atoms = parse_atoms(pdb_path)
        all_resnums = sorted({r for group in groups.values() for r in group.get(protein_name, set())})
        for resnum in all_resnums:
            pair = closest_atom_pair(atoms, mhc_chain, resnum, binder_chains, CUTOFF_A)
            if pair is None:
                continue
            ra, ta, d = pair
            spec1 = f"#{model_num}/{ra['chain']}:{ra['resnum']}@{ra['atom']}"
            spec2 = f"#{model_num}/{ta['chain']}:{ta['resnum']}@{ta['atom']}"
            mhc_res_spec = f"#{model_num}/{ra['chain']}:{ra['resnum']}"
            tcr_res_spec = f"#{model_num}/{ta['chain']}:{ta['resnum']}"
            # o atomo do lado do binder/TCR nunca foi mostrado (so o cartoon
            # dele fica visivel) -- sem os dois atomos exibidos o ChimeraX
            # nao desenha a linha de distancia. Mostra o residuo do TCR
            # inteiro como stick (nao so o atomo de contato), colorido por
            # heteroatomo, igual aos residuos destacados da MHC.
            run(session, f"show {spec1} atoms")
            run(session, f"show {tcr_res_spec} atoms")
            run(session, f"style {tcr_res_spec} stick")
            run(session, f"color {tcr_res_spec} byhetero")
            run(session, f"label {tcr_res_spec} residues height {LABEL_HEIGHT}")
            run(session, f"label {mhc_res_spec} residues height {LABEL_HEIGHT}")
            contact_label_specs.append(tcr_res_spec)
            contact_label_specs.append(mhc_res_spec)
            run(session, f"distance {spec1} {spec2}")
            contacts_drawn.append((struct_id, ra, ta, d, spec1, spec2))

    if contacts_drawn:
        run(
            session,
            f"distance style radius {CONTACT_LINE_RADIUS} color {CONTACT_LINE_COLOR} "
            f"dashes {CONTACT_LINE_DASHES}",
        )
        # "contactsoff" some as linhas; "contactson" redesenha todas de novo
        # (~distance apaga TODAS as distancias existentes, entao nao da pra
        # simplesmente "reexibir" -- recriar e o jeito).
        distance_cmds = "; ".join(f"distance {s1} {s2}" for _, _, _, _, s1, s2 in contacts_drawn)
        run(session, "alias contactsoff ~distance")
        run(session, f"alias contactson {distance_cmds}")
        print(f"Contatos desenhados (<= {CUTOFF_A} A):")
        for struct_id, ra, ta, d, _, _ in contacts_drawn:
            print(
                f"  {struct_id}: {ra['resname']}{ra['resnum']}@{ra['atom']} ({ra['chain']}) -- "
                f"{ta['resname']}{ta['resnum']}@{ta['atom']} ({ta['chain']}) = {d:.2f} A"
            )
        print("Digite 'contactsoff' / 'contactson' pra esconder/reexibir as linhas de contato.")
    else:
        print(f"Nenhum contato <= {CUTOFF_A} A encontrado -- nada desenhado.")

    # alias "labelson"/"labelsoff" -- liga/desliga as legendas SO dos
    # residuos que tem contato de verdade com o TCR (destacado + residuo do
    # TCR). Os destacados sem contato ficam sem label o tempo todo (pedido
    # do usuario, 2026-09-08) -- continuam visiveis como stick colorido, so
    # sem texto.
    if contact_label_specs:
        label_spec = " ".join(contact_label_specs)
        run(session, f"alias labelson label {label_spec} residues height {LABEL_HEIGHT}")
        run(session, f"alias labelsoff ~label {label_spec}")
        print("Digite 'labelson' / 'labelsoff' pra ligar/desligar as legendas dos residuos em contato com o TCR.")

    os.makedirs(RENDER_DIR, exist_ok=True)
    run(
        session,
        f"alias savehi save {RENDER_DIR}/$1.png "
        f"width {SAVE_WIDTH} height {SAVE_HEIGHT} supersample {SAVE_SUPERSAMPLE}",
    )
    print(f"Pronto -- digite 'savehi <nome>' pra salvar em {RENDER_DIR}/<nome>.png")

    run(session, "alias getview view matrix")

    # =========================== ORIENTAÇÃO ==============================
    saved_matrix = SAVED_VIEWS.get(ACTIVE_VIEW)
    if saved_matrix:
        run(session, f"view matrix camera {saved_matrix}")
    else:
        run(session, "view orient")
    # ======================================================================


main()
