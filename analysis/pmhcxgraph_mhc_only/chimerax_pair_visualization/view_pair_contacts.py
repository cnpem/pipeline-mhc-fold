"""
ChimeraX script: visualiza os contatos conservados (comp > 0, frame > 0) do
grafo pairwise MHCXGraph entre duas estruturas, sobre as respectivas
estruturas completas (5_mhc_complex).

Como rodar:
  ChimeraX --script view_pair_contacts.py
  (ou dentro do ChimeraX: open view_pair_contacts.py)

Edite a seção CONFIG abaixo pra trocar o par de estruturas / json / cores /
orientação. A seção ORIENTAÇÃO no final é o lugar pra mexer no `view`/`turn`.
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

STRUCT1_ID = "9d74"
STRUCT2_ID = "9oht"

GRAPH_JSON = (
    "/home/rocio.maidana/Documents/pMHCfold/version6/analysis/pmhcxgraph_mhc_only/"
    "output-pairwise-representatives/PAIRWISE/9D74_HLA-B_vs_9OHT_CD1c/"
    "graph_representatives-pairwise_9D74_HLA-B_9OHT_CD1c.json"
)

# Cadeia da MHC no arquivo mhc_only/no json do grafo pairwise (residuos do
# json sao sempre "A:RES:NUM", isso e fixo -- mhc_only e sempre so a cadeia A
# em todo o dataset). A cadeia da MHC no 5_mhc_complex pode ser OUTRA LETRA
# (ex: 24ST tem a MHC de fato na cadeia A, mas B e C sao TCR alfa/beta -- a
# coluna "chain" do step9_annotations.csv NAO e confiavel pra descobrir isso,
# da errado nesse caso). Por isso a cadeia MHC no 5_mhc_complex e resolvida
# por identidade de sequencia contra o mhc_only via find_mhc_chain() (ver
# main()) -- MHC_CHAIN aqui e so o fallback se isso falhar.
MHC_CHAIN = "A"

# comp > MIN_COMP e frame > MIN_FRAME (0-based, igual ao json) -- exclui o
# componente 0 (maior componente comum) e o frame 0 (mapeamento primario) de
# cada componente restante. So usado quando SELECTED_COMP_FRAMES abaixo esta
# vazio -- ver esse tambem.
MIN_COMP = 0
MIN_FRAME = 0

# selecao explicita de (componente, frames) em vez do filtro generico
# comp>MIN_COMP/frame>MIN_FRAME acima -- comp -> lista de frames (0-based,
# igual ao json). Se nao-vazio, tem prioridade sobre MIN_COMP/MIN_FRAME.
# Par atual (9D74_HLA-B vs 9OHT_CD1c, 2026-09-24): vazio de proposito -- usa
# o filtro generico MIN_COMP/MIN_FRAME abaixo (comp>0, frame>0, todos).
# Par exploratorio: motivado pelo achado do screening do pmhcxgraph
# (9OHT_CD1c elegeu 9D74_HLA-B como melhor cobertura contra o pool
# HLA_Class_Ia) e pela analise de frequencia de contato TCR (fora do
# pmhcxgraph, ver ../../contatos/), que achou CD1c o gene CD1 com o hotspot
# de contato TCR mais parecido ao de HLA-A/HLA-B. Nenhum dos dois lados tem
# TCR aqui (9OHT: sem binder; 9D74: binder e um Fab B1.23.2, nao TCR) -- essa
# visualizacao e sobre a similaridade estrutural do grafo pairwise em si, nao
# sobre contato com TCR.
SELECTED_COMP_FRAMES = {}

CARTOON_TRANSPARENCY_BG_PCT = 85  # residuos NAO destacados (bem mais transparente)
CARTOON_TRANSPARENCY_HIGHLIGHT_PCT = 0  # residuos destacados -- nao devem ser transparentes

# ligante (peptideo real, tipo 1W0V/5VGD, ou heteroatomo pequeno tipo o PEG
# P6G de 1T7V) -- cadeias diferentes da MHC mas GRANDES (ex: TfR ligado ao
# HFE em 1DE4, 756 residuos) NAO contam como ligante, ficam so no cartoon
# padrao da estrutura
LIGAND_COLOR = "grey"
LIGAND_ATOM_RADIUS_OFFSET = -0.5
LIGAND_TRANSPARENCY_PCT = 70
LIGAND_MAX_RESIDUES = 30  # acima disso e binder (TCR/anticorpo/receptor), nao ligante

# binder (ex: TfR em 1DE4, TCR/anticorpo em outras estruturas) -- cadeia(s)
# ATOM que nao sao MHC nem ligante. SHOW_BINDER controla se comeca visivel;
# de qualquer forma o alias binderon/binderoff (ver main()) deixa ligar/
# desligar depois, se a estrutura tiver binder.
SHOW_BINDER = True

# cores fixas por mapped_class, mesma paleta de COLOR_CLASS usada em todo o
# projeto (plot_scatter_universal.py e as analises de helice/cavidade) --
# duplicada localmente aqui por convencao (scripts de analise nao importam
# uns dos outros no projeto). Cor de cada estrutura e resolvida automatica
# pelo mapped_class dela em STEP9_ANNOTATIONS_CSV.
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

LABEL_HEIGHT = 1.0  # default do ChimeraX e 0.7

# comando "savehi <nome>" (sem extensao) salva um png em alta resolucao aqui
RENDER_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "renders")
SAVE_WIDTH = 4000
SAVE_HEIGHT = 3200
SAVE_SUPERSAMPLE = 4

# orientacoes salvas via 'getview' (ver ORIENTACAO no final do main()) --
# adicione uma entrada nova por par analisado, sem apagar as antigas, e troque
# so o ACTIVE_VIEW pra escolher qual aplicar.
SAVED_VIEWS = {
    "1T7V_1W0V": (
        "0.95664,0.2843,0.063278,9.9418,"
        "0.27127,-0.9488,0.16185,24.373,"
        "0.10605,-0.13767,-0.98479,-126.85"
    ),
    "3OX8_6V7Y": (
        "0.95137,0.27707,0.13457,21.72,"
        "0.26213,-0.9577,0.11872,17.584,"
        "0.16177,-0.077678,-0.98377,-126.67"
    ),
}

# chave de SAVED_VIEWS a aplicar agora -- None (ou chave inexistente) usa a
# orientacao automatica do ChimeraX (equivalente a 'view orient').
# Decisao do usuario, 2026-09-08: a partir de agora TODOS os pares usam a
# orientacao "3OX8_6V7Y" (ajustada na mao pelo usuario via getview pro par
# HLA-A_CD1d) como camera compartilhada -- substitui "1T7V_1W0V", que era a
# compartilhada ate entao. "1T7V_1W0V" fica mantida em SAVED_VIEWS so por
# referencia historica.
ACTIVE_VIEW = "3OX8_6V7Y"

# ============================ FIM CONFIG =================================


def find_ligand_chain(pdb_path, mhc_chain, max_residues=LIGAND_MAX_RESIDUES):
    """Acha a cadeia do ligante (ATOM ou HETATM) diferente da cadeia da MHC,
    escaneando o pdb diretamente. Cobre tanto peptideo real (1W0V/5VGD, ATOM)
    quanto ligante tipo PEG (1T7V, HETATM). Ignora cadeias grandes (binder
    tipo TCR/anticorpo/receptor, ex: TfR em 1DE4) -- so conta como ligante se
    tiver ate max_residues residuos. Retorna None se nao achar nenhuma."""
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
    """Cadeias ATOM diferentes da MHC e do ligante -- ex: TfR (1DE4), TCR,
    anticorpo. Cadeias HETATM (ex: PEG) nunca contam como binder."""
    chains = set()
    with open(pdb_path) as f:
        for line in f:
            if line.startswith("ATOM"):
                chain = line[21]
                if chain and chain != mhc_chain and chain != ligand_chain:
                    chains.add(chain)
    return sorted(chains)


def get_annotation_row(struct_id, csv_path):
    """Le STEP9_ANNOTATIONS_CSV e retorna a linha (dict) do pdb_id dado
    (case-insensitive). Uma linha por estrutura no csv (confirmado, sem
    pdb_id duplicado). None se nao achar."""
    with open(csv_path, newline="") as f:
        for row in csv.DictReader(f):
            if row["pdb_id"].lower() == struct_id.lower():
                return row
    return None


def load_ca_residues(pdb_path, chain=None):
    """{cadeia: {resnum: resname}} pros atomos CA do pdb. Se chain for dado,
    retorna so o dict dessa cadeia (vazio se nao existir)."""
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
    """Acha a cadeia da MHC no 5_mhc_complex por identidade de sequencia (via
    CA: mesmo resnum + mesmo resname) contra o arquivo mhc_only (sempre
    cadeia A) -- mais confiavel que a coluna 'chain' do step9_annotations.csv,
    que pode nao bater com a numeracao/letra final do 5_mhc_complex (ex:
    24ST: csv diz 'C', mas a MHC de fato e a cadeia A -- B e C sao TCR
    alfa/beta). Cai no default se o mhc_only nao for achado ou nao bater com
    nenhuma cadeia do complexo."""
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
    """mapped_class da linha do pdb_id no csv. None se nao achar."""
    row = get_annotation_row(struct_id, csv_path)
    return row["mapped_class"] if row else None


def load_highlight_residues(graph_json_path, min_comp, min_frame, selected_comp_frames=None):
    """Le o grafo pairwise e retorna {protein_name: set(resnum)} pros nos
    destacados. Se selected_comp_frames (dict comp -> lista de frames) for
    passado e nao-vazio, usa selecao explicita (so esses comp/frame exatos);
    senao usa o filtro generico comp > min_comp e frame > min_frame."""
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

    # protein_names no json seguem a ordem "0"->STRUCT1, "1"->STRUCT2
    # (checado manualmente pro par 1T7V_ZAG vs 1W0V_HLA-B; se trocar o json
    # confirme original_graphs["0"]["name"] / ["1"]["name"]).
    protein_names = list(residues_by_protein.keys())
    name1 = next(n for n in protein_names if n.lower().startswith(STRUCT1_ID))
    name2 = next(n for n in protein_names if n.lower().startswith(STRUCT2_ID))

    struct1_path = f"{MHC_COMPLEX_DIR}/{STRUCT1_ID}_mhc_complex.pdb"
    struct2_path = f"{MHC_COMPLEX_DIR}/{STRUCT2_ID}_mhc_complex.pdb"

    # cadeia da MHC no 5_mhc_complex -- resolvida por identidade de sequencia
    # contra o mhc_only, NAO assumir "A" nem usar a coluna do csv (ex: 24ST
    # tem a MHC de fato na cadeia A, nao C -- ver find_mhc_chain)
    mhc_chain1 = find_mhc_chain(STRUCT1_ID, struct1_path, MHC_ONLY_DIR)
    mhc_chain2 = find_mhc_chain(STRUCT2_ID, struct2_path, MHC_ONLY_DIR)
    print(f"Cadeia MHC no 5_mhc_complex: {STRUCT1_ID}={mhc_chain1}, {STRUCT2_ID}={mhc_chain2}")

    # cor de cada estrutura pela paleta fixa do projeto (COLOR_CLASS), pelo
    # mapped_class dela no step9_annotations.csv
    mapped_class1 = get_mapped_class(STRUCT1_ID, STEP9_ANNOTATIONS_CSV)
    mapped_class2 = get_mapped_class(STRUCT2_ID, STEP9_ANNOTATIONS_CSV)
    struct1_color = COLOR_CLASS.get(mapped_class1, FALLBACK_COLOR)
    struct2_color = COLOR_CLASS.get(mapped_class2, FALLBACK_COLOR)
    print(f"Cor {STRUCT1_ID} -> mapped_class={mapped_class1} -> {struct1_color}")
    print(f"Cor {STRUCT2_ID} -> mapped_class={mapped_class2} -> {struct2_color}")

    run(session, f"open {struct1_path}")  # noqa: F821 -- session e global do ChimeraX
    run(session, f"open {struct2_path}")  # noqa: F821

    model1, model2 = "#1", "#2"

    # estilo geral da cena
    run(session, "set bgcolor white")
    run(session, "light soft")
    run(session, "graphics silhouettes false")

    # cor base de cada estrutura, cartoon completo, bem transparente por
    # padrao (residuos nao destacados)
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

    # esconde TODOS os atomos (inclusive ligantes/ions/hetero que o ChimeraX
    # mostra como stick por padrao ao abrir) -- so os residuos selecionados
    # abaixo voltam a aparecer
    run(session, f"hide {model1} {model2} atoms")

    # ligante: esferas pequenas, cinza, parcialmente transparente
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

    # binder (ex: TfR em 1DE4) -- visivel ou nao de acordo com SHOW_BINDER, e
    # com alias binderon/binderoff pra ligar/desligar depois, se existir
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

    # sticks dos residuos destacados, opacos, coloridos por heteroatomo -- e
    # cartoon por baixo deles menos transparente que o resto da estrutura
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
        run(session, f"label sel residues height {LABEL_HEIGHT}")  # legenda com codigo de 3 letras + numero

    run(session, "select clear")

    # alias "labelson"/"labelsoff" -- liga/desliga so a legenda dos residuos
    # destacados (comp>0, frame>0), sem mexer em mais nada
    highlight_spec = " ".join(spec for spec in (spec1, spec2) if spec is not None)
    if highlight_spec:
        run(session, f"alias labelson label {highlight_spec} residues height {LABEL_HEIGHT}")
        run(session, f"alias labelsoff ~label {highlight_spec}")
        print("Digite 'labelson' / 'labelsoff' pra ligar/desligar so a legenda dos residuos destacados.")

    # comando "savehi <nome>" -- digite so o nome (sem extensao/caminho) que
    # salva um png em alta resolucao em RENDER_DIR
    os.makedirs(RENDER_DIR, exist_ok=True)
    run(
        session,
        f"alias savehi save {RENDER_DIR}/$1.png "
        f"width {SAVE_WIDTH} height {SAVE_HEIGHT} supersample {SAVE_SUPERSAMPLE}",
    )
    print(f"Pronto -- digite 'savehi <nome>' pra salvar em {RENDER_DIR}/<nome>.png")

    # comando "getview" -- depois de mexer na orientacao na mao (arrastando o
    # mouse), digite isso pra imprimir no Log a matriz da camera atual, pronta
    # pra copiar/colar num "view matrix camera ..." e reaplicar em outra
    # estrutura (ver secao ORIENTACAO abaixo)
    run(session, "alias getview view matrix")
    print("Depois de ajustar a orientacao na mao, digite 'getview' -- copia a "
          "primeira linha ('view matrix camera ...') que aparecer no Log, "
          "adiciona uma entrada nova em SAVED_VIEWS (com uma chave descritiva "
          "do par) e aponta ACTIVE_VIEW pra ela.")

    # =========================== ORIENTAÇÃO ==============================
    # Aplica a orientacao salva em SAVED_VIEWS[ACTIVE_VIEW] (ver CONFIG no
    # topo). Sem entrada valida, cai no orient automatico do ChimeraX.
    saved_matrix = SAVED_VIEWS.get(ACTIVE_VIEW)
    if saved_matrix:
        run(session, f"view matrix camera {saved_matrix}")
    else:
        run(session, "view orient")
    # ======================================================================


main()
