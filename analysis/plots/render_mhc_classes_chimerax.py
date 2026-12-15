"""
Script ChimeraX: carrega, alinha e colore estruturas MHC por classe
funcional, para renderizacao final com PNG em alta resolucao.

Substitui a tentativa em PyMOL (render_mhc_classes.py, mesma pasta) --
decisao do usuario, 2026-09-08: nenhuma combinacao de
cartoon_cylindrical_helices/cartoon_oval_length/cartoon_oval_width no PyMOL
reproduziu fielmente o visual do ChimeraX, entao a helice e feita direto no
ChimeraX. O estilo de helice usado aqui e uma copia literal do bloco de
"version6/analysis/pmhcxgraph_mhc_only/chimerax_pair_visualization/
view_pair_contacts.py":

    cartoon style protein modeHelix default arrows true width 2.5 thickness 1

O resto da logica (lista de estruturas, mapa pdb_id -> mapped_class,
paleta COLOR_CLASS, deteccao de ligante) e adaptado do render_mhc_classes.py
(PyMOL) -- matchmaker faz o papel de cmd.align (superposicao de todas as
estruturas contra a primeira).

Como rodar (dentro do ChimeraX):
    open render_mhc_classes_chimerax.py
    # -> com AUTO_RENDER=False (default), so alinha/colore e mostra tudo
    #    junto; ajuste a orientacao da cena na mao, depois digite 'getview'
    #    (alias definido abaixo) pra imprimir a matriz da camera atual no
    #    Log
    # -> copie a linha 'view matrix camera ...' pra uma entrada nova em
    #    SAVED_VIEWS, aponte ACTIVE_VIEW pra ela, marque AUTO_RENDER=True
    open render_mhc_classes_chimerax.py
    # -> com AUTO_RENDER=True, gera um PNG por estrutura (mesma camera,
    #    uma estrutura visivel por vez) em RENDER_DIR
"""

import csv
import glob
import os
from chimerax.core.commands import run

# ============================== CONFIG ==================================

PDB_DIR = "/home/rocio.maidana/Documents/pMHCfold/version6/analysis/umap/pdbs/input"
ANNOTATIONS_CSV = "/home/rocio.maidana/Documents/pMHCfold/version6/pdb_data/filter/step9/pdb/step9_annotations.csv"
RENDER_DIR = "/home/rocio.maidana/Documents/pMHCfold/version6/analysis/umap/pdbs/mhc_grooves"

# fixo -- todos os arquivos de PDB_DIR sao step9/pdb/1_mhc_only (*_mhc_groove.pdb)
# ou step9/pdb/4_mhc_ligands (*_mhc_ligands.pdb), sempre so cadeia A pra MHC
# (confirmado por varredura de cadeias nos 13 arquivos atuais -- diferente do
# 5_mhc_complex usado em view_pair_contacts.py, onde a letra da cadeia MHC
# pode variar e precisa ser resolvida por identidade de sequencia).
MHC_CHAIN = "A"

# mesma paleta fixa do projeto (plot_scatter_universal.py e as demais
# analises de helice/cavidade/pmhcxgraph) -- duplicada localmente aqui por
# convencao (scripts de analise nao importam uns dos outros no projeto).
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
FALLBACK_COLOR = "#888888"  # usado quando nao ha classe mapeada para a estrutura

# ligante (peptideo real ou heteroatomo pequeno) -- cadeia diferente da MHC,
# mas so conta como ligante se tiver poucos residuos (nenhum dos 13 arquivos
# atuais tem binder tipo TCR/anticorpo, so no maximo MHC + 1 ligante).
LIGAND_COLOR = "grey"
LIGAND_ATOM_RADIUS_OFFSET = -0.5
LIGAND_MAX_RESIDUES = 30

# estilo de helice -- copia literal do bloco equivalente em
# chimerax_pair_visualization/view_pair_contacts.py.
CARTOON_WIDTH = 2.5
CARTOON_THICKNESS = 1

SAVE_WIDTH = 4000
SAVE_HEIGHT = 4000
SAVE_SUPERSAMPLE = 4

# NOVO: o "view ... pad" ajusta o zoom pro viewport (nem sempre quadrado),
# mas o "save" sempre renderiza no canvas fixo SAVE_WIDTH x SAVE_HEIGHT --
# sobra margem branca quando a proporcao da estrutura nao bate com a do
# canvas. AUTOCROP recorta essa margem de fundo branco depois de cada save,
# deixando AUTOCROP_MARGIN_PX de respiro em cada lado.
AUTOCROP = True
AUTOCROP_MARGIN_PX = 40
AUTOCROP_WHITE_TOLERANCE = 8  # 0-255, quanto um pixel pode desviar de branco puro e ainda contar como fundo

# orientacoes salvas via 'getview' (ver instrucoes no topo do arquivo) --
# adicione uma entrada nova depois de ajustar a camera na mao, sem apagar as
# antigas, e troque so o ACTIVE_VIEW pra escolher qual aplicar.
SAVED_VIEWS = {
    "view_2026-09-08": (
        "0.98298,-0.096983,0.15605,24.867,"
        "-0.13965,-0.9463,0.29159,41.798,"
        "0.11939,-0.30842,-0.94373,-109.02"
    ),
    "view_2026-09-08_v2": (
        "0.98978,0.075742,0.12085,19.296,"
        "0.046026,-0.97163,0.23202,33.312,"
        "0.135,-0.22409,-0.96518,-112.35"
    ),
    "view_2026-09-10": (
        "0.98697,0.082368,0.13828,23.421,"
        "0.040246,-0.95814,0.2835,40.809,"
        "0.15584,-0.27424,-0.94896,-110.94"
    ),
}
ACTIVE_VIEW = "view_2026-09-10"

# False: so carrega/alinha/colore tudo junto, pra ajustar a orientacao na
# mao. True: depois de montar a cena, gera um PNG por estrutura (escondendo
# as outras, camera fixa) em RENDER_DIR.
AUTO_RENDER = True

# ============================ FIM CONFIG =================================


def autocrop_white(png_path, margin_px=AUTOCROP_MARGIN_PX, tolerance=AUTOCROP_WHITE_TOLERANCE):
    """Recorta a margem de fundo branco ao redor do conteudo real do PNG,
    deixando margin_px de respiro. Silencioso (so avisa) se PIL nao
    estiver disponivel nesse python do ChimeraX, ou se a imagem sair
    inteiramente branca (nada pra recortar)."""
    try:
        from PIL import Image
        import numpy as np
    except ImportError as e:
        print(f"[AVISO] autocrop pulado (PIL/numpy indisponivel): {e}")
        return

    img = Image.open(png_path).convert("RGB")
    arr = np.asarray(img)
    non_white = np.any(arr < (255 - tolerance), axis=2)
    if not non_white.any():
        return  # imagem em branco -- nada a recortar

    rows = np.where(non_white.any(axis=1))[0]
    cols = np.where(non_white.any(axis=0))[0]
    top, bottom = rows[0], rows[-1]
    left, right = cols[0], cols[-1]

    top = max(0, top - margin_px)
    left = max(0, left - margin_px)
    bottom = min(arr.shape[0] - 1, bottom + margin_px)
    right = min(arr.shape[1] - 1, right + margin_px)

    img.crop((left, top, right + 1, bottom + 1)).save(png_path)


def find_ligand_chain(pdb_path, mhc_chain, max_residues=LIGAND_MAX_RESIDUES):
    """Acha a cadeia do ligante (ATOM ou HETATM) diferente da cadeia da MHC,
    escaneando o pdb diretamente. Retorna None se nao achar nenhuma cadeia
    com poucos residuos (ligante) alem da MHC."""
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


def get_mapped_class(pdb_id, csv_path):
    """mapped_class da linha do pdb_id (4 letras, case-insensitive) no
    step9_annotations.csv. None se nao achar."""
    with open(csv_path, newline="") as f:
        for row in csv.DictReader(f):
            if row["pdb_id"].lower() == pdb_id.lower():
                return row["mapped_class"]
    return None


def main():
    # NOVO: fecha qualquer modelo que ja estivesse aberto na sessao (ex: de
    # uma rodada anterior deste script) -- sem isso a numeracao #1.."#N"
    # abaixo nao bate necessariamente com o que acabou de ser carregado
    # (ChimeraX continua a numeracao de onde parou), e os comandos por #N
    # ficam silenciosamente sem efeito.
    run(session, "close all")  # noqa: F821 -- session e global do ChimeraX

    pdb_files = sorted(glob.glob(os.path.join(PDB_DIR, "*.pdb")))
    if not pdb_files:
        raise RuntimeError(f"Nenhum arquivo .pdb encontrado em {PDB_DIR}")

    # (numero_do_modelo, pdb_id, caminho) na ordem em que cada arquivo foi
    # aberto -- ChimeraX numera modelos #1, #2, ... na ordem de 'open'.
    models = []
    for i, pdb_path in enumerate(pdb_files, start=1):
        run(session, f"open {pdb_path}")  # noqa: F821 -- session e global do ChimeraX
        pdb_id = os.path.splitext(os.path.basename(pdb_path))[0][:4]
        models.append((i, pdb_id, pdb_path))
    print(f"[INFO] {len(models)} estruturas carregadas.")

    all_spec = " ".join(f"#{n}" for n, _, _ in models)

    # --- alinhar tudo contra a primeira estrutura carregada ---
    reference_num = models[0][0]
    for model_num, pdb_id, _ in models[1:]:
        try:
            run(session, f"matchmaker #{model_num} to #{reference_num}")
        except Exception as e:
            print(f"[AVISO] Falha ao alinhar #{model_num} ({pdb_id}): {e}")

    # --- estilo geral da cena ---
    run(session, "set bgcolor white")
    run(session, "light soft")
    run(session, "graphics silhouettes false")

    # --- cartoon + estilo de helice (copia literal de view_pair_contacts.py) ---
    run(session, f"cartoon {all_spec}")
    run(
        session,
        "cartoon style protein modeHelix default arrows true "
        f"width {CARTOON_WIDTH} thickness {CARTOON_THICKNESS}",
    )
    run(session, "cartoon suppressBackboneDisplay false")
    run(session, f"hide {all_spec} atoms")

    # --- colorir: cadeia MHC por classe, ligante (se houver) por atomo ---
    unmatched = []
    ligand_chain_by_model = {}  # NOVO: pra restaurar o estilo depois do enquadramento no render loop
    mapped_class_by_model = {}  # NOVO: pra nomear o PNG como PDBID_FAMILY.png
    for model_num, pdb_id, pdb_path in models:
        mapped_class = get_mapped_class(pdb_id, ANNOTATIONS_CSV)
        mapped_class_by_model[model_num] = mapped_class
        color = COLOR_CLASS.get(mapped_class, FALLBACK_COLOR)
        if mapped_class not in COLOR_CLASS:
            unmatched.append(pdb_id)
        run(session, f"color #{model_num}/{MHC_CHAIN} {color}")

        lig_chain = find_ligand_chain(pdb_path, MHC_CHAIN)
        ligand_chain_by_model[model_num] = lig_chain
        if lig_chain is not None:
            lig_spec = f"#{model_num}/{lig_chain}"
            run(session, f"show {lig_spec} atoms")
            run(session, f"style {lig_spec} sphere")
            run(session, f"size {lig_spec} atomRadius {LIGAND_ATOM_RADIUS_OFFSET}")
            run(session, f"color {lig_spec} {LIGAND_COLOR}")
            # NOVO: colore os heteroatomos (N, O, S, ...) por elemento por
            # cima do cinza base -- so o carbono fica cinza, igual ao
            # padrao "carbono neutro, heteroatomo CPK" ja usado pros
            # residuos destacados em view_pair_contacts.py ("color sel byhetero").
            run(session, f"color {lig_spec} byhetero")

    if unmatched:
        print(f"[AVISO] {len(unmatched)} estruturas sem classe mapeada (cor neutra): {unmatched}")

    # --- alias 'savehi <nome>' e 'getview' (mesma convencao de view_pair_contacts.py) ---
    os.makedirs(RENDER_DIR, exist_ok=True)
    run(
        session,
        f"alias savehi save {RENDER_DIR}/$1.png "
        f"width {SAVE_WIDTH} height {SAVE_HEIGHT} supersample {SAVE_SUPERSAMPLE}",
    )
    run(session, "alias getview view matrix")
    print(f"Digite 'savehi <nome>' pra salvar um PNG em {RENDER_DIR}/<nome>.png.")
    print("Depois de ajustar a orientacao na mao, digite 'getview' -- copia a "
          "primeira linha ('view matrix camera ...') que aparecer no Log pra "
          "uma entrada nova em SAVED_VIEWS, aponta ACTIVE_VIEW pra ela e "
          "marca AUTO_RENDER=True pra gerar os PNGs finais.")

    # =========================== ORIENTAÇÃO ==============================
    saved_matrix = SAVED_VIEWS.get(ACTIVE_VIEW)
    if saved_matrix:
        run(session, f"view matrix camera {saved_matrix}")
    else:
        run(session, f"view {all_spec}")
    # ======================================================================

    # =========================== RENDER ===================================
    if AUTO_RENDER:
        failed = []
        for model_num, pdb_id, _ in models:
            others = " ".join(f"#{n}" for n, _, _ in models if n != model_num)
            run(session, f"show #{model_num} models")
            if others:
                run(session, f"hide {others} models")
            # NOVO: o "view ... pad" do ChimeraX so considera ATOMOS exibidos
            # pra calcular a bbox, nao cartoon -- se so o ligante (pequeno)
            # estivesse com atomos visiveis, o enquadramento ficava colado
            # nele; se nenhum atomo estivesse visivel (estruturas sem
            # ligante), o "view" falhava. Fix: mostra TODOS os atomos da
            # cadeia MHC pra calcular a bbox da estrutura inteira (mesma
            # escala pra todas, com ou sem ligante), depois restaura o
            # estilo (so cartoon + ligante, sem atomos da MHC) antes de salvar.
            lig_chain = ligand_chain_by_model.get(model_num)
            try:
                run(session, f"show #{model_num} atoms")
                run(session, f"view #{model_num} pad -0.15")
            except Exception as e:
                print(f"[AVISO] Falha ao enquadrar #{model_num} ({pdb_id}): {e}")
                run(session, f"hide #{model_num} atoms")
                if lig_chain is not None:
                    run(session, f"show #{model_num}/{lig_chain} atoms")
                failed.append(pdb_id)
                continue
            run(session, f"hide #{model_num} atoms")
            if lig_chain is not None:
                run(session, f"show #{model_num}/{lig_chain} atoms")
            family = (mapped_class_by_model.get(model_num) or "unknown").replace(" ", "_")
            png_path = os.path.join(RENDER_DIR, f"{pdb_id.upper()}_{family}.png")
            run(
                session,
                f"save {png_path} width {SAVE_WIDTH} height {SAVE_HEIGHT} "
                f"supersample {SAVE_SUPERSAMPLE}",
            )
            if AUTOCROP:
                autocrop_white(png_path)
            print(f"[SALVO] {png_path}")
        run(session, f"show {all_spec} models")
        if failed:
            print(f"[AVISO] {len(failed)} estrutura(s) nao renderizada(s): {failed}")
        print("[FIM] Renderizacao concluida.")
    else:
        print("AUTO_RENDER=False -- so a cena com todas as estruturas juntas "
              "foi montada, nenhum PNG foi salvo ainda.")
    # ======================================================================


main()
