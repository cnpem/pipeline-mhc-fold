"""
Script ChimeraX: carrega e colore estruturas MHC por binder_class (cadeia A =
MHC, sempre cinza/transparente; ligante do sulco, se houver, cinza como
esfera; demais cadeias = binder, coloridas por classe), para renderizacao
final com PNG em alta resolucao.

Porta version3_09-07-2026/plots/binders_fotos/render_mhc_binder.py (PyMOL)
pra ChimeraX na v6 (2026-09-08) -- mesma decisao ja tomada pro
render_mhc_classes.py/render_mhc_classes_chimerax.py (pasta plots/pdbs/):
nenhuma configuracao de cartoon do PyMOL bateu com o visual do ChimeraX, faz
mais sentido escrever direto no ChimeraX. O estilo de helice usado aqui e a
mesma copia literal do bloco de
"version6/analysis/pmhcxgraph_mhc_only/chimerax_pair_visualization/
view_pair_contacts.py" ja usada em render_mhc_classes_chimerax.py:

    cartoon style protein modeHelix default arrows true width 2.5 thickness 1

Diferenca de fonte de dados em relacao a v3: BINDER_CSV (binder-input/
cr_updated.csv) e uma rodada NOVA do interface analyzer, baixada direto na
v6 (nao e copia do CSV da v3) -- pode ter binder_class novos que a paleta
BINDER_COLORS abaixo (copiada da v3) nao cobre; nesse caso a estrutura sai
com DEFAULT_COLOR e um aviso e impresso, checar o Log. 6QIO foi propositalmente
deixado fora de binder-input nessa rodada (decisao do usuario, 2026-09-08):
crashou no interface analyzer novo (SIGSEGV, ligante conjugado a cisteina --
ver analysis/problematics-interface-analyzer/crashed_interfaces.csv), sem
binder_class disponivel.

Como rodar (dentro do ChimeraX):
    open render_mhc_binder_chimerax.py
    # -> com AUTO_RENDER=False (default), alinha/colore tudo e mostra a cena
    #    junto; o Log imprime o mapeamento #N = PDB_ID
    # -> pra CADA estrutura, individualmente (camera diferente por binder --
    #    decisao do usuario, 2026-09-09): 'show #N models' + 'hide <outros>
    #    models' pra isolar, ajuste a orientacao na mao, digite 'getview'
    #    (alias definido abaixo) e copie a linha 'view matrix camera ...' pra
    #    SAVED_VIEWS['PDB_ID'] = '...'
    # -> repita pra todas as estruturas, depois marque AUTO_RENDER=True
    open render_mhc_binder_chimerax.py
    # -> com AUTO_RENDER=True, gera um PNG por estrutura, cada um com sua
    #    propria camera (SAVED_VIEWS[pdb_id]), em RENDER_DIR
"""

import csv
import glob
import os
from chimerax.core.commands import run

# ============================== CONFIG ==================================

PDB_DIR = "/home/rocio.maidana/Documents/pMHCfold/version6/analysis/umap/binders_fotos/binder-input"
BINDER_CSV = "/home/rocio.maidana/Documents/pMHCfold/version6/analysis/umap/binders_fotos/binder-input/cr_updated.csv"
RENDER_DIR = "/home/rocio.maidana/Documents/pMHCfold/version6/analysis/umap/binders_fotos/binder-output"

# copiada de version3_09-07-2026/plots/binders_fotos/render_mhc_binder.py --
# binder_class novo que aparecer no CSV baixado agora e nao estiver aqui cai
# no DEFAULT_COLOR (aviso impresso no Log, checar).
BINDER_COLORS = {
    "TCRa|TCRb":        "#2E7D32",
    "TCRg|TCRd":        "#81C784",
    "TCRd|TCRb":        "#4CAF50",
    "KIR3":             "#1E88E5",
    "NKG2D":            "#42A5F5",
    "KIR2":             "#1565C0",
    "CD94|NKG2A":       "#90CAF9",
    "AbH|AbL":          "#D84315",
    "ALB|AbH":          "#F06292",
    "scFv":             "#FF7043",
    "E3":               "#4A148C",
    "Echo 11":          "#8E24AA",
    "Echo 18":          "#AB47BC",
    "Echo 30":          "#CE93D8",
    "Echo 6":           "#6A1B9A",
    "UL16":             "#7E57C2",
    "US2":              "#78909C",
    "ALB":              "#AD1457",
    "TAPBP":            "#8D6E63",
    "CIDRα":            "#D81B60",
    "TFR":              "#F48FB1",
    "TNF":              "#5D4037",
    "Synthetic PfEMP1": "#C2185B",
    "PfEMP1":           "#880E4F",
    "TRACeR-I":         "#616161",
}

# valores de binder_class do CSV que nao batem exatamente com uma chave de
# BINDER_COLORS acima (ex.: ordem de cadeias trocada) -- copiado da v3;
# revisar se o CSV novo trouxer outras variantes (ver avisos no Log).
BINDER_CLASS_ALIASES = {
    "AbL|AbH": "AbH|AbL",
}

CHAIN_A_COLOR = "#909090"  # cinza discreto para a cadeia A (MHC) -- levemente mais escuro que o #B0B0B0 original
DEFAULT_COLOR = "#9E9E9E"  # usado quando nao ha binder_class mapeado para a estrutura

# percentuais no ChimeraX (0-100), nao 0.0-1.0 como cartoon_transparency do
# PyMOL -- 50 == CHAIN_A_TRANSPARENCY=0.5 da v3.
CHAIN_A_TRANSPARENCY_PCT = 50
LIGAND_TRANSPARENCY_PCT = CHAIN_A_TRANSPARENCY_PCT

# estilo de helice -- copia literal do bloco equivalente em
# chimerax_pair_visualization/view_pair_contacts.py (mesmo valor usado em
# render_mhc_classes_chimerax.py).
CARTOON_WIDTH = 2.5
CARTOON_THICKNESS = 1

SAVE_WIDTH = 4000
SAVE_HEIGHT = 4000
SAVE_SUPERSAMPLE = 4

# NOVO: mesmo autocrop de render_mhc_classes_chimerax.py (pasta ../pdbs/) --
# o "save" sempre renderiza no canvas fixo SAVE_WIDTH x SAVE_HEIGHT, sobrando
# margem branca ao redor da estrutura. Recorta essa margem depois de cada
# save, deixando AUTOCROP_MARGIN_PX de respiro. SAVE_WIDTH/HEIGHT subidos pra
# 4000 (de 2400) pra compensar a resolucao perdida no crop.
AUTOCROP = True
AUTOCROP_MARGIN_PX = 40
AUTOCROP_WHITE_TOLERANCE = 8  # 0-255, quanto um pixel pode desviar de branco puro e ainda contar como fundo

# NOVO: margem do 'view' (fracao de espaco vazio ao redor do objeto
# enquadrado, keyword real do comando ChimeraX e 'pad', nao 'padding' --
# `view padding X` da UserError "Expected an objects specifier or a view
# name or a keyword"; default do ChimeraX e 0.05) -- reduzido pra aproximar
# o enquadramento automatico (usado no overview inicial e no fallback
# por-estrutura quando faltar SAVED_VIEWS[pdb_id]). Nao afeta uma camera ja
# salva via getview -- essa e aplicada literal (view matrix camera ...), o
# zoom ali e o que voce escolheu na mao.
VIEW_PAD = 0.01

# orientacoes salvas via 'getview' (ver instrucoes no topo do arquivo) --
# NOVO: uma entrada por pdb_id (4 letras maiusculas), nao uma view unica
# compartilhada -- cada binder fica numa posicao de camera diferente
# (decisao do usuario, 2026-09-09). Ajuste a estrutura na mao (mostre so ela
# via 'show #N models' / 'hide <outros> models', usando o mapeamento
# model_num->pdb_id impresso no Log), digite 'getview' e cole a matriz aqui
# sob a chave do pdb_id correspondente. pdb_id sem entrada aqui cai no
# fallback 'view' (enquadra so o que estiver visivel no momento) no render.
_SHARED_CAMERA = (
    "0.72318,-0.020558,0.69035,157.32,"
    "-0.69026,0.012462,0.72346,157.93,"
    "-0.023476,-0.99971,-0.0051784,-3.4784"
)
SAVED_VIEWS = {
    pdb_id: _SHARED_CAMERA
    for pdb_id in (
        "1QRN", "1W72", "3CII", "3IT8", "4K71", "4S0U",
        "7LLI", "7QPD", "7XXA", "8EK5", "8TMU",
    )
}
# NOVO: 3CII (CD94|NKG2A) sobrescrito com camera propria -- a compartilhada
# nao enquadrava bem esse binder especificamente (decisao do usuario,
# 2026-09-09).
SAVED_VIEWS["3CII"] = (
    "0.7226,-0.070167,0.68769,92.957,"
    "-0.68451,0.066124,0.726,93.874,"
    "-0.096407,-0.99534,-0.0002498,13.014"
)
# NOVO: 3IT8 (TNF) sobrescrito com camera propria (decisao do usuario,
# 2026-09-09).
SAVED_VIEWS["3IT8"] = (
    "0.63405,-0.20628,0.74527,121.96,"
    "-0.77246,-0.12427,0.62279,115.09,"
    "-0.035853,-0.97057,-0.23814,-23.757"
)
# NOVO: 4K71 (ALB) sobrescrito com camera propria (decisao do usuario,
# 2026-09-09).
SAVED_VIEWS["4K71"] = (
    "-0.80061,-0.16377,0.57638,99.094,"
    "-0.59273,0.075649,-0.80184,-164.99,"
    "0.087719,-0.98359,-0.15764,-23.412"
)
# NOVO: 4S0U (NKG2D) sobrescrito com camera propria (decisao do usuario,
# 2026-09-09).
SAVED_VIEWS["4S0U"] = (
    "0.55968,-0.099602,0.8227,116.8,"
    "-0.82847,-0.091102,0.55258,73.767,"
    "0.019913,-0.99085,-0.13351,-6.4302"
)
# NOVO: 7LLI (TCRg|TCRd) sobrescrito com camera propria (decisao do usuario,
# 2026-09-09).
SAVED_VIEWS["7LLI"] = (
    "0.72318,-0.020558,0.69035,136.05,"
    "-0.69026,0.012462,0.72346,166.97,"
    "-0.023476,-0.99971,-0.0051784,3.7808"
)
# NOVO: 7QPD (TAPBP) sobrescrito com camera propria (decisao do usuario,
# 2026-09-09).
SAVED_VIEWS["7QPD"] = (
    "0.93989,-0.13077,0.31547,68.537,"
    "-0.32873,-0.096193,0.93951,151.13,"
    "-0.092505,-0.98673,-0.1334,17.219"
)
# NOVO: 7XXA (Echo 18) sobrescrito com camera propria (decisao do usuario,
# 2026-09-09).
SAVED_VIEWS["7XXA"] = (
    "0.3579,0.41004,-0.83892,-142.87,"
    "0.92986,-0.23849,0.28013,61.563,"
    "-0.085204,-0.88034,-0.46664,-71.81"
)
# NOVO: 8TMU (KIR2) sobrescrito com camera propria (decisao do usuario,
# 2026-09-09).
SAVED_VIEWS["8TMU"] = (
    "0.47425,0.031966,0.87981,153.49,"
    "-0.87843,0.083899,0.47045,66.307,"
    "-0.058769,-0.99596,0.067867,19.631"
)
# NOVO: 1QRN (TCRa|TCRb) sobrescrito com camera propria (decisao do usuario,
# 2026-09-09).
SAVED_VIEWS["1QRN"] = (
    "0.7226,-0.070167,0.68769,130.86,"
    "-0.68451,0.066124,0.726,136.22,"
    "-0.096407,-0.99534,-0.0002498,-4.0198"
)
# NOVO: 1W72 (AbH|AbL) sobrescrito com camera propria (decisao do usuario,
# 2026-09-09).
SAVED_VIEWS["1W72"] = (
    "0.7226,-0.070167,0.68769,132.77,"
    "-0.68451,0.066124,0.726,124.06,"
    "-0.096407,-0.99534,-0.0002498,-3.2117"
)
# NOVO: 8EK5 (scFv) sobrescrito com camera propria (decisao do usuario,
# 2026-09-09).
SAVED_VIEWS["8EK5"] = (
    "0.68587,0.020886,0.72742,91.501,"
    "-0.72652,0.077089,0.68281,87.582,"
    "-0.041807,-0.9968,0.068046,19.801"
)

# False: so carrega/alinha/colore tudo junto, pra ajustar a orientacao na
# mao. True: depois de montar a cena, gera um PNG por estrutura (escondendo
# as outras, camera fixa) em RENDER_DIR.
AUTO_RENDER = True

# ============================ FIM CONFIG =================================


def autocrop_white(png_path, margin_px=AUTOCROP_MARGIN_PX, tolerance=AUTOCROP_WHITE_TOLERANCE):
    """Recorta a margem de fundo branco ao redor do conteudo real do PNG,
    deixando margin_px de respiro. Silencioso (so avisa) se PIL nao
    estiver disponivel nesse python do ChimeraX, ou se a imagem sair
    inteiramente branca (nada pra recortar). Copia literal de
    ../pdbs/render_mhc_classes_chimerax.py."""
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


def _load_annotations(csv_path):
    """Le o CSV (delimitador detectado automaticamente -- CSV baixado pode
    nao ser virgula) e devolve {pdb_id (4 letras maiusculas):
    {"binder_class": ..., "interface_string": ...}}."""
    ann_map = {}
    with open(csv_path, newline="", encoding="utf-8") as f:
        sample = f.read(4096)
        f.seek(0)
        try:
            dialect = csv.Sniffer().sniff(sample, delimiters=",;\t")
        except csv.Error:
            dialect = csv.excel
        reader = csv.DictReader(f, dialect=dialect)
        if "pdb_id" not in reader.fieldnames or "binder_class" not in reader.fieldnames:
            raise ValueError(
                f"Colunas 'pdb_id' e/ou 'binder_class' nao encontradas em {csv_path}. "
                f"Colunas disponiveis: {reader.fieldnames}"
            )
        has_interface_col = "interface_string" in reader.fieldnames
        for row in reader:
            pdb_id = str(row["pdb_id"]).strip().upper()[:4]
            binder_class = str(row["binder_class"]).strip()
            interface_string = str(row["interface_string"]).strip() if has_interface_col else ""
            if pdb_id:
                ann_map[pdb_id] = {
                    "binder_class": binder_class,
                    "interface_string": interface_string,
                }
    return ann_map


def _parse_ligand_chains(interface_string):
    """interface_string tem o formato "SIDE1_SIDE2" (ex.: "AC_DE"). SIDE1 e
    sempre a cadeia A (MHC) mais, opcionalmente, o(s) ligante(s) do sulco
    (peptideo, lipideo, etc.). SIDE2 e o binder, ja tratado via binder_class.
    Retorna a lista de letras de cadeia que sao LIGANTE (tudo em SIDE1
    exceto a propria "A")."""
    if not interface_string or "_" not in interface_string:
        return []
    side1, _, _side2 = interface_string.partition("_")
    side1 = side1.strip().upper()
    return [c for c in side1 if c != "A"]


def _resolve_color(binder_class):
    if binder_class in BINDER_COLORS:
        return BINDER_COLORS[binder_class], binder_class
    alias_target = BINDER_CLASS_ALIASES.get(binder_class)
    if alias_target is not None and alias_target in BINDER_COLORS:
        return BINDER_COLORS[alias_target], alias_target
    return None, None


def _sanitize_binder_label(binder_class):
    """binder_class do CSV pode ter '|' (ordem de cadeias, ex.: 'TCRa|TCRb')
    e espaco (ex.: 'Echo 18') -- invalidos/incomodos em nome de arquivo.
    Usado pra nomear o PNG final como PDBID_binderclass (decisao do usuario,
    2026-09-09). None (sem linha no CSV/binder_class nao mapeado) vira
    'unmapped'."""
    if not binder_class:
        return "unmapped"
    return binder_class.replace("|", "-").replace(" ", "")


def _chains_in_pdb(pdb_path):
    """Letras de cadeia (ATOM ou HETATM) presentes no arquivo, na ordem em
    que aparecem."""
    chains = []
    seen = set()
    with open(pdb_path) as f:
        for line in f:
            if line.startswith("ATOM") or line.startswith("HETATM"):
                chain = line[21]
                if chain and chain not in seen:
                    seen.add(chain)
                    chains.append(chain)
    return chains


def main():
    # NOVO: fecha qualquer modelo que ja estivesse aberto na sessao (ex: de
    # uma rodada anterior deste script, ou do render_mhc_classes_chimerax.py)
    # -- sem isso a numeracao #1.."#N" abaixo nao bate necessariamente com o
    # que acabou de ser carregado (ChimeraX continua a numeracao de onde
    # parou), e os comandos por #N ficam silenciosamente sem efeito.
    run(session, "close all")  # noqa: F821 -- session e global do ChimeraX

    ann_map = _load_annotations(BINDER_CSV)

    pdb_files = sorted(glob.glob(os.path.join(PDB_DIR, "*.pdb")))
    if not pdb_files:
        raise RuntimeError(f"Nenhum arquivo .pdb encontrado em {PDB_DIR}")

    models = []
    for i, pdb_path in enumerate(pdb_files, start=1):
        run(session, f"open {pdb_path}")  # noqa: F821 -- session e global do ChimeraX
        pdb_id = os.path.splitext(os.path.basename(pdb_path))[0][:4]
        models.append((i, pdb_id, pdb_path))
    print(f"[INFO] {len(models)} estruturas carregadas.")
    # NOVO: mapeamento model_num -> pdb_id, usado na mao pra isolar uma
    # estrutura por vez (show/hide) ao ajustar a camera individualmente.
    for model_num, pdb_id, _ in models:
        print(f"  #{model_num} = {pdb_id.upper()}")

    all_spec = " ".join(f"#{n}" for n, _, _ in models)

    # --- alinhar tudo pela cadeia A (MHC) contra a primeira estrutura ---
    reference_num = models[0][0]
    for model_num, pdb_id, _ in models[1:]:
        try:
            run(session, f"matchmaker #{model_num}/A to #{reference_num}/A")
        except Exception as e:
            print(f"[AVISO] Falha ao alinhar #{model_num} ({pdb_id}): {e}")

    # --- estilo geral da cena ---
    run(session, "set bgcolor white")
    run(session, "light soft")
    run(session, "graphics silhouettes false")

    # --- cartoon (modelo inteiro, igual ao render_mhc_classes_chimerax.py --
    # NAO restringir por cadeia aqui, so remover depois o cartoon da cadeia
    # de ligante especificamente por estrutura) + estilo de helice ---
    run(session, f"cartoon {all_spec}")
    run(
        session,
        "cartoon style protein modeHelix default arrows true "
        f"width {CARTOON_WIDTH} thickness {CARTOON_THICKNESS}",
    )
    run(session, "cartoon suppressBackboneDisplay false")
    run(session, f"hide {all_spec} atoms")

    # --- por estrutura: cadeia A + binder em cartoon, ligante em esferas ---
    unmatched = []
    # NOVO: binder_class por pdb_id, sanitizado pra uso em nome de arquivo
    # (usado no RENDER abaixo pra nomear cada PNG como PDBID_binderclass) --
    # preenchido no mesmo loop que ja resolve binder_class por estrutura,
    # pra nao repetir a leitura do ann_map.
    binder_label_by_pdb = {}
    for model_num, pdb_id, pdb_path in models:
        # NOVO: ann_map e chaveado em maiuscula (_load_annotations faz
        # .upper()), mas pdb_id aqui vem do nome do arquivo em minuscula --
        # sem o .upper() a busca falhava pra 100% das estruturas (bug
        # encontrado 2026-09-08: todas caiam em "sem linha no CSV" mesmo
        # com o pdb_id realmente presente no CSV).
        ann = ann_map.get(pdb_id.upper())
        binder_class = ann["binder_class"] if ann else None
        interface_string = ann["interface_string"] if ann else ""

        ligand_chains = _parse_ligand_chains(interface_string)
        chains_in_file = _chains_in_pdb(pdb_path)
        binder_chains = [c for c in chains_in_file if c != "A" and c not in ligand_chains]

        # cadeia A: cor + transparencia do MHC (cartoon)
        run(session, f"color #{model_num}/A {CHAIN_A_COLOR}")
        run(session, f"transparency #{model_num}/A {CHAIN_A_TRANSPARENCY_PCT} cartoons")

        # ligante (se houver): sem cartoon (so esferas), mesma cor do MHC
        if ligand_chains:
            lig_spec = f"#{model_num}/" + ",".join(ligand_chains)
            run(session, f"hide {lig_spec} cartoons")
            run(session, f"show {lig_spec} atoms")
            run(session, f"style {lig_spec} sphere")
            run(session, f"color {lig_spec} {CHAIN_A_COLOR}")
            run(session, f"transparency {lig_spec} {LIGAND_TRANSPARENCY_PCT} atoms")

        # binder = demais cadeias (nao A, nao ligante)
        if binder_chains:
            binder_spec = f"#{model_num}/" + ",".join(binder_chains)
            if binder_class is None:
                unmatched.append(f"{pdb_id} (sem linha no CSV)")
                run(session, f"color {binder_spec} {DEFAULT_COLOR}")
            else:
                color, matched_key = _resolve_color(binder_class)
                if color is None:
                    unmatched.append(f"{pdb_id} (binder_class {binder_class!r} nao mapeado)")
                    run(session, f"color {binder_spec} {DEFAULT_COLOR}")
                else:
                    run(session, f"color {binder_spec} {color}")

        binder_label_by_pdb[pdb_id.upper()] = _sanitize_binder_label(binder_class)

    if unmatched:
        print(f"[AVISO] {len(unmatched)} estrutura(s) com problema de mapeamento:")
        for u in unmatched:
            print(f"  - {u}")

    # --- 'savehi' (comando de verdade, nao alias) e alias 'getview' ---
    os.makedirs(RENDER_DIR, exist_ok=True)

    # NOVO: 'savehi' sem argumento nao dava pra usar sem saber de cabeca o
    # nome PDBID_binderclass escolhido no RENDER (decisao do usuario,
    # 2026-09-09) -- virou um comando de verdade (nao um alias com $1) que,
    # quando chamado sem nome, detecta sozinho qual estrutura top-level esta
    # visivel no momento (unica com display=True dentre os #N carregados) e
    # monta o nome a partir de binder_label_by_pdb. Com >1 ou 0 visiveis,
    # nao da pra adivinhar -- pede pra isolar uma ('show #N models' + 'hide
    # <outros> models') ou passar o nome manualmente ('savehi <nome>').
    from chimerax.core.commands import register, CmdDesc, StringArg
    from chimerax.core.commands.cli import deregister

    model_num_to_pdb = {n: p for n, p, _ in models}

    def _cmd_savehi(session, name=None):
        if name is None:
            visible_nums = [
                n for n, _, _ in models
                if any(
                    m.id == (n,) and m.display
                    for m in session.models.list()
                )
            ]
            if len(visible_nums) != 1:
                from chimerax.core.errors import UserError
                raise UserError(
                    f"savehi sem nome so funciona com exatamente 1 estrutura "
                    f"visivel no momento (achei {len(visible_nums)}: "
                    f"{visible_nums}) -- isole uma com 'show #N models' + "
                    f"'hide <outros> models', ou chame 'savehi <nome>' na mao."
                )
            pdb_id = model_num_to_pdb[visible_nums[0]]
            label = binder_label_by_pdb.get(pdb_id.upper(), "unmapped")
            name = f"{pdb_id.upper()}_{label}"
        png_path = os.path.join(RENDER_DIR, f"{name}.png")
        run(
            session,
            f"save {png_path} width {SAVE_WIDTH} height {SAVE_HEIGHT} "
            f"supersample {SAVE_SUPERSAMPLE}",
        )
        if AUTOCROP:
            autocrop_white(png_path)
        print(f"[SALVO] {png_path}")

    try:
        deregister("savehi")
    except Exception:
        pass
    register(
        "savehi",
        CmdDesc(optional=[("name", StringArg)]),
        _cmd_savehi,
    )

    run(session, "alias getview view matrix")
    print("Digite 'savehi' (sem argumento) com exatamente 1 estrutura "
          f"visivel pra salvar essa estrutura como {RENDER_DIR}/"
          "PDBID_binderclass.png automaticamente, ou 'savehi <nome>' pra "
          "escolher o nome na mao.")
    print("Pra ajustar a camera de UM binder por vez: 'show #N models' + "
          "'hide <outros #N> models' (mapeamento acima), ajuste a orientacao "
          "na mao, digite 'getview' -- copia a primeira linha ('view matrix "
          "camera ...') que aparecer no Log pra uma entrada nova em "
          "SAVED_VIEWS sob a chave do pdb_id (ex.: SAVED_VIEWS['9ABC'] = "
          "'...'). Repita pra cada estrutura; quando todas tiverem entrada, "
          "marque AUTO_RENDER=True e rode de novo pra gerar os PNGs finais, "
          "cada um com sua propria camera.")

    # =========================== ORIENTAÇÃO ==============================
    # NOVO: se todas as estruturas carregadas tiverem a MESMA camera em
    # SAVED_VIEWS (caso do usuario, 2026-09-09 -- uma unica camera
    # compartilhada por todos os binders), aplica ela ja na visao geral
    # (AUTO_RENDER=False) tambem, nao so dentro do loop de RENDER -- sem
    # isso, abrir o script com AUTO_RENDER=False sempre mostrava o
    # auto-enquadramento generico (view pad), nunca a camera escolhida.
    # Se as cameras salvas divergirem entre estruturas (uma por binder) ou
    # faltar alguma, nao da pra aplicar uma unica global aqui -- cai no
    # fallback de auto-enquadramento, a camera por-estrutura so aparece no
    # RENDER final mesmo.
    _matrices = {SAVED_VIEWS.get(pdb_id.upper()) for _, pdb_id, _ in models}
    if len(_matrices) == 1 and None not in _matrices:
        run(session, f"view matrix camera {_matrices.pop()}")
    else:
        run(session, f"view pad {VIEW_PAD}")
    # ======================================================================

    # =========================== RENDER ===================================
    if AUTO_RENDER:
        missing_view = []
        for model_num, pdb_id, _ in models:
            others = " ".join(f"#{n}" for n, _, _ in models if n != model_num)
            run(session, f"show #{model_num} models")
            if others:
                run(session, f"hide {others} models")

            # NOVO: view por estrutura (nao mais uma unica ACTIVE_VIEW pra
            # todas) -- cada binder fica numa posicao de camera diferente
            # (decisao do usuario, 2026-09-09). Sem entrada em SAVED_VIEWS
            # pro pdb_id, cai no fallback "view" (enquadra so o que esta
            # visivel no momento, que aqui e so essa estrutura).
            saved_matrix = SAVED_VIEWS.get(pdb_id.upper())
            if saved_matrix:
                run(session, f"view matrix camera {saved_matrix}")
            else:
                missing_view.append(pdb_id.upper())
                run(session, f"view pad {VIEW_PAD}")

            # NOVO: nome do PNG = PDBID_binderclass (decisao do usuario,
            # 2026-09-09), nao so PDBID -- usa o binder_label_by_pdb
            # preenchido na hora de colorir cada estrutura.
            label = binder_label_by_pdb.get(pdb_id.upper(), "unmapped")
            png_path = os.path.join(RENDER_DIR, f"{pdb_id.upper()}_{label}.png")
            run(
                session,
                f"save {png_path} width {SAVE_WIDTH} height {SAVE_HEIGHT} "
                f"supersample {SAVE_SUPERSAMPLE}",
            )
            if AUTOCROP:
                autocrop_white(png_path)
            print(f"[SALVO] {png_path}")
        run(session, f"show {all_spec} models")
        if missing_view:
            print(f"[AVISO] {len(missing_view)} estrutura(s) sem entrada em "
                  f"SAVED_VIEWS, renderizada(s) com fallback 'view' "
                  f"(auto-enquadramento, camera nao escolhida na mao): "
                  f"{', '.join(missing_view)}")
        print("[FIM] Renderizacao concluida.")
    else:
        print("AUTO_RENDER=False -- so a cena com todas as estruturas juntas "
              "foi montada, nenhum PNG foi salvo ainda.")
    # ======================================================================


main()
