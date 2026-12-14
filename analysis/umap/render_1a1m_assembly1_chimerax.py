"""
Script ChimeraX: renderiza o assembly1 bruto de 1A1M
(step2/pdb/1_assemblies/1a1m-assembly1.cif) na mesma estetica de
"pdbs/render_mhc_classes_chimerax.py" (pasta irmã) -- cartoon com helice em
fita larga, fundo branco, sem silhueta, cadeia MHC colorida pela paleta de
mapped_class do projeto, peptideo (ligante real) em esferas cinza com
heteroatomo colorido por elemento.

Diferenca do script original: aqui e so UMA estrutura (o assembly1 bruto do
step2, ainda com cadeia A = MHC, cadeia B = beta-2-microglobulina e cadeia C
= peptideo, todas presentes -- nao passou pelos filtros do pipeline que
isolam so groove+ligante), entao nao tem matchmaker/alinhamento em lote.
A cadeia B (beta-2m) nao faz parte da convencao de cor por mapped_class do
projeto (essa paleta e so pra cadeia MHC) -- recebe uma cor neutra fixa
(B2M_COLOR), so pra nao ficar sem cor/escondida.

Tambem sobrepoe a cavidade do groove ja calculada pelo pyKVFinder
(analysis/pykvfinder/kvfinder_results/1a1m_mhc_groove/cavity_groove.pdb),
como superficie semi-transparente. Detalhe importante: esse cavity_groove.pdb
esta no referencial ALINHADO do pipeline (step4/pdb/1_aligned, mesmas
coordenadas de step9/pdb/1_mhc_only/1a1m_mhc_groove.pdb), NAO no referencial
original do cristal usado no assembly1.cif -- confirmado comparando o CA do
GLY1 nos dois arquivos (coordenadas bem diferentes). Por isso o script abre
tambem esse mhc_groove.pdb de referencia (so pra servir de alvo de alinhamento,
nunca fica visivel) e usa 'matchmaker ... bring' pra mover a cavidade junto
no mesmo transform que alinha essa referencia contra a cadeia MHC do assembly1.

Como rodar (dentro do ChimeraX):
    open render_1a1m_assembly1_chimerax.py
    # -> com AUTO_RENDER=True (default), monta a cena, enquadra
    #    automaticamente (view #1 pad -0.15) e ja salva o PNG em RENDER_DIR
    # -> se quiser ajustar a camera na mao antes de salvar: mude AUTO_RENDER
    #    para False, rode de novo, ajuste a vista, digite 'getview' (mesma
    #    convencao do script original) pra imprimir a matriz no Log, copie
    #    pra uma entrada em SAVED_VIEWS, aponte ACTIVE_VIEW pra ela e volte
    #    AUTO_RENDER para True.
"""

import os
from chimerax.core.commands import run

# ============================== CONFIG ==================================

CIF_PATH = "/home/rocio.maidana/Documents/pMHCfold/version6/pdb_data/filter/step2/pdb/1_assemblies/1a1m-assembly1.cif"
RENDER_DIR = "/home/rocio.maidana/Documents/pMHCfold/version6/analysis/umap"
OUTPUT_NAME = "1A1M_assembly1"

# cavidade do groove (pyKVFinder) + a estrutura de referencia usada pra calcula-la -- ambas no
# mesmo referencial ALINHADO do pipeline (ver nota no topo do arquivo). A referencia so serve de
# alvo de alinhamento (nunca aparece na cena); a cavidade e trazida junto (matchmaker ... bring).
CAVITY_REFERENCE_PDB = "/home/rocio.maidana/Documents/pMHCfold/version6/pdb_data/filter/step9/pdb/1_mhc_only/1a1m_mhc_groove.pdb"
CAVITY_PDB = "/home/rocio.maidana/Documents/pMHCfold/version6/analysis/pykvfinder/kvfinder_results/1a1m_mhc_groove/cavity_groove.pdb"
CAVITY_REFERENCE_CHAIN = "A"

SHOW_CAVITY = True
CAVITY_COLOR = "orange"
CAVITY_TRANSPARENCY = 65  # 0 = opaco, 100 = invisivel

MHC_CHAIN = "A"
B2M_CHAIN = "B"
PEPTIDE_CHAIN = "C"  # ligante real (peptideo TPYDINQML), mesmo tratamento do script original

# mapped_class confirmado em step9_annotations.csv (1A1M, gene_name HLA-B) -- fixo aqui porque
# e uma unica estrutura, sem necessidade do lookup por CSV que o script em lote usa.
MAPPED_CLASS = "HLA Class Ia"

# mesma paleta fixa do projeto (plot_scatter_universal.py e demais analises), duplicada
# localmente por convencao (scripts de analise nao importam uns dos outros) -- copia literal
# de pdbs/render_mhc_classes_chimerax.py.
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
FALLBACK_COLOR = "#888888"  # usado se MAPPED_CLASS nao estiver na paleta

B2M_COLOR = "green"  # cadeia B (beta-2-microglobulina) -- fora da convencao de cor por
                     # mapped_class do projeto (essa so vale pra cadeia MHC); cor fixa a
                     # pedido do usuario, pra distinguir visualmente da cadeia MHC.

LIGAND_COLOR = "grey"
LIGAND_ATOM_RADIUS_OFFSET = -0.5

# estilo de helice -- copia literal do bloco equivalente em
# pdbs/render_mhc_classes_chimerax.py / chimerax_pair_visualization/view_pair_contacts.py.
CARTOON_WIDTH = 2.5
CARTOON_THICKNESS = 1

SAVE_WIDTH = 4000
SAVE_HEIGHT = 4000
SAVE_SUPERSAMPLE = 4

AUTOCROP = True
AUTOCROP_MARGIN_PX = 40
AUTOCROP_WHITE_TOLERANCE = 8  # 0-255, quanto um pixel pode desviar de branco puro e ainda contar como fundo

# orientacoes salvas via 'getview' (ver instrucoes no topo do arquivo).
SAVED_VIEWS = {
    "view_2026-09-14": (
        "0.52097,-0.71157,0.47144,144.46,"
        "-0.84931,-0.377,0.36952,130.17,"
        "-0.08521,-0.5929,-0.80075,-185.85"
    ),
    "view_2026-09-14_v2": (
        "0.24336,-0.71029,0.66051,195.35,"
        "-0.96294,-0.2586,0.076701,48.031,"
        "0.11632,-0.65468,-0.74689,-169.64"
    ),
    "view_2026-09-14_v3": (
        "-0.063247,-0.71447,0.6968,211.74,"
        "-0.99798,0.040656,-0.048895,13.004,"
        "0.0065962,-0.69847,-0.71559,-163.64"
    ),
}
ACTIVE_VIEW = "view_2026-09-14_v3"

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


def main():
    # NOVO: fecha qualquer modelo que ja estivesse aberto na sessao -- ver mesmo
    # comentario em render_mhc_classes_chimerax.py.
    run(session, "close all")  # noqa: F821 -- session e global do ChimeraX

    run(session, f"open {CIF_PATH}")  # noqa: F821

    # --- estilo geral da cena (identico ao script original) ---
    run(session, "set bgcolor white")
    run(session, "light soft")
    run(session, "graphics silhouettes false")

    # --- cartoon + estilo de helice (copia literal) ---
    run(session, "cartoon #1")
    run(
        session,
        "cartoon style protein modeHelix default arrows true "
        f"width {CARTOON_WIDTH} thickness {CARTOON_THICKNESS}",
    )
    run(session, "cartoon suppressBackboneDisplay false")
    run(session, "hide #1 atoms")

    # --- colorir: cadeia MHC por classe, beta-2m neutra, peptideo (ligante) por atomo ---
    mhc_color = COLOR_CLASS.get(MAPPED_CLASS, FALLBACK_COLOR)
    if MAPPED_CLASS not in COLOR_CLASS:
        print(f"[AVISO] MAPPED_CLASS={MAPPED_CLASS!r} sem cor mapeada, usando fallback {FALLBACK_COLOR}")
    run(session, f"color #1/{MHC_CHAIN} {mhc_color}")
    run(session, f"color #1/{B2M_CHAIN} {B2M_COLOR}")

    lig_spec = f"#1/{PEPTIDE_CHAIN} & ~solvent"  # NOVO: exclui as aguas (HOH) da cadeia do peptideo
    run(session, f"show {lig_spec} atoms")
    run(session, f"style {lig_spec} sphere")
    run(session, f"size {lig_spec} atomRadius {LIGAND_ATOM_RADIUS_OFFSET}")
    run(session, f"color {lig_spec} {LIGAND_COLOR}")
    # NOVO: colore os heteroatomos (N, O, S, ...) por elemento por cima do cinza base --
    # mesmo padrao "carbono neutro, heteroatomo CPK" do script original.
    run(session, f"color {lig_spec} byhetero")

    # --- cavidade do groove (pyKVFinder), como superficie semi-transparente ---
    if SHOW_CAVITY:
        run(session, f"open {CAVITY_REFERENCE_PDB}")  # noqa: F821 -- vira #2, so de alinhamento
        run(session, f"open {CAVITY_PDB}")  # noqa: F821 -- vira #3, a cavidade em si
        # NOVO: #2 e #3 estao no referencial ALINHADO do pipeline (ver nota no topo do
        # arquivo), nao no referencial do assembly1.cif (#1) -- 'bring #3' aplica a #3 o
        # mesmo transform que alinha #2 (mhc_groove de referencia) contra a cadeia MHC de #1.
        run(session, f"matchmaker #2/{CAVITY_REFERENCE_CHAIN} to #1/{MHC_CHAIN} bring #3")
        run(session, "close #2")  # so servia de alvo de alinhamento, nunca aparece na cena
        run(session, "surface #3")
        run(session, f"color #3 {CAVITY_COLOR}")
        run(session, f"transparency #3 {CAVITY_TRANSPARENCY} target s")
        run(session, "hide #3 atoms")

    # --- alias 'savehi <nome>' e 'getview' (mesma convencao do script original) ---
    os.makedirs(RENDER_DIR, exist_ok=True)
    run(
        session,
        f"alias savehi save {RENDER_DIR}/$1.png "
        f"width {SAVE_WIDTH} height {SAVE_HEIGHT} supersample {SAVE_SUPERSAMPLE}",
    )
    run(session, "alias getview view matrix")
    print(f"Digite 'savehi <nome>' pra salvar um PNG em {RENDER_DIR}/<nome>.png.")
    print("Se ajustar a orientacao na mao, digite 'getview' -- copie a primeira linha "
          "('view matrix camera ...') que aparecer no Log pra uma entrada nova em "
          "SAVED_VIEWS, aponte ACTIVE_VIEW pra ela e rode de novo com AUTO_RENDER=True.")

    # =========================== ORIENTAÇÃO ==============================
    saved_matrix = SAVED_VIEWS.get(ACTIVE_VIEW)
    if saved_matrix:
        run(session, f"view matrix camera {saved_matrix}")
    else:
        # NOVO: mesmo motivo do script original -- "view ... pad" so considera atomos
        # exibidos pra calcular a bbox, nao cartoon. Mostra todos os atomos da cadeia MHC
        # (janela consistente mesmo com o peptideo pequeno ao lado), enquadra, depois
        # restaura o estilo (so cartoon + peptideo em esfera) antes de salvar.
        run(session, f"show #1/{MHC_CHAIN} atoms")
        run(session, "view #1 pad -0.15")
        run(session, f"hide #1/{MHC_CHAIN} atoms")
    # ======================================================================

    # =========================== RENDER ===================================
    if AUTO_RENDER:
        png_path = os.path.join(RENDER_DIR, f"{OUTPUT_NAME}.png")
        run(
            session,
            f"save {png_path} width {SAVE_WIDTH} height {SAVE_HEIGHT} "
            f"supersample {SAVE_SUPERSAMPLE}",
        )
        if AUTOCROP:
            autocrop_white(png_path)
        print(f"[SALVO] {png_path}")
        print("[FIM] Renderizacao concluida.")
    else:
        print("AUTO_RENDER=False -- so a cena foi montada, nenhum PNG foi salvo ainda.")
    # ======================================================================


main()
