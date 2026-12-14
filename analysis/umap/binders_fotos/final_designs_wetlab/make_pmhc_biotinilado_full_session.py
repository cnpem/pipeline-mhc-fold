"""
Script ChimeraX: monta a mesma cena de render_pmhc_biotinilado_full_chimerax.py
(complexo pMHC_BIOTINILADO completo -- cadeia A azul, cadeia B roxo, cadeia C
amarelo vivo em esferas) mas SALVA UMA SESSAO (.cxs) em vez de renderizar
PNG -- pra abrir na GUI do ChimeraX e mexer na orientacao/posicao das
coordenadas na mao. Ja registra o alias 'getview' (= 'view matrix'), decisao
do usuario, 2026-10-02.

Como rodar (uma vez, fora da GUI ou dentro dela):
    open make_pmhc_biotinilado_full_session.py
    # -> gera pmhc_biotinilado_full.cxs em OUTPUT_DIR

Depois, pra abrir e mexer:
    chimerax pmhc_biotinilado_full.cxs
    # -> na linha de comando: ajuste a camera na mao, digite 'getview' e
    #    copie a linha 'view matrix camera ...' do Log.
"""

import os
from chimerax.core.commands import run

PDB_PATH = "/home/rocio.maidana/Documents/pMHCfold/version6/analysis/umap/binders_fotos/final_designs_wetlab/pMHC_BIOTINILADO.pdb"
SESSION_DIR = "/home/rocio.maidana/Documents/pMHCfold/version6/analysis/umap/binders_fotos/final_designs_wetlab"
SESSION_NAME = "pmhc_biotinilado_full.cxs"

CHAIN_A_COLOR = "#1565C0"  # azul
CHAIN_B_COLOR = "#6A1B9A"  # roxo
CHAIN_C_COLOR = "#FFEE00"  # amarelo vivo

CARTOON_WIDTH = 2.5
CARTOON_THICKNESS = 1


def main():
    run(session, "close all")  # noqa: F821 -- session e global do ChimeraX

    run(session, f"open {PDB_PATH}")  # noqa: F821

    run(session, "set bgcolor white")
    run(session, "light soft")
    run(session, "graphics silhouettes false")

    run(session, "cartoon #1")
    run(
        session,
        "cartoon style protein modeHelix default arrows true "
        f"width {CARTOON_WIDTH} thickness {CARTOON_THICKNESS}",
    )
    run(session, "cartoon suppressBackboneDisplay false")
    run(session, "hide #1 atoms")

    run(session, f"color #1/A {CHAIN_A_COLOR}")
    run(session, f"color #1/B {CHAIN_B_COLOR}")
    run(session, f"color #1/C {CHAIN_C_COLOR}")

    run(session, "hide #1/C cartoons")
    run(session, "show #1/C atoms")
    run(session, "style #1/C sphere")

    run(session, "view pad 0.01")

    # NOVO: alias getview (decisao do usuario, 2026-10-02) -- digite
    # 'getview' na linha de comando depois de ajustar a camera na mao, copie
    # a linha 'view matrix camera ...' que aparecer no Log.
    run(session, "alias getview view matrix")

    os.makedirs(SESSION_DIR, exist_ok=True)
    session_path = os.path.join(SESSION_DIR, SESSION_NAME)
    run(session, f"save {session_path}")
    print(f"[SALVO] {session_path}")
    print("Alias 'getview' ja registrado nessa sessao -- ajuste a camera na "
          "mao e digite 'getview' pra ver a matriz no Log.")


main()
