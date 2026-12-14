"""
Script ChimeraX: monta a mesma cena de
render_pmhc_biotinilado_com_biotina_chimerax.py (cadeias A/B em surface,
cadeia C em esferas, cadeia D/BTN em sticks verde+byhetero) mas SALVA UMA
SESSAO (.cxs) em vez de renderizar PNG -- pra abrir na GUI do ChimeraX e
mexer na orientacao/posicao/transparencia na mao (o BTN ficou escondido
atras da surface da cadeia A na camera salva -- decisao do usuario,
2026-10-02: ajustar manualmente em vez de aplicar transparencia
automatica). Ja registra o alias 'getview' (= 'view matrix').

Como rodar (uma vez, fora da GUI ou dentro dela):
    open make_pmhc_biotinilado_com_biotina_session.py
    # -> gera pmhc_biotinilado_com_biotina.cxs em OUTPUT_DIR

Depois, pra abrir e mexer:
    chimerax pmhc_biotinilado_com_biotina.cxs
    # -> na linha de comando: ajuste a camera/transparencia na mao, digite
    #    'getview' e copie a linha 'view matrix camera ...' do Log.
"""

import os
from chimerax.core.commands import run

PDB_PATH = "/home/rocio.maidana/Documents/pMHCfold/version6/analysis/umap/binders_fotos/final_designs_wetlab/pMHC_BIOTINILADO_com_biotina.pdb"
SESSION_DIR = "/home/rocio.maidana/Documents/pMHCfold/version6/analysis/umap/binders_fotos/final_designs_wetlab"
SESSION_NAME = "pmhc_biotinilado_com_biotina.cxs"

CHAIN_A_COLOR = "#0000CD"  # medium blue
CHAIN_B_COLOR = "#6A1B9A"  # roxo
CHAIN_C_COLOR = "#FFEE00"  # amarelo vivo
BIOTIN_TAG_COLOR = "#FF8C00"  # laranja
BTN_CARBON_COLOR = "#2E7D32"  # verde

BIOTIN_TAG_FIRST_RESIDUE = 278

SAVED_CAMERA = (
    "-0.20884,-0.8577,-0.46983,-97.435,"
    "0.97119,-0.12551,-0.20258,-40.053,"
    "0.11479,-0.4986,0.8592,176.39"
)


def main():
    run(session, "close all")  # noqa: F821 -- session e global do ChimeraX

    run(session, f"open {PDB_PATH}")  # noqa: F821

    run(session, "set bgcolor white")
    run(session, "light soft")
    run(session, "graphics silhouettes false")

    run(session, "surface #1/A,B")
    run(session, f"color #1/A {CHAIN_A_COLOR}")
    run(session, f"color #1/A:{BIOTIN_TAG_FIRST_RESIDUE}-9999 {BIOTIN_TAG_COLOR}")
    run(session, f"color #1/B {CHAIN_B_COLOR}")

    run(session, "show #1/C atoms")
    run(session, "style #1/C sphere")
    run(session, f"color #1/C {CHAIN_C_COLOR}")

    run(session, "show #1/D atoms")
    run(session, "style #1/D stick")
    run(session, f"color #1/D {BTN_CARBON_COLOR}")
    run(session, "color #1/D byhetero")

    run(session, f"view matrix camera {SAVED_CAMERA}")

    run(session, "alias getview view matrix")

    os.makedirs(SESSION_DIR, exist_ok=True)
    session_path = os.path.join(SESSION_DIR, SESSION_NAME)
    run(session, f"save {session_path}")
    print(f"[SALVO] {session_path}")
    print("Alias 'getview' ja registrado nessa sessao -- ajuste a camera "
          "e/ou a transparencia das surfaces na mao e digite 'getview' pra "
          "ver a matriz no Log.")


main()
