"""
Script ChimeraX: monta a mesma cena de render_pmhc_biotinilado_chimerax.py
(cadeia A truncada em ARG182 + cadeia C/peptideo, cinza escuro, cadeia B
removida) mas SALVA UMA SESSAO (.cxs) em vez de renderizar PNG -- pra abrir
na GUI do ChimeraX e mexer na orientacao/posicao das coordenadas na mao.

Como rodar (uma vez, fora da GUI ou dentro dela):
    open make_pmhc_biotinilado_session.py
    # -> gera pmhc_biotinilado.cxs em OUTPUT_DIR

Depois, pra abrir e mexer:
    chimerax pmhc_biotinilado.cxs
"""

import os
from chimerax.core.commands import run

PDB_PATH = "/home/rocio.maidana/Documents/pMHCfold/version6/analysis/umap/binders_fotos/final_designs_wetlab/pMHC_BIOTINILADO.pdb"
SESSION_DIR = "/home/rocio.maidana/Documents/pMHCfold/version6/analysis/umap/binders_fotos/final_designs_wetlab"
SESSION_NAME = "pmhc_biotinilado.cxs"

CHAIN_A_LAST_RESIDUE = 182  # ARG182 -- fim do groove MHC
PMHC_COLOR = "#606060"  # mesmo cinza escuro do render final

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

    run(session, "delete #1/B")
    run(session, f"delete #1/A:{CHAIN_A_LAST_RESIDUE + 1}-9999")
    run(session, f"color #1/A,C {PMHC_COLOR}")

    run(session, "view pad 0.01")

    os.makedirs(SESSION_DIR, exist_ok=True)
    session_path = os.path.join(SESSION_DIR, SESSION_NAME)
    run(session, f"save {session_path}")
    print(f"[SALVO] {session_path}")


main()
