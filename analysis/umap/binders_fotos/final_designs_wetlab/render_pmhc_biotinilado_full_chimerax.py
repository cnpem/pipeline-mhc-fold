"""
Script ChimeraX: renderiza pMHC_BIOTINILADO.pdb COMPLETO (as 3 cadeias,
nada removido/truncado -- ao contrario de render_pmhc_biotinilado_chimerax.py,
que so pega cadeia A ate ARG182 + cadeia C) -- favor pro colega, nao faz
parte do pipeline/analises oficiais da v6.

Cor por cadeia (decisao do usuario, 2026-10-02, atualizada no mesmo dia):
    cadeia A (MHC pesada, residuos 1-277) -- medium blue
    cadeia A, tag de biotinilacao (residuos 278 ate o fim, 294) -- laranja
    cadeia B (beta-2-microglobulina) -- roxo
    cadeia C (peptideo) -- amarelo vivo, em esferas (nao cartoon)

Como rodar (dentro do ChimeraX):
    open render_pmhc_biotinilado_full_chimerax.py
"""

import os
from chimerax.core.commands import run

# ============================== CONFIG ==================================

PDB_PATH = "/home/rocio.maidana/Documents/pMHCfold/version6/analysis/umap/binders_fotos/final_designs_wetlab/pMHC_BIOTINILADO.pdb"
OUTPUT_DIR = "/home/rocio.maidana/Documents/pMHCfold/version6/analysis/umap/binders_fotos/final_designs_wetlab/output"
OUTPUT_NAME = "pMHC_BIOTINILADO_full_colored"

CHAIN_A_COLOR = "#0000CD"  # medium blue
CHAIN_B_COLOR = "#6A1B9A"  # roxo
CHAIN_C_COLOR = "#FFEE00"  # amarelo vivo
BIOTIN_TAG_COLOR = "#FF8C00"  # laranja

BIOTIN_TAG_FIRST_RESIDUE = 278  # cadeia A, 278 ate o fim (294) = tag de biotinilacao

CARTOON_WIDTH = 2.5
CARTOON_THICKNESS = 1

SAVE_WIDTH = 4000
SAVE_HEIGHT = 4000
SAVE_SUPERSAMPLE = 4

AUTOCROP = True
AUTOCROP_MARGIN_PX = 40
AUTOCROP_ALPHA_TOLERANCE = 8

# camera capturada via 'getview' na sessao interativa (decisao do usuario,
# 2026-10-02) -- usada em vez do auto-enquadramento 'view pad'.
SAVED_CAMERA = (
    "-0.20884,-0.8577,-0.46983,-97.435,"
    "0.97119,-0.12551,-0.20258,-40.053,"
    "0.11479,-0.4986,0.8592,176.39"
)

# ============================ FIM CONFIG =================================


def autocrop_transparent(png_path, margin_px=AUTOCROP_MARGIN_PX, tolerance=AUTOCROP_ALPHA_TOLERANCE):
    """Copia literal de render_pmhc_biotinilado_chimerax.py (mesma pasta)."""
    try:
        from PIL import Image
        import numpy as np
    except ImportError as e:
        print(f"[AVISO] autocrop pulado (PIL/numpy indisponivel): {e}")
        return

    img = Image.open(png_path).convert("RGBA")
    arr = np.asarray(img)
    non_transparent = arr[:, :, 3] > tolerance
    if not non_transparent.any():
        return

    rows = np.where(non_transparent.any(axis=1))[0]
    cols = np.where(non_transparent.any(axis=0))[0]
    top, bottom = rows[0], rows[-1]
    left, right = cols[0], cols[-1]

    top = max(0, top - margin_px)
    left = max(0, left - margin_px)
    bottom = min(arr.shape[0] - 1, bottom + margin_px)
    right = min(arr.shape[1] - 1, right + margin_px)

    img.crop((left, top, right + 1, bottom + 1)).save(png_path)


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

    # --- cor por cadeia (nada removido -- complexo completo) ---
    run(session, f"color #1/A {CHAIN_A_COLOR}")
    run(session, f"color #1/A:{BIOTIN_TAG_FIRST_RESIDUE}-9999 {BIOTIN_TAG_COLOR}")
    run(session, f"color #1/B {CHAIN_B_COLOR}")
    run(session, f"color #1/C {CHAIN_C_COLOR}")

    # --- cadeia C (peptideo) como esferas (nao cartoon) ---
    run(session, "hide #1/C cartoons")
    run(session, "show #1/C atoms")
    run(session, "style #1/C sphere")

    os.makedirs(OUTPUT_DIR, exist_ok=True)

    run(session, f"view matrix camera {SAVED_CAMERA}")

    png_path = os.path.join(OUTPUT_DIR, f"{OUTPUT_NAME}.png")
    run(
        session,
        f"save {png_path} width {SAVE_WIDTH} height {SAVE_HEIGHT} "
        f"supersample {SAVE_SUPERSAMPLE} transparentBackground true",
    )
    if AUTOCROP:
        autocrop_transparent(png_path)
    print(f"[SALVO] {png_path}")
    print("[FIM] Renderizacao concluida.")


main()
