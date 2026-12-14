"""
Script ChimeraX: renderiza 1BIA.cif (estreptavidina) em cartoon, no mesmo
laranja usado na tag de biotinilacao de pMHC_BIOTINILADO
(render_pmhc_biotinilado_full_chimerax.py, mesma pasta) -- favor pro colega,
nao faz parte do pipeline/analises oficiais da v6.

Como rodar (dentro do ChimeraX):
    open render_1bia_chimerax.py
"""

import os
from chimerax.core.commands import run

# ============================== CONFIG ==================================

CIF_PATH = "/home/rocio.maidana/Documents/pMHCfold/version6/analysis/umap/binders_fotos/final_designs_wetlab/1BIA.cif"
OUTPUT_DIR = "/home/rocio.maidana/Documents/pMHCfold/version6/analysis/umap/binders_fotos/final_designs_wetlab/output"
OUTPUT_NAME = "1BIA"

COLOR = "#FF8C00"  # mesmo laranja da tag de biotinilacao (BIOTIN_TAG_COLOR)

CARTOON_WIDTH = 2.5
CARTOON_THICKNESS = 1

SAVE_WIDTH = 4000
SAVE_HEIGHT = 4000
SAVE_SUPERSAMPLE = 4

AUTOCROP = True
AUTOCROP_MARGIN_PX = 40
AUTOCROP_ALPHA_TOLERANCE = 8

VIEW_PAD = 0.01

# ============================ FIM CONFIG =================================


def autocrop_transparent(png_path, margin_px=AUTOCROP_MARGIN_PX, tolerance=AUTOCROP_ALPHA_TOLERANCE):
    """Copia literal de render_pmhc_biotinilado_full_chimerax.py (mesma pasta)."""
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

    run(session, f"open {CIF_PATH}")  # noqa: F821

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

    run(session, f"color #1 {COLOR}")

    os.makedirs(OUTPUT_DIR, exist_ok=True)

    run(session, f"view pad {VIEW_PAD}")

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
