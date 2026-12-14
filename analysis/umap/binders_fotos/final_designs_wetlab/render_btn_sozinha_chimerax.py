"""
Script ChimeraX: renderiza so a cadeia D (BTN/biotina) de
pMHC_BIOTINILADO_com_biotina.pdb, isolada (cadeias A/B/C escondidas), mesmo
estilo ball-and-stick e cor de render_pmhc_biotinilado_com_biotina_chimerax.py
(carbono verde, demais elementos via byhetero) -- favor pro colega, nao faz
parte do pipeline/analises oficiais da v6.

Como rodar (dentro do ChimeraX):
    open render_btn_sozinha_chimerax.py
"""

import os
from chimerax.core.commands import run

# ============================== CONFIG ==================================

PDB_PATH = "/home/rocio.maidana/Documents/pMHCfold/version6/analysis/umap/binders_fotos/final_designs_wetlab/pMHC_BIOTINILADO_com_biotina.pdb"
OUTPUT_DIR = "/home/rocio.maidana/Documents/pMHCfold/version6/analysis/umap/binders_fotos/final_designs_wetlab/output"
OUTPUT_NAME = "BTN_sozinha"

BTN_CARBON_COLOR = "#2E7D32"  # verde -- mesma cor do BTN no render do complexo

SAVE_WIDTH = 4000
SAVE_HEIGHT = 4000
SAVE_SUPERSAMPLE = 4

AUTOCROP = True
AUTOCROP_MARGIN_PX = 40
AUTOCROP_ALPHA_TOLERANCE = 8

# camera ajustada na sessao interativa (decisao do usuario, 2026-10-02).
SAVED_CAMERA = (
    "0.32211,-0.1605,0.933,110.48,"
    "-0.83016,-0.52161,0.19687,14.489,"
    "0.45507,-0.83795,-0.30126,-11.346"
)

# ============================ FIM CONFIG =================================


def autocrop_transparent(png_path, margin_px=AUTOCROP_MARGIN_PX, tolerance=AUTOCROP_ALPHA_TOLERANCE):
    """Copia literal de render_pmhc_biotinilado_com_biotina_chimerax.py (mesma pasta)."""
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

    # --- so cadeia D (BTN) fica -- A/B/C removidas ---
    run(session, "delete #1/A,B,C")

    run(session, "show #1/D atoms")
    run(session, "style #1/D ball")
    run(session, f"color #1/D {BTN_CARBON_COLOR}")
    run(session, "color #1/D byhetero")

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
