"""
Script ChimeraX: renderiza pMHC_BIOTINILADO.pdb no mesmo estilo dos binders
de wet-lab (render_wetlab_binders_chimerax.py, mesma pasta) -- favor pro
colega, nao faz parte do pipeline/analises oficiais da v6.

Selecao de cadeia/trecho (decisao do usuario, 2026-10-02): cadeia A truncada
em ARG182 (o groove MHC termina ali -- residuos depois disso sao
tag/linker de biotinilacao, fora do escopo do render) + cadeia C (peptideo).
Cadeia B (beta-2-microglobulina) descartada. Tudo em cinza solido, mais
escuro que o cinza dos binders (#909090) pra diferenciar visualmente as
duas pecas no mesmo conjunto de imagens.

Como rodar (dentro do ChimeraX):
    open render_pmhc_biotinilado_chimerax.py
"""

import os
from chimerax.core.commands import run

# ============================== CONFIG ==================================

PDB_PATH = "/home/rocio.maidana/Documents/pMHCfold/version6/analysis/umap/binders_fotos/final_designs_wetlab/pMHC_BIOTINILADO.pdb"
OUTPUT_DIR = "/home/rocio.maidana/Documents/pMHCfold/version6/analysis/umap/binders_fotos/final_designs_wetlab/output"
OUTPUT_NAME = "pMHC_BIOTINILADO"

CHAIN_A_LAST_RESIDUE = 182  # ARG182 -- fim do groove MHC, resto da cadeia A e tag de biotinilacao

PMHC_COLOR = "#606060"  # cinza mais escuro que BINDER_COLOR (#909090) de render_wetlab_binders_chimerax.py

CARTOON_WIDTH = 2.5
CARTOON_THICKNESS = 1

SAVE_WIDTH = 4000
SAVE_HEIGHT = 4000
SAVE_SUPERSAMPLE = 4

AUTOCROP = True
AUTOCROP_MARGIN_PX = 40
AUTOCROP_ALPHA_TOLERANCE = 8

VIEW_PAD = 0.01

# camera capturada via 'view matrix' na sessao interativa (decisao do
# usuario, 2026-10-02) -- usada em vez do auto-enquadramento 'view pad'.
SAVED_CAMERA = (
    "0.2316,-0.26869,-0.93497,-128.41,"
    "0.046258,0.96305,-0.2653,-32.713,"
    "0.97171,0.018196,0.23548,23.92"
)

# ============================ FIM CONFIG =================================


def autocrop_transparent(png_path, margin_px=AUTOCROP_MARGIN_PX, tolerance=AUTOCROP_ALPHA_TOLERANCE):
    """Copia literal de render_wetlab_binders_chimerax.py (mesma pasta)."""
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

    # --- so cadeia A ate ARG182 + cadeia C (peptideo); cadeia B removida ---
    run(session, "delete #1/B")
    run(session, f"delete #1/A:{CHAIN_A_LAST_RESIDUE + 1}-9999")
    run(session, f"color #1/A,C {PMHC_COLOR}")

    # --- cadeia C (peptideo) como esferas (nao cartoon) -- decisao do
    # usuario, 2026-10-02 ---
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
