"""
Script ChimeraX: renderiza pMHC_BIOTINILADO_com_biotina.pdb (mesmo complexo
de pMHC_BIOTINILADO.pdb + cadeia D = BTN/biotina ligada), na MESMA posicao
de camera e MESMAS cores por cadeia de
render_pmhc_biotinilado_full_chimerax.py, mas com representacao diferente
(decisao do usuario, 2026-10-02):
    cadeia A (MHC pesada + tag laranja) e cadeia B (beta-2-microglobulina)
        -- SURFACE (nao cartoon)
    cadeia C (peptideo) -- esferas (igual ao render completo)
    cadeia D (BTN/biotina) -- ball-and-stick, carbono verde, demais
        elementos pela cor padrao de heteroatomo (O vermelho, N azul, S
        amarelo -- comando 'color byhetero', que preserva a cor ja aplicada
        no carbono)

Como rodar (dentro do ChimeraX):
    open render_pmhc_biotinilado_com_biotina_chimerax.py
"""

import os
from chimerax.core.commands import run

# ============================== CONFIG ==================================

PDB_PATH = "/home/rocio.maidana/Documents/pMHCfold/version6/analysis/umap/binders_fotos/final_designs_wetlab/pMHC_BIOTINILADO_com_biotina.pdb"
OUTPUT_DIR = "/home/rocio.maidana/Documents/pMHCfold/version6/analysis/umap/binders_fotos/final_designs_wetlab/output"
OUTPUT_NAME = "pMHC_BIOTINILADO_com_biotina"

CHAIN_A_COLOR = "#0000CD"  # medium blue
CHAIN_B_COLOR = "#6A1B9A"  # roxo
CHAIN_C_COLOR = "#FFEE00"  # amarelo vivo
BIOTIN_TAG_COLOR = "#FF8C00"  # laranja -- mesma cor da tag em render_pmhc_biotinilado_full_chimerax.py
BTN_CARBON_COLOR = "#2E7D32"  # verde -- carbono do BTN (demais elementos via byhetero)

BIOTIN_TAG_FIRST_RESIDUE = 278  # cadeia A, 278 ate o fim (294) = tag de biotinilacao

SAVE_WIDTH = 4000
SAVE_HEIGHT = 4000
SAVE_SUPERSAMPLE = 4

AUTOCROP = True
AUTOCROP_MARGIN_PX = 40
AUTOCROP_ALPHA_TOLERANCE = 8

# camera ajustada na sessao interativa (pmhc_biotinilado_com_biotina.cxs)
# pra revelar o BTN atras da surface da cadeia A -- decisao do usuario,
# 2026-10-02 (substitui a camera equivalente ao render_full, que deixava o
# BTN escondido).
SAVED_CAMERA = (
    "-0.43472,-0.89893,-0.054207,-8.1668,"
    "0.47548,-0.17799,-0.86153,-207.45,"
    "0.76481,-0.4003,0.50481,125.05"
)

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

    run(session, f"open {PDB_PATH}")  # noqa: F821

    run(session, "set bgcolor white")
    run(session, "light soft")
    run(session, "graphics silhouettes false")

    # --- cadeias A e B: surface ---
    run(session, "surface #1/A,B")
    run(session, f"color #1/A {CHAIN_A_COLOR}")
    run(session, f"color #1/A:{BIOTIN_TAG_FIRST_RESIDUE}-9999 {BIOTIN_TAG_COLOR}")
    run(session, f"color #1/B {CHAIN_B_COLOR}")

    # --- cadeia C (peptideo): esferas ---
    run(session, "show #1/C atoms")
    run(session, "style #1/C sphere")
    run(session, f"color #1/C {CHAIN_C_COLOR}")

    # --- cadeia D (BTN/biotina): ball-and-stick, carbono verde + byhetero
    # (decisao do usuario, 2026-10-02 -- era so stick antes) ---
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
