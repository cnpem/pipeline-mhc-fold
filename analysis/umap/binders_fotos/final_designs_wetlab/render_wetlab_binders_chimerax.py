"""
Script ChimeraX: renderiza so a cadeia A (binder desenhado) de 1 variante
AF2 por design dos 16 designs finais de wet-lab (zip final_designs_wetlab.zip,
favor pra outro colega -- nao faz parte do pipeline/analises oficiais da v6).
Cadeia B (pMHC alvo) e descartada antes do render (nao e mostrada). Tudo em
cinza solido, sem paleta de binder_class -- decisao do usuario, 2026-10-02.

Adaptado de ../render_mhc_binder_chimerax.py (mesmo estilo de cartoon/helice,
mesmo autocrop de PNG), removendo tudo que dependia do CSV de binder_class
(nao existe anotacao pra esses designs) e a logica de camera salva por
pdb_id (nao ha SAVED_VIEWS pra esses -- usa auto-enquadramento 'view pad').

Selecao da variante por design: cada um dos 16 designs (prefixo
tcr_binder_run3-N_XXX) tem 1 a 4 predicoes AF2 no zip; o B-factor nao e
pLDDT consistente em todos os arquivos (varios tem B=0.00 fixo), entao a
selecao e so a primeira variante em ordem alfabetica (deterministico, nao
uma escolha por confianca -- render e so favor visual, nao analise).

Como rodar (dentro do ChimeraX):
    open render_wetlab_binders_chimerax.py
    # -> com AUTO_RENDER=True (default), gera um PNG por design em OUTPUT_DIR
"""

import glob
import os
import re
from chimerax.core.commands import run

# ============================== CONFIG ==================================

PDB_DIR = "/home/rocio.maidana/Documents/pMHCfold/version6/analysis/umap/binders_fotos/final_designs_wetlab"
OUTPUT_DIR = "/home/rocio.maidana/Documents/pMHCfold/version6/analysis/umap/binders_fotos/final_designs_wetlab/output"

BINDER_COLOR = "#909090"  # mesmo cinza discreto usado pra cadeia A (MHC) em render_mhc_binder_chimerax.py

CARTOON_WIDTH = 2.5
CARTOON_THICKNESS = 1

SAVE_WIDTH = 4000
SAVE_HEIGHT = 4000
SAVE_SUPERSAMPLE = 4

AUTOCROP = True
AUTOCROP_MARGIN_PX = 40
AUTOCROP_ALPHA_TOLERANCE = 8  # 0-255, abaixo disso um pixel conta como fundo (transparente)

VIEW_PAD = 0.01

AUTO_RENDER = True

# ============================ FIM CONFIG =================================


def autocrop_transparent(png_path, margin_px=AUTOCROP_MARGIN_PX, tolerance=AUTOCROP_ALPHA_TOLERANCE):
    """Recorta a margem de fundo transparente ao redor do conteudo real do
    PNG (canal alfa, nao mais limiar de branco -- fundo agora e
    transparente, ver 'transparentBackground true' no save), deixando
    margin_px de respiro."""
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


def _select_one_variant_per_design(pdb_dir):
    """Agrupa os arquivos pelo prefixo antes de '_packed' (= design unico,
    ex. 'tcr_binder_run3-8_234') e devolve {prefixo: caminho} com a primeira
    variante em ordem alfabetica de cada grupo."""
    all_files = sorted(glob.glob(os.path.join(pdb_dir, "*.pdb")))
    groups = {}
    for f in all_files:
        prefix = re.sub(r"_packed.*", "", os.path.basename(f))
        groups.setdefault(prefix, []).append(f)
    return {prefix: files[0] for prefix, files in sorted(groups.items())}


def main():
    run(session, "close all")  # noqa: F821 -- session e global do ChimeraX

    selected = _select_one_variant_per_design(PDB_DIR)
    if not selected:
        raise RuntimeError(f"Nenhum arquivo .pdb encontrado em {PDB_DIR}")

    models = []
    for i, (prefix, pdb_path) in enumerate(selected.items(), start=1):
        run(session, f"open {pdb_path}")  # noqa: F821
        models.append((i, prefix, pdb_path))
    print(f"[INFO] {len(models)} designs carregados (1 variante cada).")
    for model_num, prefix, pdb_path in models:
        print(f"  #{model_num} = {prefix}  <-  {os.path.basename(pdb_path)}")

    all_spec = " ".join(f"#{n}" for n, _, _ in models)

    run(session, "set bgcolor white")
    run(session, "light soft")
    run(session, "graphics silhouettes false")

    run(session, f"cartoon {all_spec}")
    run(
        session,
        "cartoon style protein modeHelix default arrows true "
        f"width {CARTOON_WIDTH} thickness {CARTOON_THICKNESS}",
    )
    run(session, "cartoon suppressBackboneDisplay false")
    run(session, f"hide {all_spec} atoms")

    # --- so a cadeia A (binder) fica visivel; cadeia B (pMHC) e removida ---
    for model_num, prefix, pdb_path in models:
        run(session, f"delete #{model_num}/B")
        run(session, f"color #{model_num}/A {BINDER_COLOR}")

    os.makedirs(OUTPUT_DIR, exist_ok=True)

    run(session, f"view pad {VIEW_PAD}")

    # =========================== RENDER ===================================
    if AUTO_RENDER:
        for model_num, prefix, _ in models:
            others = " ".join(f"#{n}" for n, _, _ in models if n != model_num)
            run(session, f"show #{model_num} models")
            if others:
                run(session, f"hide {others} models")

            run(session, f"view pad {VIEW_PAD}")

            png_path = os.path.join(OUTPUT_DIR, f"{prefix}.png")
            run(
                session,
                f"save {png_path} width {SAVE_WIDTH} height {SAVE_HEIGHT} "
                f"supersample {SAVE_SUPERSAMPLE} transparentBackground true",
            )
            if AUTOCROP:
                autocrop_transparent(png_path)
            print(f"[SALVO] {png_path}")
        run(session, f"show {all_spec} models")
        print("[FIM] Renderizacao concluida.")
    else:
        print("AUTO_RENDER=False -- so a cena com todos os designs foi "
              "montada, nenhum PNG foi salvo ainda.")
    # ======================================================================


main()
