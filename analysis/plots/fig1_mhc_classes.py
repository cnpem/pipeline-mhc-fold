"""
ChimeraX script: loads, aligns and colors MHC structures by functional
class, for final rendering with a high-resolution PNG.

Replaces the PyMOL attempt (render_mhc_classes.py, same folder) --
user decision, 2026-09-08: no combination of
cartoon_cylindrical_helices/cartoon_oval_length/cartoon_oval_width in PyMOL
faithfully reproduced the ChimeraX look, so the helix is done directly in
ChimeraX. The helix style used here is a literal copy of the block from
"version6/analysis/pmhcxgraph_mhc_only/chimerax_pair_visualization/
view_pair_contacts.py":

    cartoon style protein modeHelix default arrows true width 2.5 thickness 1

The rest of the logic (structure list, pdb_id -> mapped_class map,
COLOR_CLASS palette, ligand detection) is adapted from render_mhc_classes.py
(PyMOL) -- matchmaker plays the role of cmd.align (superposition of all
structures against the first one).

How to run (inside ChimeraX):
    open render_mhc_classes_chimerax.py
    # -> with AUTO_RENDER=False (default), only aligns/colors and shows
    #    everything together; adjust the scene orientation by hand, then type
    #    'getview' (alias defined below) to print the current camera matrix in
    #    the Log
    # -> copy the 'view matrix camera ...' line into a new entry in
    #    SAVED_VIEWS, point ACTIVE_VIEW to it, set AUTO_RENDER=True
    open render_mhc_classes_chimerax.py
    # -> with AUTO_RENDER=True, generates one PNG per structure (same camera,
    #    one structure visible at a time) in RENDER_DIR
"""

import csv
import glob
import os
from chimerax.core.commands import run

# ============================== CONFIG ==================================

PDB_DIR = os.environ.get("PDB_DIR", "/home/rocio.maidana/Documents/pMHCfold/version6/analysis/umap/pdbs/input")
ANNOTATIONS_CSV = os.environ.get("ANNOTATIONS_CSV", "/home/rocio.maidana/Documents/pMHCfold/version6/pdb_data/filter/step9/pdb/step9_annotations.csv")
RENDER_DIR = os.environ.get("RENDER_DIR", "/home/rocio.maidana/Documents/pMHCfold/version6/analysis/umap/pdbs/mhc_grooves")

# fixed -- all files in PDB_DIR are step9/pdb/1_mhc_only (*_mhc_groove.pdb)
# or step9/pdb/4_mhc_ligands (*_mhc_ligands.pdb), always only chain A for MHC
# (confirmed by scanning chains in the current 13 files -- unlike
# 5_mhc_complex used in view_pair_contacts.py, where the MHC chain letter
# can vary and needs to be resolved by sequence identity).
MHC_CHAIN = "A"

# same fixed palette as the project (plot_scatter_universal.py and the other
# helix/cavity/pmhcxgraph analyses) -- duplicated locally here by
# convention (analysis scripts do not import from each other in the project).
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
FALLBACK_COLOR = "#888888"  # used when there is no class mapped for the structure

# ligand (real peptide or small heteroatom) -- chain different from the MHC,
# but only counts as a ligand if it has few residues (none of the current 13
# files has a TCR/antibody-type binder, at most MHC + 1 ligand).
LIGAND_COLOR = "grey"
LIGAND_ATOM_RADIUS_OFFSET = -0.5
LIGAND_MAX_RESIDUES = 30

# helix style -- literal copy of the equivalent block in
# chimerax_pair_visualization/view_pair_contacts.py.
CARTOON_WIDTH = 2.5
CARTOON_THICKNESS = 1

SAVE_WIDTH = 4000
SAVE_HEIGHT = 4000
SAVE_SUPERSAMPLE = 4

# NEW: "view ... pad" adjusts the zoom to the viewport (not always square),
# but "save" always renders on the fixed SAVE_WIDTH x SAVE_HEIGHT canvas --
# white margin is left over when the structure's proportion does not match
# the canvas's. AUTOCROP crops that white background margin after each save,
# leaving AUTOCROP_MARGIN_PX of breathing room on each side.
AUTOCROP = True
AUTOCROP_MARGIN_PX = 40
AUTOCROP_WHITE_TOLERANCE = 8  # 0-255, how much a pixel can deviate from pure white and still count as background

# orientations saved via 'getview' (see instructions at the top of the file) --
# add a new entry after adjusting the camera by hand, without deleting the
# old ones, and only change ACTIVE_VIEW to choose which to apply.
SAVED_VIEWS = {
    "view_2026-09-08": (
        "0.98298,-0.096983,0.15605,24.867,"
        "-0.13965,-0.9463,0.29159,41.798,"
        "0.11939,-0.30842,-0.94373,-109.02"
    ),
    "view_2026-09-08_v2": (
        "0.98978,0.075742,0.12085,19.296,"
        "0.046026,-0.97163,0.23202,33.312,"
        "0.135,-0.22409,-0.96518,-112.35"
    ),
    "view_2026-09-10": (
        "0.98697,0.082368,0.13828,23.421,"
        "0.040246,-0.95814,0.2835,40.809,"
        "0.15584,-0.27424,-0.94896,-110.94"
    ),
}
ACTIVE_VIEW = "view_2026-09-10"

# False: only loads/aligns/colors everything together, to adjust the
# orientation by hand. True: after assembling the scene, generates one PNG per
# structure (hiding the others, fixed camera) in RENDER_DIR.
AUTO_RENDER = True

# ============================ FIM CONFIG =================================


def autocrop_white(png_path, margin_px=AUTOCROP_MARGIN_PX, tolerance=AUTOCROP_WHITE_TOLERANCE):
    """Crops the white background margin around the real content of the PNG,
    leaving margin_px of breathing room. Silent (only warns) if PIL is not
    available in this ChimeraX python, or if the image comes out entirely
    white (nothing to crop)."""
    try:
        from PIL import Image
        import numpy as np
    except ImportError as e:
        print(f"[WARNING] autocrop skipped (PIL/numpy unavailable): {e}")
        return

    img = Image.open(png_path).convert("RGB")
    arr = np.asarray(img)
    non_white = np.any(arr < (255 - tolerance), axis=2)
    if not non_white.any():
        return  # blank image -- nothing to crop

    rows = np.where(non_white.any(axis=1))[0]
    cols = np.where(non_white.any(axis=0))[0]
    top, bottom = rows[0], rows[-1]
    left, right = cols[0], cols[-1]

    top = max(0, top - margin_px)
    left = max(0, left - margin_px)
    bottom = min(arr.shape[0] - 1, bottom + margin_px)
    right = min(arr.shape[1] - 1, right + margin_px)

    img.crop((left, top, right + 1, bottom + 1)).save(png_path)


def find_ligand_chain(pdb_path, mhc_chain, max_residues=LIGAND_MAX_RESIDUES):
    """Finds the ligand chain (ATOM or HETATM) different from the MHC chain,
    scanning the pdb directly. Returns None if no chain with few residues
    (ligand) besides the MHC is found."""
    residues_by_chain = {}
    with open(pdb_path) as f:
        for line in f:
            if line.startswith("ATOM") or line.startswith("HETATM"):
                chain = line[21]
                if chain and chain != mhc_chain:
                    resnum = line[22:26]
                    residues_by_chain.setdefault(chain, set()).add(resnum)

    for chain, resnums in residues_by_chain.items():
        if len(resnums) <= max_residues:
            return chain
    return None


def get_mapped_class(pdb_id, csv_path):
    """mapped_class from the pdb_id's row (4 letters, case-insensitive) in
    step9_annotations.csv. None if not found."""
    with open(csv_path, newline="") as f:
        for row in csv.DictReader(f):
            if row["pdb_id"].lower() == pdb_id.lower():
                return row["mapped_class"]
    return None


def main():
    # NEW: closes any model that was already open in the session (e.g.: from
    # a previous run of this script) -- without this the "#1".."#N"
    # numbering below does not necessarily match what was just loaded
    # (ChimeraX continues the numbering from where it left off), and the
    # commands by #N silently have no effect.
    run(session, "close all")  # noqa: F821 -- session is a ChimeraX global

    pdb_files = sorted(glob.glob(os.path.join(PDB_DIR, "*.pdb")))
    if not pdb_files:
        raise RuntimeError(f"No .pdb file found in {PDB_DIR}")

    # (model_number, pdb_id, path) in the order each file was
    # opened -- ChimeraX numbers models #1, #2, ... in 'open' order.
    models = []
    for i, pdb_path in enumerate(pdb_files, start=1):
        run(session, f"open {pdb_path}")  # noqa: F821 -- session is a ChimeraX global
        pdb_id = os.path.splitext(os.path.basename(pdb_path))[0][:4]
        models.append((i, pdb_id, pdb_path))
    print(f"[INFO] {len(models)} structures loaded.")

    all_spec = " ".join(f"#{n}" for n, _, _ in models)

    # --- align everything against the first loaded structure ---
    reference_num = models[0][0]
    for model_num, pdb_id, _ in models[1:]:
        try:
            run(session, f"matchmaker #{model_num} to #{reference_num}")
        except Exception as e:
            print(f"[WARNING] Failed to align #{model_num} ({pdb_id}): {e}")

    # --- estilo geral da cena ---
    run(session, "set bgcolor white")
    run(session, "light soft")
    run(session, "graphics silhouettes false")

    # --- cartoon + helix style (literal copy of view_pair_contacts.py) ---
    run(session, f"cartoon {all_spec}")
    run(
        session,
        "cartoon style protein modeHelix default arrows true "
        f"width {CARTOON_WIDTH} thickness {CARTOON_THICKNESS}",
    )
    run(session, "cartoon suppressBackboneDisplay false")
    run(session, f"hide {all_spec} atoms")

    # --- color: MHC chain by class, ligand (if any) by atom ---
    unmatched = []
    ligand_chain_by_model = {}  # NEW: to restore the style after framing in the render loop
    mapped_class_by_model = {}  # NEW: to name the PNG as PDBID_FAMILY.png
    for model_num, pdb_id, pdb_path in models:
        mapped_class = get_mapped_class(pdb_id, ANNOTATIONS_CSV)
        mapped_class_by_model[model_num] = mapped_class
        color = COLOR_CLASS.get(mapped_class, FALLBACK_COLOR)
        if mapped_class not in COLOR_CLASS:
            unmatched.append(pdb_id)
        run(session, f"color #{model_num}/{MHC_CHAIN} {color}")

        lig_chain = find_ligand_chain(pdb_path, MHC_CHAIN)
        ligand_chain_by_model[model_num] = lig_chain
        if lig_chain is not None:
            lig_spec = f"#{model_num}/{lig_chain}"
            run(session, f"show {lig_spec} atoms")
            run(session, f"style {lig_spec} sphere")
            run(session, f"size {lig_spec} atomRadius {LIGAND_ATOM_RADIUS_OFFSET}")
            run(session, f"color {lig_spec} {LIGAND_COLOR}")
            # NEW: colors the heteroatoms (N, O, S, ...) by element on top
            # of the base gray -- only carbon stays gray, same as the
            # "neutral carbon, CPK heteroatom" pattern already used for the
            # highlighted residues in view_pair_contacts.py ("color sel byhetero").
            run(session, f"color {lig_spec} byhetero")

    if unmatched:
        print(f"[WARNING] {len(unmatched)} structures with no mapped class (neutral color): {unmatched}")

    # --- 'savehi <name>' and 'getview' alias (same convention as view_pair_contacts.py) ---
    os.makedirs(RENDER_DIR, exist_ok=True)
    run(
        session,
        f"alias savehi save {RENDER_DIR}/$1.png "
        f"width {SAVE_WIDTH} height {SAVE_HEIGHT} supersample {SAVE_SUPERSAMPLE}",
    )
    run(session, "alias getview view matrix")
    print(f"Type 'savehi <name>' to save a PNG at {RENDER_DIR}/<name>.png.")
    print("After adjusting the orientation by hand, type 'getview' -- copy the "
          "first line ('view matrix camera ...') that appears in the Log into "
          "a new entry in SAVED_VIEWS, point ACTIVE_VIEW to it and "
          "set AUTO_RENDER=True to generate the final PNGs.")

    # =========================== ORIENTATION ==============================
    saved_matrix = SAVED_VIEWS.get(ACTIVE_VIEW)
    if saved_matrix:
        run(session, f"view matrix camera {saved_matrix}")
    else:
        run(session, f"view {all_spec}")
    # ======================================================================

    # =========================== RENDER ===================================
    if AUTO_RENDER:
        failed = []
        for model_num, pdb_id, _ in models:
            others = " ".join(f"#{n}" for n, _, _ in models if n != model_num)
            run(session, f"show #{model_num} models")
            if others:
                run(session, f"hide {others} models")
            # NEW: ChimeraX's "view ... pad" only considers displayed ATOMS
            # to compute the bbox, not the cartoon -- if only the (small)
            # ligand had visible atoms, the framing ended up stuck to
            # it; if no atom was visible (structures with no
            # ligand), "view" failed. Fix: shows ALL atoms of the
            # MHC chain to compute the bbox of the whole structure (same
            # scale for all, with or without a ligand), then restores the
            # style (cartoon + ligand only, no MHC atoms) before saving.
            lig_chain = ligand_chain_by_model.get(model_num)
            try:
                run(session, f"show #{model_num} atoms")
                run(session, f"view #{model_num} pad -0.15")
            except Exception as e:
                print(f"[WARNING] Failed to frame #{model_num} ({pdb_id}): {e}")
                run(session, f"hide #{model_num} atoms")
                if lig_chain is not None:
                    run(session, f"show #{model_num}/{lig_chain} atoms")
                failed.append(pdb_id)
                continue
            run(session, f"hide #{model_num} atoms")
            if lig_chain is not None:
                run(session, f"show #{model_num}/{lig_chain} atoms")
            family = (mapped_class_by_model.get(model_num) or "unknown").replace(" ", "_")
            png_path = os.path.join(RENDER_DIR, f"{pdb_id.upper()}_{family}.png")
            run(
                session,
                f"save {png_path} width {SAVE_WIDTH} height {SAVE_HEIGHT} "
                f"supersample {SAVE_SUPERSAMPLE}",
            )
            if AUTOCROP:
                autocrop_white(png_path)
            print(f"[SAVED] {png_path}")
        run(session, f"show {all_spec} models")
        if failed:
            print(f"[WARNING] {len(failed)} structure(s) not rendered: {failed}")
        print("[DONE] Rendering complete.")
    else:
        print("AUTO_RENDER=False -- only the scene with all structures together "
              "was assembled, no PNG has been saved yet.")
    # ======================================================================


main()
