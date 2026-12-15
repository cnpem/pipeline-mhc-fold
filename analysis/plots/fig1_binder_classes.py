"""
ChimeraX script: loads and colors MHC structures by binder_class (chain A =
MHC, always gray/transparent; groove ligand, if any, gray as a
sphere; other chains = binder, colored by class), for final
rendering with a high-resolution PNG.

Ports version3_09-07-2026/plots/binders_fotos/render_mhc_binder.py (PyMOL)
to ChimeraX in v6 (2026-09-08) -- same decision already made for
render_mhc_classes.py/render_mhc_classes_chimerax.py (plots/pdbs/ folder):
no PyMOL cartoon configuration matched the ChimeraX look, so it makes
more sense to write directly in ChimeraX. The helix style used here is the
same literal copy of the block from
"version6/analysis/pmhcxgraph_mhc_only/chimerax_pair_visualization/
view_pair_contacts.py" already used in render_mhc_classes_chimerax.py:

    cartoon style protein modeHelix default arrows true width 2.5 thickness 1

Data-source difference relative to v3: BINDER_CSV (binder-input/
cr_updated.csv) is a NEW run of the interface analyzer, downloaded directly in
v6 (not a copy of the v3 CSV) -- it may have new binder_class values that the
BINDER_COLORS palette below (copied from v3) does not cover; in that case the
structure comes out with DEFAULT_COLOR and a warning is printed, check the Log.
6QIO was deliberately left out of binder-input in this run (user decision,
2026-09-08): it crashed the new interface analyzer (SIGSEGV, ligand conjugated
to a cysteine -- see analysis/problematics-interface-analyzer/crashed_interfaces.csv),
with no binder_class available.

How to run (inside ChimeraX):
    open render_mhc_binder_chimerax.py
    # -> with AUTO_RENDER=False (default), aligns/colors everything and shows
    #    the scene together; the Log prints the mapping #N = PDB_ID
    # -> for EACH structure, individually (different camera per binder --
    #    user decision, 2026-09-09): 'show #N models' + 'hide <others>
    #    models' to isolate, adjust the orientation by hand, type 'getview'
    #    (alias defined below) and copy the 'view matrix camera ...' line into
    #    SAVED_VIEWS['PDB_ID'] = '...'
    # -> repeat for all structures, then set AUTO_RENDER=True
    open render_mhc_binder_chimerax.py
    # -> with AUTO_RENDER=True, generates one PNG per structure, each with its
    #    own camera (SAVED_VIEWS[pdb_id]), in RENDER_DIR
"""

import csv
import glob
import os
from chimerax.core.commands import run

# ============================== CONFIG ==================================

PDB_DIR = os.environ.get("PDB_DIR", "/home/rocio.maidana/Documents/pMHCfold/version6/analysis/umap/binders_fotos/binder-input")
BINDER_CSV = os.environ.get("BINDER_CSV", "/home/rocio.maidana/Documents/pMHCfold/version6/analysis/umap/binders_fotos/binder-input/cr_updated.csv")
RENDER_DIR = os.environ.get("RENDER_DIR", "/home/rocio.maidana/Documents/pMHCfold/version6/analysis/umap/binders_fotos/binder-output")

# copied from version3_09-07-2026/plots/binders_fotos/render_mhc_binder.py --
# a new binder_class that appears in the newly downloaded CSV and is not here
# falls back to DEFAULT_COLOR (warning printed in the Log, check it).
BINDER_COLORS = {
    "TCRa|TCRb":        "#2E7D32",
    "TCRg|TCRd":        "#81C784",
    "TCRd|TCRb":        "#4CAF50",
    "KIR3":             "#1E88E5",
    "NKG2D":            "#42A5F5",
    "KIR2":             "#1565C0",
    "CD94|NKG2A":       "#90CAF9",
    "AbH|AbL":          "#D84315",
    "ALB|AbH":          "#F06292",
    "scFv":             "#FF7043",
    "E3":               "#4A148C",
    "Echo 11":          "#8E24AA",
    "Echo 18":          "#AB47BC",
    "Echo 30":          "#CE93D8",
    "Echo 6":           "#6A1B9A",
    "UL16":             "#7E57C2",
    "US2":              "#78909C",
    "ALB":              "#AD1457",
    "TAPBP":            "#8D6E63",
    "CIDRα":            "#D81B60",
    "TFR":              "#F48FB1",
    "TNF":              "#5D4037",
    "Synthetic PfEMP1": "#C2185B",
    "PfEMP1":           "#880E4F",
    "TRACeR-I":         "#616161",
}

# binder_class values from the CSV that do not exactly match a key of
# BINDER_COLORS above (e.g.: chain order swapped) -- copied from v3;
# review if the new CSV brings other variants (see warnings in the Log).
BINDER_CLASS_ALIASES = {
    "AbL|AbH": "AbH|AbL",
}

CHAIN_A_COLOR = "#909090"  # discreet gray for chain A (MHC) -- slightly darker than the original #B0B0B0
DEFAULT_COLOR = "#9E9E9E"  # used when there is no binder_class mapped for the structure

# percentages in ChimeraX (0-100), not 0.0-1.0 like PyMOL's
# cartoon_transparency -- 50 == CHAIN_A_TRANSPARENCY=0.5 from v3.
CHAIN_A_TRANSPARENCY_PCT = 50
LIGAND_TRANSPARENCY_PCT = CHAIN_A_TRANSPARENCY_PCT

# helix style -- literal copy of the equivalent block in
# chimerax_pair_visualization/view_pair_contacts.py (same value used in
# render_mhc_classes_chimerax.py).
CARTOON_WIDTH = 2.5
CARTOON_THICKNESS = 1

SAVE_WIDTH = 4000
SAVE_HEIGHT = 4000
SAVE_SUPERSAMPLE = 4

# NEW: same autocrop as render_mhc_classes_chimerax.py (../pdbs/ folder) --
# "save" always renders on the fixed SAVE_WIDTH x SAVE_HEIGHT canvas, leaving
# white margin around the structure. Crops that margin after each
# save, leaving AUTOCROP_MARGIN_PX of breathing room. SAVE_WIDTH/HEIGHT raised to
# 4000 (from 2400) to compensate for the resolution lost in the crop.
AUTOCROP = True
AUTOCROP_MARGIN_PX = 40
AUTOCROP_WHITE_TOLERANCE = 8  # 0-255, how much a pixel can deviate from pure white and still count as background

# NEW: 'view' margin (fraction of empty space around the framed
# object, the real keyword of the ChimeraX command is 'pad', not 'padding' --
# `view padding X` raises a UserError "Expected an objects specifier or a view
# name or a keyword"; ChimeraX default is 0.05) -- reduced to tighten
# the automatic framing (used in the initial overview and in the
# per-structure fallback when SAVED_VIEWS[pdb_id] is missing). Does not affect
# a camera already saved via getview -- that one is applied literally (view
# matrix camera ...), the zoom there is whatever you chose by hand.
VIEW_PAD = 0.01

# orientations saved via 'getview' (see instructions at the top of the file) --
# NEW: one entry per pdb_id (4 uppercase letters), not a single shared
# view -- each binder ends up at a different camera position
# (user decision, 2026-09-09). Adjust the structure by hand (show only it
# via 'show #N models' / 'hide <others> models', using the
# model_num->pdb_id mapping printed in the Log), type 'getview' and paste the matrix here
# under the corresponding pdb_id key. A pdb_id with no entry here falls back
# to 'view' (frames only what is currently visible) at render time.
_SHARED_CAMERA = (
    "0.72318,-0.020558,0.69035,157.32,"
    "-0.69026,0.012462,0.72346,157.93,"
    "-0.023476,-0.99971,-0.0051784,-3.4784"
)
SAVED_VIEWS = {
    pdb_id: _SHARED_CAMERA
    for pdb_id in (
        "1QRN", "1W72", "3CII", "3IT8", "4K71", "4S0U",
        "7LLI", "7QPD", "7XXA", "8EK5", "8TMU",
    )
}
# NEW: 3CII (CD94|NKG2A) overridden with its own camera -- the shared
# one did not frame this binder well specifically (user decision,
# 2026-09-09).
SAVED_VIEWS["3CII"] = (
    "0.7226,-0.070167,0.68769,92.957,"
    "-0.68451,0.066124,0.726,93.874,"
    "-0.096407,-0.99534,-0.0002498,13.014"
)
# NEW: 3IT8 (TNF) overridden with its own camera (user decision,
# 2026-09-09).
SAVED_VIEWS["3IT8"] = (
    "0.63405,-0.20628,0.74527,121.96,"
    "-0.77246,-0.12427,0.62279,115.09,"
    "-0.035853,-0.97057,-0.23814,-23.757"
)
# NEW: 4K71 (ALB) overridden with its own camera (user decision,
# 2026-09-09).
SAVED_VIEWS["4K71"] = (
    "-0.80061,-0.16377,0.57638,99.094,"
    "-0.59273,0.075649,-0.80184,-164.99,"
    "0.087719,-0.98359,-0.15764,-23.412"
)
# NEW: 4S0U (NKG2D) overridden with its own camera (user decision,
# 2026-09-09).
SAVED_VIEWS["4S0U"] = (
    "0.55968,-0.099602,0.8227,116.8,"
    "-0.82847,-0.091102,0.55258,73.767,"
    "0.019913,-0.99085,-0.13351,-6.4302"
)
# NEW: 7LLI (TCRg|TCRd) overridden with its own camera (user decision,
# 2026-09-09).
SAVED_VIEWS["7LLI"] = (
    "0.72318,-0.020558,0.69035,136.05,"
    "-0.69026,0.012462,0.72346,166.97,"
    "-0.023476,-0.99971,-0.0051784,3.7808"
)
# NEW: 7QPD (TAPBP) overridden with its own camera (user decision,
# 2026-09-09).
SAVED_VIEWS["7QPD"] = (
    "0.93989,-0.13077,0.31547,68.537,"
    "-0.32873,-0.096193,0.93951,151.13,"
    "-0.092505,-0.98673,-0.1334,17.219"
)
# NEW: 7XXA (Echo 18) overridden with its own camera (user decision,
# 2026-09-09).
SAVED_VIEWS["7XXA"] = (
    "0.3579,0.41004,-0.83892,-142.87,"
    "0.92986,-0.23849,0.28013,61.563,"
    "-0.085204,-0.88034,-0.46664,-71.81"
)
# NEW: 8TMU (KIR2) overridden with its own camera (user decision,
# 2026-09-09).
SAVED_VIEWS["8TMU"] = (
    "0.47425,0.031966,0.87981,153.49,"
    "-0.87843,0.083899,0.47045,66.307,"
    "-0.058769,-0.99596,0.067867,19.631"
)
# NEW: 1QRN (TCRa|TCRb) overridden with its own camera (user decision,
# 2026-09-09).
SAVED_VIEWS["1QRN"] = (
    "0.7226,-0.070167,0.68769,130.86,"
    "-0.68451,0.066124,0.726,136.22,"
    "-0.096407,-0.99534,-0.0002498,-4.0198"
)
# NEW: 1W72 (AbH|AbL) overridden with its own camera (user decision,
# 2026-09-09).
SAVED_VIEWS["1W72"] = (
    "0.7226,-0.070167,0.68769,132.77,"
    "-0.68451,0.066124,0.726,124.06,"
    "-0.096407,-0.99534,-0.0002498,-3.2117"
)
# NEW: 8EK5 (scFv) overridden with its own camera (user decision,
# 2026-09-09).
SAVED_VIEWS["8EK5"] = (
    "0.68587,0.020886,0.72742,91.501,"
    "-0.72652,0.077089,0.68281,87.582,"
    "-0.041807,-0.9968,0.068046,19.801"
)

# False: only loads/aligns/colors everything together, to adjust the
# orientation by hand. True: after assembling the scene, generates one PNG per
# structure (hiding the others, fixed camera) in RENDER_DIR.
AUTO_RENDER = True

# ============================ FIM CONFIG =================================


def autocrop_white(png_path, margin_px=AUTOCROP_MARGIN_PX, tolerance=AUTOCROP_WHITE_TOLERANCE):
    """Crops the white background margin around the real content of the PNG,
    leaving margin_px of breathing room. Silent (only warns) if PIL is not
    available in this ChimeraX python, or if the image comes out entirely
    white (nothing to crop). Literal copy of
    ../pdbs/render_mhc_classes_chimerax.py."""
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


def _load_annotations(csv_path):
    """Reads the CSV (delimiter auto-detected -- the downloaded CSV may
    not be comma-separated) and returns {pdb_id (4 uppercase letters):
    {"binder_class": ..., "interface_string": ...}}."""
    ann_map = {}
    with open(csv_path, newline="", encoding="utf-8") as f:
        sample = f.read(4096)
        f.seek(0)
        try:
            dialect = csv.Sniffer().sniff(sample, delimiters=",;\t")
        except csv.Error:
            dialect = csv.excel
        reader = csv.DictReader(f, dialect=dialect)
        if "pdb_id" not in reader.fieldnames or "binder_class" not in reader.fieldnames:
            raise ValueError(
                f"Columns 'pdb_id' and/or 'binder_class' not found in {csv_path}. "
                f"Available columns: {reader.fieldnames}"
            )
        has_interface_col = "interface_string" in reader.fieldnames
        for row in reader:
            pdb_id = str(row["pdb_id"]).strip().upper()[:4]
            binder_class = str(row["binder_class"]).strip()
            interface_string = str(row["interface_string"]).strip() if has_interface_col else ""
            if pdb_id:
                ann_map[pdb_id] = {
                    "binder_class": binder_class,
                    "interface_string": interface_string,
                }
    return ann_map


def _parse_ligand_chains(interface_string):
    """interface_string has the format "SIDE1_SIDE2" (e.g.: "AC_DE"). SIDE1 is
    always chain A (MHC) plus, optionally, the groove ligand(s)
    (peptide, lipid, etc.). SIDE2 is the binder, already handled via binder_class.
    Returns the list of chain letters that are LIGAND (everything in SIDE1
    except "A" itself)."""
    if not interface_string or "_" not in interface_string:
        return []
    side1, _, _side2 = interface_string.partition("_")
    side1 = side1.strip().upper()
    return [c for c in side1 if c != "A"]


def _resolve_color(binder_class):
    if binder_class in BINDER_COLORS:
        return BINDER_COLORS[binder_class], binder_class
    alias_target = BINDER_CLASS_ALIASES.get(binder_class)
    if alias_target is not None and alias_target in BINDER_COLORS:
        return BINDER_COLORS[alias_target], alias_target
    return None, None


def _sanitize_binder_label(binder_class):
    """binder_class from the CSV may have '|' (chain order, e.g.: 'TCRa|TCRb')
    and spaces (e.g.: 'Echo 18') -- invalid/awkward in a file name.
    Used to name the final PNG as PDBID_binderclass (user decision,
    2026-09-09). None (no row in the CSV/binder_class not mapped) becomes
    'unmapped'."""
    if not binder_class:
        return "unmapped"
    return binder_class.replace("|", "-").replace(" ", "")


def _chains_in_pdb(pdb_path):
    """Chain letters (ATOM or HETATM) present in the file, in the order
    they appear."""
    chains = []
    seen = set()
    with open(pdb_path) as f:
        for line in f:
            if line.startswith("ATOM") or line.startswith("HETATM"):
                chain = line[21]
                if chain and chain not in seen:
                    seen.add(chain)
                    chains.append(chain)
    return chains


def main():
    # NEW: closes any model that was already open in the session (e.g.: from
    # a previous run of this script, or of render_mhc_classes_chimerax.py)
    # -- without this the "#1".."#N" numbering below does not necessarily
    # match what was just loaded (ChimeraX continues the numbering from
    # where it left off), and the commands by #N silently have no effect.
    run(session, "close all")  # noqa: F821 -- session is a ChimeraX global

    ann_map = _load_annotations(BINDER_CSV)

    pdb_files = sorted(glob.glob(os.path.join(PDB_DIR, "*.pdb")))
    if not pdb_files:
        raise RuntimeError(f"No .pdb file found in {PDB_DIR}")

    models = []
    for i, pdb_path in enumerate(pdb_files, start=1):
        run(session, f"open {pdb_path}")  # noqa: F821 -- session is a ChimeraX global
        pdb_id = os.path.splitext(os.path.basename(pdb_path))[0][:4]
        models.append((i, pdb_id, pdb_path))
    print(f"[INFO] {len(models)} structures loaded.")
    # NEW: model_num -> pdb_id mapping, used by hand to isolate one
    # structure at a time (show/hide) when adjusting the camera individually.
    for model_num, pdb_id, _ in models:
        print(f"  #{model_num} = {pdb_id.upper()}")

    all_spec = " ".join(f"#{n}" for n, _, _ in models)

    # --- align everything by chain A (MHC) against the first structure ---
    reference_num = models[0][0]
    for model_num, pdb_id, _ in models[1:]:
        try:
            run(session, f"matchmaker #{model_num}/A to #{reference_num}/A")
        except Exception as e:
            print(f"[WARNING] Failed to align #{model_num} ({pdb_id}): {e}")

    # --- estilo geral da cena ---
    run(session, "set bgcolor white")
    run(session, "light soft")
    run(session, "graphics silhouettes false")

    # --- cartoon (whole model, same as render_mhc_classes_chimerax.py --
    # do NOT restrict by chain here, only remove the ligand chain's cartoon
    # later, per structure specifically) + helix style ---
    run(session, f"cartoon {all_spec}")
    run(
        session,
        "cartoon style protein modeHelix default arrows true "
        f"width {CARTOON_WIDTH} thickness {CARTOON_THICKNESS}",
    )
    run(session, "cartoon suppressBackboneDisplay false")
    run(session, f"hide {all_spec} atoms")

    # --- per structure: chain A + binder in cartoon, ligand in spheres ---
    unmatched = []
    # NEW: binder_class per pdb_id, sanitized for use in a file name
    # (used in RENDER below to name each PNG as PDBID_binderclass) --
    # filled in the same loop that already resolves binder_class per structure,
    # so as not to repeat reading ann_map.
    binder_label_by_pdb = {}
    for model_num, pdb_id, pdb_path in models:
        # NEW: ann_map is keyed in uppercase (_load_annotations does
        # .upper()), but pdb_id here comes from the lowercase file name --
        # without the .upper() the lookup failed for 100% of the structures (bug
        # found 2026-09-08: all fell into "no row in the CSV" even
        # though the pdb_id was actually present in the CSV).
        ann = ann_map.get(pdb_id.upper())
        binder_class = ann["binder_class"] if ann else None
        interface_string = ann["interface_string"] if ann else ""

        ligand_chains = _parse_ligand_chains(interface_string)
        chains_in_file = _chains_in_pdb(pdb_path)
        binder_chains = [c for c in chains_in_file if c != "A" and c not in ligand_chains]

        # chain A: MHC color + transparency (cartoon)
        run(session, f"color #{model_num}/A {CHAIN_A_COLOR}")
        run(session, f"transparency #{model_num}/A {CHAIN_A_TRANSPARENCY_PCT} cartoons")

        # ligand (if any): no cartoon (spheres only), same color as the MHC
        if ligand_chains:
            lig_spec = f"#{model_num}/" + ",".join(ligand_chains)
            run(session, f"hide {lig_spec} cartoons")
            run(session, f"show {lig_spec} atoms")
            run(session, f"style {lig_spec} sphere")
            run(session, f"color {lig_spec} {CHAIN_A_COLOR}")
            run(session, f"transparency {lig_spec} {LIGAND_TRANSPARENCY_PCT} atoms")

        # binder = remaining chains (not A, not ligand)
        if binder_chains:
            binder_spec = f"#{model_num}/" + ",".join(binder_chains)
            if binder_class is None:
                unmatched.append(f"{pdb_id} (no row in the CSV)")
                run(session, f"color {binder_spec} {DEFAULT_COLOR}")
            else:
                color, matched_key = _resolve_color(binder_class)
                if color is None:
                    unmatched.append(f"{pdb_id} (binder_class {binder_class!r} not mapped)")
                    run(session, f"color {binder_spec} {DEFAULT_COLOR}")
                else:
                    run(session, f"color {binder_spec} {color}")

        binder_label_by_pdb[pdb_id.upper()] = _sanitize_binder_label(binder_class)

    if unmatched:
        print(f"[WARNING] {len(unmatched)} structure(s) with mapping issues:")
        for u in unmatched:
            print(f"  - {u}")

    # --- 'savehi' (a real command, not an alias) and 'getview' alias ---
    os.makedirs(RENDER_DIR, exist_ok=True)

    # NEW: 'savehi' with no argument could not be used without knowing by heart
    # the PDBID_binderclass name chosen in RENDER (user decision,
    # 2026-09-09) -- it became a real command (not an alias with $1) that,
    # when called with no name, detects by itself which top-level structure is
    # visible at the moment (the only one with display=True among the loaded #N) and
    # builds the name from binder_label_by_pdb. With >1 or 0 visible,
    # there is no way to guess -- it asks to isolate one ('show #N models' + 'hide
    # <others> models') or to pass the name manually ('savehi <name>').
    from chimerax.core.commands import register, CmdDesc, StringArg
    from chimerax.core.commands.cli import deregister

    model_num_to_pdb = {n: p for n, p, _ in models}

    def _cmd_savehi(session, name=None):
        if name is None:
            visible_nums = [
                n for n, _, _ in models
                if any(
                    m.id == (n,) and m.display
                    for m in session.models.list()
                )
            ]
            if len(visible_nums) != 1:
                from chimerax.core.errors import UserError
                raise UserError(
                    f"savehi with no name only works with exactly 1 structure "
                    f"visible at the moment (found {len(visible_nums)}: "
                    f"{visible_nums}) -- isolate one with 'show #N models' + "
                    f"'hide <others> models', or call 'savehi <name>' by hand."
                )
            pdb_id = model_num_to_pdb[visible_nums[0]]
            label = binder_label_by_pdb.get(pdb_id.upper(), "unmapped")
            name = f"{pdb_id.upper()}_{label}"
        png_path = os.path.join(RENDER_DIR, f"{name}.png")
        run(
            session,
            f"save {png_path} width {SAVE_WIDTH} height {SAVE_HEIGHT} "
            f"supersample {SAVE_SUPERSAMPLE}",
        )
        if AUTOCROP:
            autocrop_white(png_path)
        print(f"[SAVED] {png_path}")

    try:
        deregister("savehi")
    except Exception:
        pass
    register(
        "savehi",
        CmdDesc(optional=[("name", StringArg)]),
        _cmd_savehi,
    )

    run(session, "alias getview view matrix")
    print("Type 'savehi' (no argument) with exactly 1 structure "
          f"visible to save that structure as {RENDER_DIR}/"
          "PDBID_binderclass.png automatically, or 'savehi <name>' to "
          "choose the name by hand.")
    print("To adjust the camera of ONE binder at a time: 'show #N models' + "
          "'hide <other #N> models' (mapping above), adjust the orientation "
          "by hand, type 'getview' -- copy the first line ('view matrix "
          "camera ...') that appears in the Log into a new entry in "
          "SAVED_VIEWS under the corresponding pdb_id key (e.g.: SAVED_VIEWS['9ABC'] = "
          "'...'). Repeat for each structure; once all have an entry, "
          "set AUTO_RENDER=True and run again to generate the final PNGs, "
          "each with its own camera.")

    # =========================== ORIENTATION ==============================
    # NEW: if all loaded structures have the SAME camera in
    # SAVED_VIEWS (user case, 2026-09-09 -- a single camera
    # shared by all binders), applies it already in the general view
    # (AUTO_RENDER=False) too, not only inside the RENDER loop -- without
    # this, opening the script with AUTO_RENDER=False always showed the
    # generic auto-framing (view pad), never the chosen camera.
    # If the saved cameras diverge between structures (one per binder) or
    # one is missing, there is no way to apply a single global one here -- it
    # falls back to auto-framing, the per-structure camera only appears in
    # the final RENDER anyway.
    _matrices = {SAVED_VIEWS.get(pdb_id.upper()) for _, pdb_id, _ in models}
    if len(_matrices) == 1 and None not in _matrices:
        run(session, f"view matrix camera {_matrices.pop()}")
    else:
        run(session, f"view pad {VIEW_PAD}")
    # ======================================================================

    # =========================== RENDER ===================================
    if AUTO_RENDER:
        missing_view = []
        for model_num, pdb_id, _ in models:
            others = " ".join(f"#{n}" for n, _, _ in models if n != model_num)
            run(session, f"show #{model_num} models")
            if others:
                run(session, f"hide {others} models")

            # NEW: view per structure (no longer a single ACTIVE_VIEW for
            # all) -- each binder ends up at a different camera position
            # (user decision, 2026-09-09). With no entry in SAVED_VIEWS
            # for the pdb_id, falls back to "view" (frames only what is
            # currently visible, which here is only this structure).
            saved_matrix = SAVED_VIEWS.get(pdb_id.upper())
            if saved_matrix:
                run(session, f"view matrix camera {saved_matrix}")
            else:
                missing_view.append(pdb_id.upper())
                run(session, f"view pad {VIEW_PAD}")

            # NEW: PNG name = PDBID_binderclass (user decision,
            # 2026-09-09), not just PDBID -- uses binder_label_by_pdb
            # filled in when coloring each structure.
            label = binder_label_by_pdb.get(pdb_id.upper(), "unmapped")
            png_path = os.path.join(RENDER_DIR, f"{pdb_id.upper()}_{label}.png")
            run(
                session,
                f"save {png_path} width {SAVE_WIDTH} height {SAVE_HEIGHT} "
                f"supersample {SAVE_SUPERSAMPLE}",
            )
            if AUTOCROP:
                autocrop_white(png_path)
            print(f"[SAVED] {png_path}")
        run(session, f"show {all_spec} models")
        if missing_view:
            print(f"[WARNING] {len(missing_view)} structure(s) with no entry in "
                  f"SAVED_VIEWS, rendered with the 'view' fallback "
                  f"(auto-framing, camera not chosen by hand): "
                  f"{', '.join(missing_view)}")
        print("[DONE] Rendering complete.")
    else:
        print("AUTO_RENDER=False -- only the scene with all structures together "
              "was assembled, no PNG has been saved yet.")
    # ======================================================================


main()
