"""
ChimeraX script: visualizes the conserved contacts (comp > 0, frame > 0) of
the MHCXGraph pairwise graph between two structures, over their respective
complete structures (5_mhc_complex).

How to run:
  ChimeraX --script view_pair_contacts.py
  (or inside ChimeraX: open view_pair_contacts.py)

Edit the CONFIG section below to change the structure pair / json / colors /
orientation. The ORIENTATION section at the end is the place to tweak `view`/`turn`."""

import csv
import json
import os
import re
from chimerax.core.commands import run

# ============================== CONFIG ==================================

MHC_COMPLEX_DIR = os.environ.get("MHC_COMPLEX_DIR", "/home/rocio.maidana/Documents/pMHCfold/version6/pdb_data/filter/step9/pdb/5_mhc_complex")
MHC_ONLY_DIR = os.environ.get("MHC_ONLY_DIR", "/home/rocio.maidana/Documents/pMHCfold/version6/pdb_data/filter/step9/pdb/1_mhc_only")
STEP9_ANNOTATIONS_CSV = os.environ.get("STEP9_ANNOTATIONS_CSV", "/home/rocio.maidana/Documents/pMHCfold/version6/pdb_data/filter/step9/pdb/step9_annotations.csv")

STRUCT1_ID = "9d74"
STRUCT2_ID = "9oht"

PMHCXGRAPH_DIR = os.environ.get("PMHCXGRAPH_DIR", "/home/rocio.maidana/Documents/pMHCfold/version6/analysis/pmhcxgraph_mhc_only/")

GRAPH_JSON = (
    PMHCXGRAPH_DIR +
    "output-pairwise-representatives/PAIRWISE/9D74_HLA-B_vs_9OHT_CD1c/"
    "graph_representatives-pairwise_9D74_HLA-B_9OHT_CD1c.json"
)

# MHC chain in the mhc_only file/in the pairwise graph json (json residues
# are always "A:RES:NUM", this is fixed -- mhc_only is always only chain A
# across the whole dataset). The MHC chain in the 5_mhc_complex can be ANOTHER
# LETTER (e.g.: 24ST has the MHC actually on chain A, but B and C are TCR
# alpha/beta -- the "chain" column of step9_annotations.csv is NOT reliable to
# find this out, it gets it wrong in this case). That is why the MHC chain in
# the 5_mhc_complex is resolved by sequence identity against the mhc_only via
# find_mhc_chain() (see main()) -- MHC_CHAIN here is just the fallback if that
# fails.
MHC_CHAIN = "A"

# comp > MIN_COMP and frame > MIN_FRAME (0-based, same as the json) --
# excludes component 0 (largest common component) and frame 0 (primary
# mapping) of each remaining component. Only used when SELECTED_COMP_FRAMES
# below is empty -- see that one too.
MIN_COMP = 0
MIN_FRAME = 0

# explicit selection of (component, frames) instead of the generic filter
# comp>MIN_COMP/frame>MIN_FRAME above -- comp -> list of frames (0-based,
# same as the json). If non-empty, takes priority over MIN_COMP/MIN_FRAME.
# Current pair (9D74_HLA-B vs 9OHT_CD1c, 2026-09-24): empty on purpose -- uses
# the generic MIN_COMP/MIN_FRAME filter below (comp>0, frame>0, all).
# Exploratory pair: motivated by the pmhcxgraph screening finding
# (9OHT_CD1c elected 9D74_HLA-B as the best coverage against the
# HLA_Class_Ia pool) and by the TCR contact frequency analysis (outside
# pmhcxgraph, see ../../contatos/), which found CD1c to be the CD1 gene with
# the TCR contact hotspot most similar to HLA-A/HLA-B. Neither side has a
# TCR here (9OHT: no binder; 9D74: binder is a B1.23.2 Fab, not TCR) -- this
# visualization is about the structural similarity of the pairwise graph
# itself, not about TCR contact.
SELECTED_COMP_FRAMES = {}

CARTOON_TRANSPARENCY_BG_PCT = 85  # NOT highlighted residues (much more transparent)
CARTOON_TRANSPARENCY_HIGHLIGHT_PCT = 0  # highlighted residues -- should not be transparent

# ligand (real peptide, like 1W0V/5VGD, or a small heteroatom like the PEG
# P6G of 1T7V) -- chains different from the MHC but LARGE (e.g.: TfR bound to
# HFE in 1DE4, 756 residues) do NOT count as a ligand, they stay only in the
# structure's default cartoon
LIGAND_COLOR = "grey"
LIGAND_ATOM_RADIUS_OFFSET = -0.5
LIGAND_TRANSPARENCY_PCT = 70
LIGAND_MAX_RESIDUES = 30  # above this it is a binder (TCR/antibody/receptor), not a ligand

# binder (e.g.: TfR in 1DE4, TCR/antibody in other structures) -- ATOM
# chain(s) that are neither MHC nor ligand. SHOW_BINDER controls whether it
# starts visible; either way the binderon/binderoff alias (see main()) lets
# you toggle it later, if the structure has a binder.
SHOW_BINDER = True

# fixed colors per mapped_class, same COLOR_CLASS palette used across the
# project (plot_scatter_universal.py and the helix/cavity analyses) --
# duplicated locally here by convention (analysis scripts do not import from
# each other in the project). Each structure's color is resolved automatically
# by its mapped_class in STEP9_ANNOTATIONS_CSV.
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
FALLBACK_COLOR = "#888888"

CARTOON_WIDTH = 2.5
CARTOON_THICKNESS = 1

LABEL_HEIGHT = 1.0  # ChimeraX default is 0.7

# "savehi <name>" command (no extension) saves a high-resolution png here
RENDER_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "renders")
SAVE_WIDTH = 4000
SAVE_HEIGHT = 3200
SAVE_SUPERSAMPLE = 4

# orientations saved via 'getview' (see ORIENTATION at the end of main()) --
# add a new entry per analyzed pair, without deleting the old ones, and only
# change ACTIVE_VIEW to choose which to apply.
SAVED_VIEWS = {
    "1T7V_1W0V": (
        "0.95664,0.2843,0.063278,9.9418,"
        "0.27127,-0.9488,0.16185,24.373,"
        "0.10605,-0.13767,-0.98479,-126.85"
    ),
    "3OX8_6V7Y": (
        "0.95137,0.27707,0.13457,21.72,"
        "0.26213,-0.9577,0.11872,17.584,"
        "0.16177,-0.077678,-0.98377,-126.67"
    ),
}

# SAVED_VIEWS key to apply now -- None (or a nonexistent key) uses
# ChimeraX's automatic orientation (equivalent to 'view orient').
# User decision, 2026-09-08: from now on ALL pairs use the
# "3OX8_6V7Y" orientation (adjusted by hand by the user via getview for the
# HLA-A_CD1d pair) as the shared camera -- replaces "1T7V_1W0V", which was
# the shared one until then. "1T7V_1W0V" is kept in SAVED_VIEWS only as a
# historical reference.
ACTIVE_VIEW = "3OX8_6V7Y"

# ============================ FIM CONFIG =================================


def find_ligand_chain(pdb_path, mhc_chain, max_residues=LIGAND_MAX_RESIDUES):
    """Finds the ligand chain (ATOM or HETATM) different from the MHC chain,
    scanning the pdb directly. Covers both a real peptide (1W0V/5VGD, ATOM)
    and a PEG-type ligand (1T7V, HETATM). Ignores large chains (binder-type
    TCR/antibody/receptor, e.g.: TfR in 1DE4) -- only counts as a ligand if it
    has up to max_residues residues. Returns None if none is found."""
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


def find_binder_chains(pdb_path, mhc_chain, ligand_chain):
    """ATOM chains different from the MHC and the ligand -- e.g.: TfR (1DE4), TCR,
    antibody. HETATM chains (e.g.: PEG) never count as a binder."""
    chains = set()
    with open(pdb_path) as f:
        for line in f:
            if line.startswith("ATOM"):
                chain = line[21]
                if chain and chain != mhc_chain and chain != ligand_chain:
                    chains.add(chain)
    return sorted(chains)


def get_annotation_row(struct_id, csv_path):
    """Reads STEP9_ANNOTATIONS_CSV and returns the row (dict) of the given
    pdb_id (case-insensitive). One row per structure in the csv (confirmed, no
    duplicate pdb_id). None if not found."""
    with open(csv_path, newline="") as f:
        for row in csv.DictReader(f):
            if row["pdb_id"].lower() == struct_id.lower():
                return row
    return None


def load_ca_residues(pdb_path, chain=None):
    """{chain: {resnum: resname}} for the CA atoms of the pdb. If chain is
    given, returns only that chain's dict (empty if it does not exist)."""
    chains = {}
    with open(pdb_path) as f:
        for line in f:
            if line.startswith("ATOM") and line[12:16].strip() == "CA":
                c = line[21]
                resnum = int(line[22:26])
                resname = line[17:20]
                chains.setdefault(c, {})[resnum] = resname
    if chain is not None:
        return chains.get(chain, {})
    return chains


def find_mhc_chain(struct_id, mhc_complex_path, mhc_only_dir, default=MHC_CHAIN):
    """Finds the MHC chain in the 5_mhc_complex by sequence identity (via
    CA: same resnum + same resname) against the mhc_only file (always
    chain A) -- more reliable than the 'chain' column of step9_annotations.csv,
    which may not match the final numbering/letter of the 5_mhc_complex (e.g.:
    24ST: the csv says 'C', but the MHC is actually chain A -- B and C are TCR
    alpha/beta). Falls back to default if the mhc_only is not found or does not
    match any chain of the complex."""
    mhc_only_path = os.path.join(mhc_only_dir, f"{struct_id}_mhc_groove.pdb")
    if not os.path.exists(mhc_only_path):
        return default
    ref = load_ca_residues(mhc_only_path, chain="A")
    if not ref:
        return default

    best_chain, best_score = default, 0
    for chain, resmap in load_ca_residues(mhc_complex_path).items():
        score = sum(1 for resnum, resname in ref.items() if resmap.get(resnum) == resname)
        if score > best_score:
            best_score, best_chain = score, chain
    return best_chain


def get_mapped_class(struct_id, csv_path):
    """mapped_class of the pdb_id's row in the csv. None if not found."""
    row = get_annotation_row(struct_id, csv_path)
    return row["mapped_class"] if row else None


def load_highlight_residues(graph_json_path, min_comp, min_frame, selected_comp_frames=None):
    """Reads the pairwise graph and returns {protein_name: set(resnum)} for
    the highlighted nodes. If selected_comp_frames (dict comp -> list of
    frames) is passed and non-empty, uses explicit selection (only those
    exact comp/frame); otherwise uses the generic filter comp > min_comp and
    frame > min_frame."""
    with open(graph_json_path) as f:
        data = json.load(f)

    original_graphs = data["original_graphs"]
    protein_names = {idx: g["name"] for idx, g in original_graphs.items()}

    residues_by_protein = {name: set() for name in protein_names.values()}

    for comp_key, comp_val in data.items():
        if comp_key == "original_graphs":
            continue
        comp_idx = comp_val["comp"]
        if selected_comp_frames:
            if comp_idx not in selected_comp_frames:
                continue
        elif comp_idx <= min_comp:
            continue
        for frame_key, frame_val in comp_val["frames"].items():
            frame_idx = int(frame_key)
            if selected_comp_frames:
                if frame_idx not in selected_comp_frames[comp_idx]:
                    continue
            elif frame_idx <= min_frame:
                continue
            for edge in frame_val["nodes"]:
                for protein_idx_str, node in zip(protein_names.keys(), edge):
                    chain, resname, resnum = node.split(":")
                    resnum = int(re.sub(r"\D", "", resnum))
                    residues_by_protein[protein_names[protein_idx_str]].add(resnum)

    return residues_by_protein


def resnums_to_spec(model_num, chain, resnums):
    if not resnums:
        return None
    nums = ",".join(str(n) for n in sorted(resnums))
    return f"#{model_num}/{chain}:{nums}"


def main():
    residues_by_protein = load_highlight_residues(
        GRAPH_JSON, MIN_COMP, MIN_FRAME, selected_comp_frames=SELECTED_COMP_FRAMES
    )
    if SELECTED_COMP_FRAMES:
        print(f"Selected residues (explicit comp/frame selection: {SELECTED_COMP_FRAMES}):")
    else:
        print("Selected residues (comp>%d, frame>%d):" % (MIN_COMP, MIN_FRAME))
    for name, resnums in residues_by_protein.items():
        print(f"  {name}: {len(resnums)} residues -> {sorted(resnums)}")

    # protein_names in the json follow the order "0"->STRUCT1, "1"->STRUCT2
    # (checked manually for the 1T7V_ZAG vs 1W0V_HLA-B pair; if you change the
    # json confirm original_graphs["0"]["name"] / ["1"]["name"]).
    protein_names = list(residues_by_protein.keys())
    name1 = next(n for n in protein_names if n.lower().startswith(STRUCT1_ID))
    name2 = next(n for n in protein_names if n.lower().startswith(STRUCT2_ID))

    struct1_path = f"{MHC_COMPLEX_DIR}/{STRUCT1_ID}_mhc_complex.pdb"
    struct2_path = f"{MHC_COMPLEX_DIR}/{STRUCT2_ID}_mhc_complex.pdb"

    # MHC chain in the 5_mhc_complex -- resolved by sequence identity
    # against the mhc_only, do NOT assume "A" nor use the csv column (e.g.: 24ST
    # actually has the MHC on chain A, not C -- see find_mhc_chain)
    mhc_chain1 = find_mhc_chain(STRUCT1_ID, struct1_path, MHC_ONLY_DIR)
    mhc_chain2 = find_mhc_chain(STRUCT2_ID, struct2_path, MHC_ONLY_DIR)
    print(f"MHC chain in the 5_mhc_complex: {STRUCT1_ID}={mhc_chain1}, {STRUCT2_ID}={mhc_chain2}")

    # each structure's color via the project's fixed palette (COLOR_CLASS), by
    # its mapped_class in step9_annotations.csv
    mapped_class1 = get_mapped_class(STRUCT1_ID, STEP9_ANNOTATIONS_CSV)
    mapped_class2 = get_mapped_class(STRUCT2_ID, STEP9_ANNOTATIONS_CSV)
    struct1_color = COLOR_CLASS.get(mapped_class1, FALLBACK_COLOR)
    struct2_color = COLOR_CLASS.get(mapped_class2, FALLBACK_COLOR)
    print(f"Color {STRUCT1_ID} -> mapped_class={mapped_class1} -> {struct1_color}")
    print(f"Color {STRUCT2_ID} -> mapped_class={mapped_class2} -> {struct2_color}")

    run(session, f"open {struct1_path}")  # noqa: F821 -- session is a ChimeraX global
    run(session, f"open {struct2_path}")  # noqa: F821

    model1, model2 = "#1", "#2"

    # general scene style
    run(session, "set bgcolor white")
    run(session, "light soft")
    run(session, "graphics silhouettes false")

    # base color of each structure, full cartoon, quite transparent by
    # default (non-highlighted residues)
    run(session, f"cartoon {model1} {model2}")
    run(
        session,
        "cartoon style protein modeHelix default arrows true "
        f"width {CARTOON_WIDTH} thickness {CARTOON_THICKNESS}",
    )
    run(session, "cartoon suppressBackboneDisplay false")
    run(session, f"color {model1} {struct1_color}")
    run(session, f"color {model2} {struct2_color}")
    run(session, f"transparency {model1} {model2} {CARTOON_TRANSPARENCY_BG_PCT} cartoons")

    # hides ALL atoms (including ligands/ions/hetero that ChimeraX
    # shows as stick by default when opening) -- only the residues selected
    # below become visible again
    run(session, f"hide {model1} {model2} atoms")

    # ligand: small spheres, gray, partially transparent
    lig_chain1 = find_ligand_chain(struct1_path, mhc_chain1)
    lig_chain2 = find_ligand_chain(struct2_path, mhc_chain2)
    for model_num, lig_chain in ((1, lig_chain1), (2, lig_chain2)):
        if lig_chain is None:
            continue
        lig_spec = f"#{model_num}/{lig_chain}"
        run(session, f"show {lig_spec} atoms")
        run(session, f"style {lig_spec} sphere")
        run(session, f"size {lig_spec} atomRadius {LIGAND_ATOM_RADIUS_OFFSET}")
        run(session, f"color {lig_spec} {LIGAND_COLOR}")
        run(session, f"transparency {lig_spec} {LIGAND_TRANSPARENCY_PCT} target a")

    # binder (e.g.: TfR in 1DE4) -- visible or not according to SHOW_BINDER, and
    # with a binderon/binderoff alias to toggle it later, if it exists
    binder_chains1 = find_binder_chains(struct1_path, mhc_chain1, lig_chain1)
    binder_chains2 = find_binder_chains(struct2_path, mhc_chain2, lig_chain2)
    binder_specs = [f"#{n}/{c}" for n, chains in ((1, binder_chains1), (2, binder_chains2)) for c in chains]
    if binder_specs:
        binder_spec = " ".join(binder_specs)
        print(f"Binder detected: {binder_spec} (SHOW_BINDER={SHOW_BINDER})")
        if not SHOW_BINDER:
            run(session, f"hide {binder_spec} cartoons")
        run(session, f"alias binderon show {binder_spec} cartoons")
        run(session, f"alias binderoff hide {binder_spec} cartoons")
        print("Type 'binderon' / 'binderoff' to show/hide the binder.")
    else:
        print("No binder detected in this pair.")

    # sticks of the highlighted residues, opaque, colored by heteroatom -- and
    # the cartoon beneath them less transparent than the rest of the structure
    spec1 = resnums_to_spec(1, mhc_chain1, residues_by_protein[name1])
    spec2 = resnums_to_spec(2, mhc_chain2, residues_by_protein[name2])

    for spec in (spec1, spec2):
        if spec is None:
            continue
        run(session, f"transparency {spec} {CARTOON_TRANSPARENCY_HIGHLIGHT_PCT} cartoons")
        run(session, f"select {spec}")
        run(session, "show sel atoms")
        run(session, "style sel stick")
        run(session, "transparency sel 0 atoms")
        run(session, "color sel byhetero")
        run(session, f"label sel residues height {LABEL_HEIGHT}")  # label with 3-letter code + number

    run(session, "select clear")

    # "labelson"/"labelsoff" alias -- toggles only the labels of the
    # highlighted residues (comp>0, frame>0), without touching anything else
    highlight_spec = " ".join(spec for spec in (spec1, spec2) if spec is not None)
    if highlight_spec:
        run(session, f"alias labelson label {highlight_spec} residues height {LABEL_HEIGHT}")
        run(session, f"alias labelsoff ~label {highlight_spec}")
        print("Type 'labelson' / 'labelsoff' to turn on/off only the labels of the highlighted residues.")

    # "savehi <name>" command -- type just the name (no extension/path) and it
    # saves a high-resolution png to RENDER_DIR
    os.makedirs(RENDER_DIR, exist_ok=True)
    run(
        session,
        f"alias savehi save {RENDER_DIR}/$1.png "
        f"width {SAVE_WIDTH} height {SAVE_HEIGHT} supersample {SAVE_SUPERSAMPLE}",
    )
    print(f"Ready -- type 'savehi <name>' to save to {RENDER_DIR}/<name>.png")

    # "getview" command -- after adjusting the orientation by hand (dragging the
    # mouse), type this to print the current camera matrix in the Log, ready
    # to copy/paste into a "view matrix camera ..." and reapply it on another
    # structure (see ORIENTATION section below)
    run(session, "alias getview view matrix")
    print("After adjusting the orientation by hand, type 'getview' -- copy the "
          "first line ('view matrix camera ...') that appears in the Log, "
          "add a new entry in SAVED_VIEWS (with a descriptive key "
          "for the pair) and point ACTIVE_VIEW to it.")

    # =========================== ORIENTATION ==============================
    # Applies the orientation saved in SAVED_VIEWS[ACTIVE_VIEW] (see CONFIG at
    # the top). With no valid entry, falls back to ChimeraX's automatic orient.
    saved_matrix = SAVED_VIEWS.get(ACTIVE_VIEW)
    if saved_matrix:
        run(session, f"view matrix camera {saved_matrix}")
    else:
        run(session, "view orient")
    # ======================================================================


main()
