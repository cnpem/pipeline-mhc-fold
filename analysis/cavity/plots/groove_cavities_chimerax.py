"""ChimeraX script (run with: open analysis/cavity/plots/groove_cavities_chimerax.py)

Opens, for each structure in STRUCTURES (CONFIG block):

  1) the groove-only representative (data/structures/mhc_only/<pdb>_mhc_groove.pdb):
     chain A (MHC) without ligand, as a cartoon colored by class;
  2) its pyKVFinder groove cavity
     (data/cavity/pykvfinder_cavity/<pdb>_mhc_groove/cavity_groove.pdb), as a
     semitransparent surface in a highlight color. Structures with no detected
     cavity are shown without one, and the log reports it;
  3) the groove ligand, if any, taken from
     data/structures/mhc_ligands/<pdb>_mhc_ligands.pdb (same chain A plus the
     peptide/lipid chains).

The three parts of each structure are grouped under one parent model per PDB
("rename ... id", the mechanism behind the "Group" button of the Model Panel),
so that the grid translation and the independent rotation (INDEPENDENT_ROTATION)
move them together.

Edit the variables in the CONFIG block below as needed."""

import os
import sys

import numpy as np
from chimerax.core.commands import run
from chimerax.geometry import translation


# ============================== CONFIG ======================================

# ---- Paths ----
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))))   # repository root
from analysis.common import paths  # noqa: E402
REPRESENTATIVES_DIR   = str(paths.MHC_ONLY_DIR)   # <pdb>_mhc_groove.pdb (protein only)
LIGAND_SOURCE_DIR     = str(paths.MHC_LIGANDS_DIR)  # <pdb>_mhc_ligands.pdb (protein + ligand, if any)
CAVITY_DIR            = str(paths.DATA / "cavity" / "pykvfinder_cavity")  # <pdb>_mhc_groove/cavity_groove.pdb

# ---- Structures: (pdb_id, mapped_class) ----
# mapped_class selects the color in COLOR_CLASS (MHC and ligand share it).
# The list order is the grid order; comment out a line to drop a structure.
STRUCTURES = [
    ("3h7b", "HLA Class Ia"),   # HLA-A
    ("6v2q", "HLA Class Ia"),   # HLA-B
    ("7su9", "HLA Class Ia"),   # HLA-C
    ("9nw7", "HLA Class Ib"),   # HLA-E
    ("5iue", "HLA Class Ib"),   # HLA-F
    ("6aee", "HLA Class Ib"),   # HLA-G
    ("4pja", "MR1"),
    ("1t7v", "ZAG"),
    ("7kp0", "CD1"),            # CD1a
    ("6d64", "CD1"),            # CD1b
    ("9oht", "CD1"),            # CD1c
    ("6v7y", "CD1"),            # CD1d
    ("4v3d", "EPCR"),
    ("1de4", "HFE"),
    ("4n0u", "FcRn"),
    ("1hyr", "MIC"),            # MICA
    ("2wy3", "MIC"),            # MICB
    ("4s0u", "ULBP"),           # no groove cavity detected
    ("4pdc", "OMCP"),
    ("3it8", "2L"),
    ("3d2u", "UL18"),
]

# ---- Colors per mapped_class ----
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

# Chain of the protein (MHC), in both the representative and the ligand source file.
PROTEIN_CHAIN = "A"

# Number of grid rows (columns = ceil(n_structures / N_ROWS), automatic).
N_ROWS = 3

# Spacing (Angstroms) between the CENTERS of the structures in the grid.
COL_SPACING = 60.0
ROW_SPACING = 60.0

# ---- Lighting (global) ----
LIGHTING_STYLE = "soft"

# ---- Cartoon / protein (MHC) ----
CARTOON_MODE_HELIX  = "default"
CARTOON_ARROWS      = "true"
CARTOON_WIDTH       = 2.5
CARTOON_THICKNESS   = 1.0
CARTOON_TRANSPARENCY = 60  # % (0 = opaque)

# ---- Groove ligand (spheres: carbons in the MHC color, heteroatoms in the
# default element colors) ----
# Offset relative to the default vdW radius ("size atomRadius"). It must stay
# above -vdW_radius, otherwise ChimeraX rejects the command.
LIGAND_RADIUS_DELTA  = -0.5
LIGAND_TRANSPARENCY  = 0      # % (0 = opaque)

# ---- Cavity (pyKVFinder, surface) ----
CAVITY_COLOR         = "lime"  # highlight color shared by all cavities
CAVITY_TRANSPARENCY  = 30        # %

# If True, the left mouse button rotates EACH structure (protein + cavity +
# ligand, grouped) around its own center, all at once, instead of rotating the
# whole scene around a shared pivot. Set to False for the ChimeraX default.
INDEPENDENT_ROTATION = True

# =============================================================================


def open_model(session, path):
    if not os.path.isfile(path) or os.path.getsize(path) == 0:
        return None
    models = run(session, f'open "{path}"')
    return models[0] if models else None


def style_protein(session, model, color):
    spec = model.atomspec
    run(session, f"cartoon {spec}")
    run(session,
        f"cartoon style {spec} & protein "
        f"modeHelix {CARTOON_MODE_HELIX} arrows {CARTOON_ARROWS} "
        f"width {CARTOON_WIDTH} thickness {CARTOON_THICKNESS}")
    run(session, f"hide {spec} & sideonly target a")
    run(session, f"color {spec} {color}")
    run(session, f"transparency {spec} {CARTOON_TRANSPARENCY} target c")


def style_cavity(session, model):
    spec = model.atomspec
    run(session, f"surface {spec}")
    run(session, f"hide {spec} atoms")
    run(session, f"color {spec} {CAVITY_COLOR} target s")
    run(session, f"transparency {spec} {CAVITY_TRANSPARENCY} target s")


def extract_ligand(session, path, color):
    """Opens the ligand source file of a PDB. If it has any chain besides
    PROTEIN_CHAIN, deletes the protein chain and returns the model (ligand
    only); otherwise closes the model and returns None."""
    model = open_model(session, path)
    if model is None:
        return None

    other_chains = set(model.atoms.chain_ids) - {PROTEIN_CHAIN}
    if not other_chains:
        run(session, f"close {model.atomspec}")
        return None

    spec = model.atomspec
    run(session, f"delete {spec}/{PROTEIN_CHAIN}")
    run(session, f"hide {spec} target c")
    run(session, f"show {spec} target a")
    run(session, f"style {spec} sphere")
    run(session, f"size {spec} atomRadius {LIGAND_RADIUS_DELTA:+}")
    # Carbons take the MHC color first; "byhetero" then recolors only the
    # heteroatoms (N, O, S, P...) and leaves the carbons untouched, so the order
    # of the two commands matters.
    run(session, f"color {spec} {color}")
    run(session, f"color {spec} byhetero")
    run(session, f"transparency {spec} {LIGAND_TRANSPARENCY} target a")
    return model


def open_structure_group(session, pdb_id, mapped_class):
    color = COLOR_CLASS.get(mapped_class)
    if color is None:
        session.logger.warning(
            f"groove_cavities_chimerax: no color in COLOR_CLASS for '{mapped_class}' ({pdb_id}).")
        color = "gray"

    protein_path = os.path.join(REPRESENTATIVES_DIR, f"{pdb_id}_mhc_groove.pdb")
    cavity_path  = os.path.join(CAVITY_DIR, f"{pdb_id}_mhc_groove", "cavity_groove.pdb")
    ligand_path  = os.path.join(LIGAND_SOURCE_DIR, f"{pdb_id}_mhc_ligands.pdb")
    if not os.path.isfile(ligand_path):   # chain A only: no ligand
        ligand_path = protein_path

    protein_model = open_model(session, protein_path)
    if protein_model is None:
        session.logger.warning(f"groove_cavities_chimerax: representative not found: {protein_path}")
        return None
    style_protein(session, protein_model, color)
    members = [protein_model]

    cavity_model = open_model(session, cavity_path)
    if cavity_model is None:
        session.logger.warning(f"groove_cavities_chimerax: [{pdb_id}] no groove cavity (missing/empty file), skipping the cavity.")
    else:
        style_cavity(session, cavity_model)
        members.append(cavity_model)

    ligand_model = extract_ligand(session, ligand_path, color)
    if ligand_model is not None:
        members.append(ligand_model)

    # The centroid is computed BEFORE grouping (grouping only reparents, it moves nothing)
    coords = np.concatenate([m.atoms.scene_coords for m in members], axis=0)
    centroid = coords.mean(axis=0)

    # Groups protein/cavity/ligand under a new parent model ("rename ... id"). The
    # id of the protein model is used as the group id; it is unique because each
    # structure opens its models in sequence.
    specs = " ".join(m.atomspec for m in members)
    group_id = protein_model.id[0]
    run(session, f'rename {specs} id {group_id} name "{pdb_id.upper()}"')
    group_model = session.models.list(model_id=(group_id,))[0]

    return group_model, centroid


def arrange_grid(session, groups):
    n = len(groups)
    if n == 0:
        return
    n_cols = -(-n // N_ROWS)
    n_rows = -(-n // n_cols)

    cam_to_scene = session.main_view.camera.position
    right = np.array(cam_to_scene.transform_vector((1.0, 0.0, 0.0)))
    up    = np.array(cam_to_scene.transform_vector((0.0, 1.0, 0.0)))

    anchor = np.mean([c for _, c in groups], axis=0)
    mean_col = (n_cols - 1) / 2.0
    mean_row = (n_rows - 1) / 2.0

    for i, (group_model, centroid) in enumerate(groups):
        row = i // n_cols
        col = i % n_cols
        dx = (col - mean_col) * COL_SPACING
        dy = -(row - mean_row) * ROW_SPACING
        target = anchor + dx * right + dy * up

        delta = target - centroid
        group_model.position = translation(delta) * group_model.position


def main(session):
    run(session, f"lighting {LIGHTING_STYLE}")
    run(session, "view orient")

    groups = []
    for pdb_id, mapped_class in STRUCTURES:
        try:
            result = open_structure_group(session, pdb_id, mapped_class)
        except Exception as e:
            session.logger.warning(f"groove_cavities_chimerax: failed on {pdb_id}: {e}")
            continue
        if result is not None:
            groups.append(result)

    arrange_grid(session, groups)
    run(session, "view")

    if INDEPENDENT_ROTATION:
        run(session, 'mousemode leftMode "rotate independent"')


main(session)  # noqa: F821  -- 'session' is provided by ChimeraX
