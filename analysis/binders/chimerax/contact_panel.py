"""ChimeraX script (run with: open analysis/binders/chimerax/contact_panel.py)

Open results/contact_bfactor/gene/bfactor_representatives/*_bfactor.pdb first
(from `run.py contact-bfactor --grouping gene`). Each structure has:
  - chain A  = representative MHC, with B-factor = % of the group members that
               contact that residue (0-100)
  - other chains = groove ligand (peptide/lipid), shown as a visual reference

The script:
  1) styles each open structure (cartoon colored by B-factor, no side chains,
     ligand as semitransparent gray spheres);
  2) arranges the structures side by side in a grid of N_ROWS rows, moving each
     MODEL (not the camera);
  3) switches the left mouse button to "rotate independent": each structure
     rotates around its own center, all at once (see INDEPENDENT_ROTATION).

Edit the variables in the CONFIG block below as needed."""

import numpy as np
from chimerax.core.commands import run
from chimerax.atomic import AtomicStructure
from chimerax.geometry import translation


# ============================== CONFIG ======================================

# Grid order. Each entry is the PREFIX of the file/model name (without
# "_<pdb>_bfactor"), matched against the open structures, so the order does not
# depend on the ChimeraX model IDs. Leave as [] to use ALL open atomic structures
# in ID order (#1, #2, #3, ...).
STRUCTURE_ORDER = [
    "HLA_Class_Ia_HLA_A",   # HLA-A
    "HLA_Class_Ia_HLA_B",   # HLA-B
    "HLA_Class_Ia_HLA_C",   # HLA-C
    "HLA_Class_Ib_HLA_E",   # HLA-E
    "MR1",                  # MR1
    "ZAG",                  # ZAG
    "CD1_CD1a",             # CD1a
    "CD1_CD1b",             # CD1b
    "CD1_CD1c",             # CD1c
    "CD1_CD1d",             # CD1d
    "EPCR",                 # EPCR
    "FcRn",                 # FcRn
    "MIC_MICA",             # MICA
    "MIC_MICB",             # MICB
    "ULBP",                 # ULBP
    "OMCP",                 # OMCP
    "2L",                   # 2L
    # HLA-F, HLA-G, HFE and UL18 have no binder at the interface, hence no file in
    # bfactor_representatives/.
]

# Number of grid rows (columns = ceil(n_structures / N_ROWS)).
N_ROWS = 3

# Spacing (Angstroms) between the CENTERS of the structures in the grid.
COL_SPACING = 60.0   # horizontal distance between columns
ROW_SPACING = 60.0   # vertical distance between rows

# Chain of the protein (MHC) colored by B-factor. The other chains are treated
# as ligand (peptide/lipid).
PROTEIN_CHAIN = "A"

# ---- Lighting (global) ----
LIGHTING_STYLE = "soft"

# ---- Cartoon / B-factor coloring (protein) ----
CARTOON_MODE_HELIX = "default"
CARTOON_ARROWS     = "true"
CARTOON_WIDTH      = 2.5
CARTOON_THICKNESS  = 1.0
BFACTOR_PALETTE    = "YlOrRd"
BFACTOR_RANGE      = "0,100"

# ---- Ligand (spheres) ----
LIGAND_RADIUS_DELTA = -0.5    # relative to the default vdW radius (size atomRadius)
LIGAND_COLOR         = "dark magenta"
LIGAND_TRANSPARENCY  = 70     # %

# If True, the left mouse button rotates EACH structure around its own center
# (all at once) instead of rotating the whole scene around a shared pivot (same
# mode as the native ChimeraX 'tile' command). Set to False for the default.
INDEPENDENT_ROTATION = True

# =============================================================================


def get_model_specs(session):
    structs = session.models.list(type=AtomicStructure)
    if not STRUCTURE_ORDER:
        structs.sort(key=lambda m: m.id)
        return [m.atomspec for m in structs]

    used = set()
    specs = []
    for key in STRUCTURE_ORDER:
        match = next(
            (m for m in structs if m.id not in used and m.name.startswith(f"{key}_")),
            None,
        )
        if match is None:
            session.logger.warning(
                f"contact_panel: no open structure with a name starting with "
                f"'{key}_', skipping this position."
            )
            continue
        used.add(match.id)
        specs.append(match.atomspec)
    return specs


def style_structure(session, spec):
    protein_spec = f"{spec}/{PROTEIN_CHAIN}"
    ligand_spec  = f"{spec} & ~{spec}/{PROTEIN_CHAIN}"

    # ---- protein (MHC): cartoon colored by B-factor, no side chains ----
    run(session, f"cartoon {protein_spec}")
    run(session,
        f"cartoon style {protein_spec} & protein "
        f"modeHelix {CARTOON_MODE_HELIX} arrows {CARTOON_ARROWS} "
        f"width {CARTOON_WIDTH} thickness {CARTOON_THICKNESS}")
    run(session, f"hide {protein_spec} & sideonly target a")
    run(session,
        f"color byattribute bfactor {protein_spec} "
        f"palette {BFACTOR_PALETTE} range {BFACTOR_RANGE}")

    # ---- ligand: semitransparent gray spheres ----
    run(session, f"hide {ligand_spec} target c")
    run(session, f"show {ligand_spec} target a")
    run(session, f"style {ligand_spec} sphere")
    run(session, f"size {ligand_spec} atomRadius {LIGAND_RADIUS_DELTA:+}")
    run(session, f"color {ligand_spec} {LIGAND_COLOR}")
    run(session, f"transparency {ligand_spec} {LIGAND_TRANSPARENCY} target a")


def arrange_grid(session, specs):
    n = len(specs)
    if n == 0:
        return
    n_cols = -(-n // N_ROWS)  # ceil(n / N_ROWS)
    n_rows = -(-n // n_cols)  # rows actually used (<= N_ROWS)

    all_structs = session.models.list(type=AtomicStructure)
    models = [next((m for m in all_structs if m.atomspec == spec), None) for spec in specs]
    for spec, model in zip(specs, models):
        if model is None:
            session.logger.warning(f"contact_panel: model {spec} not found, skipping.")

    valid = [m for m in models if m is not None]
    if not valid:
        return

    # "Right" and "up" directions of the CURRENT camera, in scene coordinates.
    # Using them instead of the scene x/y axes makes the grid read left->right,
    # top->bottom on screen, whatever the crystallographic frame of each PDB.
    cam_to_scene = session.main_view.camera.position
    right = np.array(cam_to_scene.transform_vector((1.0, 0.0, 0.0)))
    up    = np.array(cam_to_scene.transform_vector((0.0, 1.0, 0.0)))

    centroids = {m: m.atoms.scene_coords.mean(axis=0) for m in valid}
    anchor = np.mean(list(centroids.values()), axis=0)

    # center the grid on the anchor
    mean_col = (n_cols - 1) / 2.0
    mean_row = (n_rows - 1) / 2.0

    for i, model in enumerate(models):
        if model is None:
            continue
        row = i // n_cols
        col = i % n_cols
        dx = (col - mean_col) * COL_SPACING
        dy = -(row - mean_row) * ROW_SPACING  # the camera y axis points up -> row 0 at the top
        target = anchor + dx * right + dy * up

        delta = target - centroids[model]
        model.position = translation(delta) * model.position


def main(session):
    run(session, f"lighting {LIGHTING_STYLE}")

    # Reset the camera to the canonical orientation (X right, Y up, Z towards the
    # viewer) BEFORE computing the grid, which follows the camera axes.
    run(session, "view orient")

    specs = get_model_specs(session)
    if not specs:
        session.logger.warning("contact_panel: no open atomic structure found.")
        return

    for spec in specs:
        try:
            style_structure(session, spec)
        except Exception as e:
            session.logger.warning(f"contact_panel: failed to style {spec}: {e}")

    arrange_grid(session, specs)
    run(session, "view")

    if INDEPENDENT_ROTATION:
        run(session, 'mousemode leftMode "rotate independent"')


main(session)  # noqa: F821  -- 'session' is provided by ChimeraX
