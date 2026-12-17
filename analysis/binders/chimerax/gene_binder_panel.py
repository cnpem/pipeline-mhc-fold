"""ChimeraX script (run with: open analysis/binders/chimerax/gene_binder_panel.py)

Opens the PDBs written by `run.py contact-bfactor --grouping supergroup`
(BFACTOR_DIR) in the order defined in ROWS, and then:

  1) styles them (cartoon colored by B-factor, no side chains, ligand as
     semitransparent spheres);
  2) arranges them in ROWS of variable length (at most MAX_COLS each), by
     biological segment (see SUPERGROUP_MAP in
     binders/contact_bfactor/supergroup.py): classical HLA (HLA-A+B+C+B_SC =
     "HLA-I"), non-classical HLA (HLA-E), MHC-like (CD1, MIC, EPCR, FcRn, MR1,
     ULBP, ZAG) and MHC mimetics (2L, OMCP);
  3) switches the left mouse button to "rotate independent": each structure
     rotates around its OWN center, all at once. This runs LAST in main(), so
     that no later "open" resets the mouse mode and the pivots are computed
     from the FINAL positions.

Every gene with binder interface data is included. The TCR chain pairs of a
gene (TCRα|TCRβ, TCRβ|TCRδ, TCRδ|TCRγ) form a single structure
("<supergroup>_TCR_<pdb>_bfactor.pdb").

All rows are LEFT-aligned: the first structure of every row falls in the same
column.

Edit the variables in the CONFIG block below as needed."""

import os
import sys

import numpy as np
from chimerax.core.commands import run
from chimerax.atomic import AtomicStructure
from chimerax.geometry import translation


# ============================== CONFIG ======================================

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))))   # repository root
from analysis.common import paths  # noqa: E402

# Output of `run.py contact-bfactor --grouping supergroup`.
BFACTOR_DIR = str(paths.RESULTS / "contact_bfactor" / "supergroup" / "bfactor_by_gene_binder_class")

# ----------------------------------------------------------------------------
# Panel order: one sub-list = one ROW (at most MAX_COLS items), read left ->
# right, top -> bottom. To move a structure, move its file name between (or
# within) the lists.
# ----------------------------------------------------------------------------
MAX_COLS = 8  # maximum number of structures per row

# An item of ROWS may be None, which leaves that COLUMN empty without shifting
# the following ones.
EMPTY = None

ROWS = [
    # ---- Row 1: classical HLA (1/2) -- HLA-I = HLA-A+B+C+B_SC ---------------
    [
        "HLA_I_TCR_6rp9_bfactor.pdb",
        "HLA_I_AbH_AbL_3gjf_bfactor.pdb",
        "HLA_I_KIR3_5t70_bfactor.pdb",
        "HLA_I_KIR2_4n8v_bfactor.pdb",
        "HLA_I_TAPBP_7qpd_bfactor.pdb",
        "HLA_I_miBd_9min_bfactor.pdb",
        "HLA_I_E3_4e5x_bfactor.pdb",
        "HLA_I_DARPin_9fe1_bfactor.pdb",
    ],
    # ---- Row 2: classical HLA (2/2) + non-classical HLA ---------------------
    [
        "HLA_I_TRACeR_I_9dl1_bfactor.pdb",
        "HLA_I_US2_1im3_bfactor.pdb",
        "HLA_I_VHH_9hkq_bfactor.pdb",
        "HLA_I_scFv_8ek5_bfactor.pdb",
        "HFE_TFR_1de4_bfactor.pdb",   # HFE/TfR, to the right of scFv
        "HLA_E_AbH_AbL_9nw7_bfactor.pdb",
        "HLA_E_CD94_NKG2A_3cii_bfactor.pdb",
        "HLA_E_TCR_8qfy_bfactor.pdb",
    ],
    # ---- Row 3: MHC-like (1/2) -- CD1(2)+MIC(2)+EPCR(2)+MR1(1)+ZAG(1) -------
    [
        "CD1_TCR_3huj_bfactor.pdb",
        "CD1_VHH_6v7y_bfactor.pdb",
        "MIC_NKG2D_1hyr_bfactor.pdb",
        "MIC_UL16_2wy3_bfactor.pdb",
        "EPCR_F7_9tjx_bfactor.pdb",
        "EPCR_PfEMP1_4v3d_bfactor.pdb",
        "MR1_TCR_4pja_bfactor.pdb",
        "ZAG_AbH_AbL_13br_bfactor.pdb",
    ],
    # ---- Row 4: MHC-like (2/2) + MHC mimetics -- FcRn(4)+ULBP(2)+2L(1)+OMCP(1)
    [
        "FcRn_ALB_4n0u_bfactor.pdb",
        "FcRn_AbH_AbL_6wna_bfactor.pdb",
        "FcRn_Echo_6la6_bfactor.pdb",
        "FcRn_VP90_9oc7_bfactor.pdb",
        "ULBP_AbH_AbL_8rwb_bfactor.pdb",
        "ULBP_NKG2D_4s0u_bfactor.pdb",
        "2L_TNF_3it8_bfactor.pdb",
        "OMCP_NKG2D_4pdc_bfactor.pdb",
    ],
]

# Spacing (Angstroms) between the CENTERS of the structures in the grid.
COL_SPACING = 60.0   # horizontal distance between columns
ROW_SPACING = 70.0   # vertical distance between rows

# Chain of the protein (MHC) colored by B-factor. The other chains, if any, are
# treated as ligand (peptide/lipid).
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
# (all at once) instead of rotating the whole scene around a shared pivot.
INDEPENDENT_ROTATION = True

# =============================================================================


def check_rows():
    for row in ROWS:
        if len(row) > MAX_COLS:
            raise ValueError(
                f"Row with {len(row)} structures exceeds MAX_COLS={MAX_COLS}: {row}"
            )


def open_structures(session):
    """Opens, in order, the files listed in ROWS. Returns a list of rows with the
    same shape as ROWS; each item is the opened AtomicStructure, or None for an
    intentionally empty column or a file that was not found / failed to open
    (a warning is logged). Keeping the shape guarantees that each structure
    lands in its intended column in arrange_rows()."""
    opened_rows = []
    for row in ROWS:
        opened_row = []
        for fname in row:
            if fname is None:
                opened_row.append(None)
                continue
            fpath = os.path.join(BFACTOR_DIR, fname)
            if not os.path.exists(fpath):
                session.logger.warning(
                    f"gene_binder_panel: file not found, "
                    f"skipping: {fpath}"
                )
                opened_row.append(None)
                continue
            try:
                models = run(session, f'open "{fpath}"')
            except Exception as e:
                session.logger.warning(
                    f"gene_binder_panel: failed to open {fpath}: {e}"
                )
                opened_row.append(None)
                continue
            structs = [m for m in (models or []) if isinstance(m, AtomicStructure)]
            if not structs:
                session.logger.warning(
                    f"gene_binder_panel: {fpath} produced no "
                    f"AtomicStructure, skipping."
                )
                opened_row.append(None)
                continue
            opened_row.append(structs[0])
        opened_rows.append(opened_row)
    return opened_rows


def style_structure(session, model):
    spec = model.atomspec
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

    # ---- ligand (if any): semitransparent spheres ----
    run(session, f"hide {ligand_spec} target c")
    run(session, f"show {ligand_spec} target a")
    run(session, f"style {ligand_spec} sphere")
    run(session, f"size {ligand_spec} atomRadius {LIGAND_RADIUS_DELTA:+}")
    run(session, f"color {ligand_spec} {LIGAND_COLOR}")
    run(session, f"transparency {ligand_spec} {LIGAND_TRANSPARENCY} target a")


def arrange_rows(session, opened_rows):
    """Places the models of each row side by side and the rows one below the
    other. Rows are LEFT-aligned: col_idx=0 falls in the same column for every
    row. To center each row instead, replace `left_edge_col = 0.0` with
    `left_edge_col = (n_cols_row - 1) / 2.0` in the loop below.

    Empty columns (None) are skipped WITHOUT shifting the following ones."""
    all_models = [m for row in opened_rows for m in row if m is not None]
    if not all_models:
        return

    n_rows = len(opened_rows)

    # "Right" and "up" directions of the CURRENT camera, in scene coordinates, so
    # that the panel reads left->right, top->bottom on screen whatever the
    # crystallographic frame of each PDB.
    cam_to_scene = session.main_view.camera.position
    right = np.array(cam_to_scene.transform_vector((1.0, 0.0, 0.0)))
    up    = np.array(cam_to_scene.transform_vector((0.0, 1.0, 0.0)))

    centroids = {m: m.atoms.scene_coords.mean(axis=0) for m in all_models}
    anchor = np.mean(list(centroids.values()), axis=0)

    mean_row = (n_rows - 1) / 2.0

    for row_idx, row in enumerate(opened_rows):
        n_cols_row = len(row)
        if n_cols_row == 0:
            continue
        left_edge_col = 0.0  # col_idx=0 always at the same x: left alignment
        dy = -(row_idx - mean_row) * ROW_SPACING  # the camera y axis points up -> row 0 at the top

        for col_idx, model in enumerate(row):
            if model is None:
                continue
            dx = (col_idx - left_edge_col) * COL_SPACING
            target = anchor + dx * right + dy * up
            delta = target - centroids[model]
            model.position = translation(delta) * model.position


def set_independent_rotation(session):
    """Makes the left mouse button rotate EACH structure around its OWN center,
    all at once. Called at the end of main(), after opening, styling and
    placing all structures.

    Checks through the ChimeraX mouse-mode API that the mode is active, and
    logs how to set it by hand when that cannot be confirmed."""
    run(session, 'mousemode leftMode "rotate independent"')

    try:
        current_mode = session.ui.mouse_modes.mode(button="left")
        current_name = getattr(current_mode, "name", None)
    except Exception:
        current_name = None

    if current_name == "rotate independent":
        print("gene_binder_panel: left button confirmed in "
              "'rotate independent' -- each structure rotates around its own "
              "center; the panel as a whole does NOT orbit, and the visual order "
              "of the structures is kept.")
    else:
        session.logger.warning(
            "gene_binder_panel: could not CONFIRM that "
            f"'rotate independent' is active on the left button (mode "
            f"reported by the API: {current_name!r}). "
            "If dragging with the left "
            "button makes the whole panel "
            "orbit, "
            "run in the command line: "
            'mousemode leftMode "rotate independent"'
        )


def main(session):
    check_rows()
    run(session, f"lighting {LIGHTING_STYLE}")

    # Reset the camera to the canonical orientation BEFORE opening/placing: the
    # panel follows the camera axes.
    run(session, "view orient")

    opened_rows = open_structures(session)
    n_opened = sum(1 for row in opened_rows for m in row if m is not None)
    print(f"gene_binder_panel: {n_opened} structures opened "
          f"in {len(opened_rows)} rows.")
    if n_opened == 0:
        session.logger.warning(
            "gene_binder_panel: no structure was opened, aborting."
        )
        return

    for row in opened_rows:
        for model in row:
            if model is None:
                continue
            try:
                style_structure(session, model)
            except Exception as e:
                session.logger.warning(
                    f"gene_binder_panel: failed to style "
                    f"{model.atomspec} ({model.name}): {e}"
                )

    arrange_rows(session, opened_rows)
    run(session, "view")

    # The mouse mode is set only AFTER opening, styling and placing everything
    # (see set_independent_rotation()).
    if INDEPENDENT_ROTATION:
        set_independent_rotation(session)


main(session)  # noqa: F821  -- 'session' is provided by ChimeraX
