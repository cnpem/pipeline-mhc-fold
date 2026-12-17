"""ChimeraX script (run with: open analysis/electrostatics/electrostatics_chimerax.py)

Opens, for each structure processed by `run.py electrostatics`, the pair:
  results/electrostatics/dx/<name>.dx    -- electrostatic potential map (APBS)
  results/electrostatics/pqr/<name>.pqr  -- structure used for the map (MHC
                                            chain A only, no ligand)

For each pair:
  1) opens the .dx (its own isosurface stays hidden) and the .pqr;
  2) computes the molecular surface of the .pqr and colors it with the .dx map:
       color sample <pqr> map <dx> palette red:white:blue range -10,10
  3) shows a solid-color cartoon of the .pqr under the surface, without
     atoms/sticks;
  4) applies the surface transparency (0 = opaque by default; raise it to see
     the cartoon underneath).

The pairs are then arranged side by side in a grid (left->right, top->bottom),
each pair (.dx + .pqr) moving as a rigid unit. The left mouse button is
switched to "rotate independent": each structure rotates around its own center,
all at once (see INDEPENDENT_ROTATION).

Edit the variables in the CONFIG block below as needed."""

import glob
import os
import sys

import numpy as np
from chimerax.core.commands import run
from chimerax.geometry import translation


# ============================== CONFIG ======================================

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))   # repository root
from analysis.common import paths  # noqa: E402
ELECTROSTATICS_DIR = str(paths.RESULTS / "electrostatics")   # output of `run.py electrostatics`
PQR_DIR = os.path.join(ELECTROSTATICS_DIR, "pqr")
DX_DIR  = os.path.join(ELECTROSTATICS_DIR, "dx")

# Display order: list of base names (no extension, shared by the .pqr and .dx
# of a structure, e.g. "HLA_Class_Ia_HLA_A_1abc_bfactor"). Leave as [] to use ALL
# .pqr/.dx pairs found, in alphabetical order:
#   STRUCTURE_ORDER = ["group1_1abc_bfactor", "group2_2xyz_bfactor", ...]
STRUCTURE_ORDER = [
    "HLA_Class_Ia_HLA_A_3h7b_bfactor",
    "HLA_Class_Ia_HLA_B_6v2q_bfactor",
    "HLA_Class_Ia_HLA_C_7su9_bfactor",
    "HLA_Class_Ib_HLA_E_9nw7_bfactor",
    "HLA_Class_Ib_HLA_F_5iue_bfactor",
    "HLA_Class_Ib_HLA_G_6aee_bfactor",
    "MR1_4pja_bfactor",
    "ZAG_1t7v_bfactor",
    "CD1_CD1a_7kp0_bfactor",
    "CD1_CD1b_6d64_bfactor",
    "CD1_CD1c_9oht_bfactor",
    "CD1_CD1d_6v7y_bfactor",
    "EPCR_4v3d_bfactor",
    "HFE_1de4_bfactor",
    "FcRn_4n0u_bfactor",
    "MIC_MICA_1hyr_bfactor",
    "MIC_MICB_2wy3_bfactor",
    "ULBP_4s0u_bfactor",
    "OMCP_4ffe_bfactor",
    "2L_3it8_bfactor",
    "UL18_3d2u_rep_chainA"
]

# Number of grid rows (columns = ceil(n_structures / N_ROWS)).
N_ROWS = 3

# Spacing (Angstroms) between the CENTERS of the pairs in the grid.
COL_SPACING = 80.0
ROW_SPACING = 75.0

# ---- Lighting (global) ----
LIGHTING_STYLE = "soft"

# ---- Potential map on the surface (color sample) ----
MAP_PALETTE = "red:white:blue"
MAP_RANGE   = "-10,10"

# ---- Surface (.pqr) ----
# 0 = opaque (default). Raise it (e.g. 50) to see the cartoon underneath.
SURFACE_TRANSPARENCY = 0

# ---- Cartoon of the .pqr, visible under the surface ----
SHOW_CARTOON  = True
CARTOON_COLOR = "grey"

# If True, the left mouse button rotates EACH structure around its own center
# (all at once) instead of rotating the whole grid around a shared pivot (the
# mode enabled by the native ChimeraX 'tile' command). Set to False for the
# default.
INDEPENDENT_ROTATION = True

# =============================================================================


def find_pairs(session):
    if STRUCTURE_ORDER:
        names = list(STRUCTURE_ORDER)
    else:
        pqr_files = sorted(glob.glob(os.path.join(PQR_DIR, "*.pqr")))
        names = [os.path.splitext(os.path.basename(p))[0] for p in pqr_files]

    pairs = []
    for name in names:
        pqr_path = os.path.join(PQR_DIR, f"{name}.pqr")
        dx_path  = os.path.join(DX_DIR, f"{name}.dx")
        missing = [p for p in (pqr_path, dx_path) if not os.path.exists(p)]
        if missing:
            # session.logger (not print) so that the message shows up in the ChimeraX log
            session.logger.warning(
                f"electrostatics_chimerax: skipping '{name}' -- not found: {missing}"
            )
            continue
        pairs.append((name, pqr_path, dx_path))
    return pairs


def open_and_style(session, pqr_path, dx_path):
    dx_models = run(session, f'open "{dx_path}"')
    dx_model = dx_models[0]
    dx_spec = dx_model.atomspec

    pqr_models = run(session, f'open "{pqr_path}"')
    pqr_model = pqr_models[0]
    pqr_spec = pqr_model.atomspec

    # the volume is only the data source of 'color sample': hide the isosurface
    # that ChimeraX shows when opening the .dx
    run(session, f"hide {dx_spec} target s")

    # molecular surface of the .pqr, colored by the electrostatic map
    run(session, f"surface {pqr_spec}")
    run(session,
        f"color sample {pqr_spec} map {dx_spec} "
        f"palette {MAP_PALETTE} range {MAP_RANGE}")
    run(session, f"transparency {pqr_spec} {SURFACE_TRANSPARENCY} target s")

    # no atoms/sticks, only the surface (+ optional cartoon underneath)
    run(session, f"hide {pqr_spec} target a")
    if SHOW_CARTOON:
        run(session, f"cartoon {pqr_spec}")
        run(session, f"color {pqr_spec} {CARTOON_COLOR} target c")

    return dx_model, pqr_model


def arrange_grid(session, groups):
    """groups: list of (dx_model, pqr_model), in display order."""
    n = len(groups)
    if n == 0:
        return
    n_cols = -(-n // N_ROWS)  # ceil(n / N_ROWS)
    n_rows = -(-n // n_cols)  # rows actually used (<= N_ROWS)

    # "Right"/"up" directions of the CURRENT camera, in scene coordinates: the grid
    # reads left->right, top->bottom on screen whatever the orientation of each
    # structure.
    cam_to_scene = session.main_view.camera.position
    right = np.array(cam_to_scene.transform_vector((1.0, 0.0, 0.0)))
    up    = np.array(cam_to_scene.transform_vector((0.0, 1.0, 0.0)))

    centroids = [pqr_model.atoms.scene_coords.mean(axis=0) for _, pqr_model in groups]
    anchor = np.mean(centroids, axis=0)

    mean_col = (n_cols - 1) / 2.0
    mean_row = (n_rows - 1) / 2.0

    for i, ((dx_model, pqr_model), centroid) in enumerate(zip(groups, centroids)):
        row = i // n_cols
        col = i % n_cols
        dx_offset = (col - mean_col) * COL_SPACING
        dy_offset = -(row - mean_row) * ROW_SPACING
        target = anchor + dx_offset * right + dy_offset * up

        delta = target - centroid
        t = translation(delta)
        # move the pair (map + surface) as a rigid unit, keeping them superposed
        pqr_model.position = t * pqr_model.position
        dx_model.position  = t * dx_model.position


def main(session):
    run(session, f"lighting {LIGHTING_STYLE}")

    # Reset the camera to the canonical orientation (X right, Y up, Z towards the
    # viewer) BEFORE computing the grid, which follows the camera axes.
    run(session, "view orient")

    pairs = find_pairs(session)
    if not pairs:
        session.logger.warning(
            f"electrostatics_chimerax: no .pqr/.dx pair found in "
            f"{PQR_DIR}/ e {DX_DIR}/."
        )
        return

    groups = []
    for name, pqr_path, dx_path in pairs:
        try:
            dx_model, pqr_model = open_and_style(session, pqr_path, dx_path)
            groups.append((dx_model, pqr_model))
        except Exception as e:
            session.logger.warning(f"electrostatics_chimerax: failed on '{name}': {e}")

    arrange_grid(session, groups)
    run(session, "view")

    if INDEPENDENT_ROTATION:
        run(session, 'mousemode leftMode "rotate independent"')


main(session)  # noqa: F821  -- 'session' is provided by ChimeraX
