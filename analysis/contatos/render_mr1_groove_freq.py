from chimerax.core.commands import run

target_pdb = "/home/rocio.maidana/Documents/pMHCfold/version6/pdb_data/filter/step9/pdb/1_mhc_only/4pja_mhc_groove.pdb"
ref_pdb = "/home/rocio.maidana/Documents/pMHCfold/version6/pdb_data/filter/step9/pdb/1_mhc_only/3h7b_mhc_groove.pdb"
defattr = "/home/rocio.maidana/Documents/pMHCfold/version6/analysis/contatos/data/mr1_4pja_tcrfreq_helixonly.defattr"
out_png = "/home/rocio.maidana/Documents/pMHCfold/version6/analysis/contatos/mr1_4pja_groove_render.png"

# same canonical orientation anchor + camera used by the project's generic
# grid pipeline (structure_grid/render_structure_grid_chimerax.py,
# DEFAULT_ANCHOR_PDB / DEFAULT_VIEW_MATRIX, 3H7B-based) -- NOT the
# view_2026-09-10 matrix from umap/pdbs/render_mhc_classes_chimerax.py (that
# was this session's first, wrong guess).
VIEW_MATRIX = (
    "-1,1.2246e-16,1.3168e-41,0.55471,"
    "1.2246e-16,1,1.2246e-16,-2.8858,"
    "1.4997e-32,1.2246e-16,-1,-83.568"
)

run(session, "close all")
run(session, f"open {ref_pdb}")      # model #1: orientation anchor (3H7B), hidden
run(session, "rename #1 orientation_anchor")
run(session, "hide #1 models")
run(session, f"open {target_pdb}")   # model #2
run(session, "matchmaker #2/A to #1/A")

run(session, f"defattr {defattr}")

run(session, "set bgColor white")
run(session, "graphics silhouettes true")
run(session, "material dull")
run(session, "lighting soft")
run(session, "hide #2 atoms")
run(session, "show #2 cartoon")
run(session, "cartoon style #2/A width 1.4 thickness 1.0")

run(session, "color #2/A white target c")
run(session, "color byattribute r:tcrfreq #2/A palette YlOrRd range 0,1 target c novalue white")

run(session, f"view matrix camera {VIEW_MATRIX}")
run(session, f"save {out_png} width 2000 height 1653 supersample 4")
run(session, "exit")
