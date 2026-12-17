"""record_diffusion.py — ChimeraX script that records the pMHC diffusion trajectory

  - Opens a reference MHC PDB (all-atom, with peptide) as the anchor
  - Aligns the trajectory to the anchor by the MHC (matchmaker)
  - Hides the MHC of the trajectory and shows the one of the anchor
  - Animates only the binder (binder chain of the trajectory)
  - Records an MP4 (and optionally converts it to GIF via ffmpeg)

Usage (after `python analysis/run.py diffusion-prep`):
  chimerax --script analysis/binders/diffusion_video/record_diffusion.py
  or: open record_diffusion.py  (in the ChimeraX command line)"""

from chimerax.core.commands import run

# ══════════════════════════════════════════════════════════════════════════════
# FLAGS
# ══════════════════════════════════════════════════════════════════════════════

# ── Files ─────────────────────────────────────────────────────────────────────
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))))   # repository root
from analysis.common import paths  # noqa: E402
TRAJ_FILE     = str(paths.RESULTS / "diffusion_video" / "traj_ready.pdb")  # from `run.py diffusion-prep`

# Reference MHC PDB (all-atom, with peptide).
# Leave "" to use the MHC of the trajectory itself.
REFERENCE_MHC = str(paths.BINDER_DATA / "diffusion_video" / "mhc.pdb")

# ── Chains ────────────────────────────────────────────────────────────────────
# In the trajectory:
CHAIN_BINDER      = "A"    # diffused binder chain (animated)
CHAIN_MHC_TRAJ    = "B"    # MHC chain in the trajectory (used for the alignment, then hidden)

# In the reference (only relevant if REFERENCE_MHC != ""):
CHAIN_MHC_REF     = "A"    # MHC chain in the reference PDB
CHAIN_PEP_REF     = "C"    # peptide chain in the reference PDB ("" if absent)

# ── Output ────────────────────────────────────────────────────────────────────
OUTPUT_DIR    = str(paths.results("diffusion_video"))
OUTPUT_NAME   = "diffusion"
SAVE_MP4      = True
SAVE_GIF      = False         # requires ffmpeg

# ── Quality ──────────────────────────────────────────────────────────────────
WIDTH         = 1920
HEIGHT        = 1080
FPS           = 60
TRAJ_FPS      = 5             # trajectory frames per second (< FPS = slower)
SUPERSAMPLE   = 3             # antialiasing (1=draft, 3=publication)
PAUSE_FRAMES  = max(1, FPS // TRAJ_FPS)

# ── Colors ────────────────────────────────────────────────────────────────────
BG_COLOR      = "white"

MHC_COLOR     = "#b0b0b0"    # gray: MHC
PEPTIDE_COLOR = "#ff9900"    # amber orange: peptide
BINDER_COLOR  = "#4682b4"    # steel blue: diffused binder

# high-contrast alternatives (white background):
#   MHC "#b0b0b0" / BINDER "#e63946"   (gray / red)
#   MHC "#b0b0b0" / BINDER "#2a9d8f"   (gray / teal)
#   MHC "#b0b0b0" / BINDER "#9370db"   (gray / lilac)

# ── Representation ────────────────────────────────────────────────────────────
SHOW_CARTOON      = True
SHOW_SURFACE      = True
SURFACE_ALPHA     = 80        # surface transparency (0=opaque, 100=invisible)
SHOW_ATOMS        = False
ATOM_STYLE        = "stick"
PEPTIDE_AS_STICKS = True      # peptide as sticks in addition to the cartoon

# ── Lighting / scene ──────────────────────────────────────────────────────────
LIGHTING      = "full"        # "full" | "soft" | "simple" | "flat"
SHADOWS       = True
SILHOUETTES   = True          # black outline

# ── Camera ────────────────────────────────────────────────────────────────────
CAMERA_MODE   = "ortho"       # "ortho" | "mono" (perspective)
PRE_ROTATE_X  = -30           # tilt; 0 = pure top-down
PRE_ROTATE_Z  = 0
ZOOM_FACTOR   = 0.7

# ══════════════════════════════════════════════════════════════════════════════
# SCRIPT
# ══════════════════════════════════════════════════════════════════════════════

def cmd(session, command):
    print(f"  → {command}")
    run(session, command)


def style_reference_mhc(session):
    """Styles the reference PDB (#1): gray MHC + orange peptide."""
    cmd(session, "hide #1 atoms")
    cmd(session, "show #1 cartoons")
    cmd(session, f"color #1/{CHAIN_MHC_REF} {MHC_COLOR} target acr")

    if CHAIN_PEP_REF:
        cmd(session, f"color #1/{CHAIN_PEP_REF} {PEPTIDE_COLOR} target acr")
        if PEPTIDE_AS_STICKS:
            cmd(session, f"show #1/{CHAIN_PEP_REF} atoms")
            cmd(session, f"style #1/{CHAIN_PEP_REF} stick")

    if SHOW_SURFACE:
        pep_excl = f" & ~/{CHAIN_PEP_REF}" if CHAIN_PEP_REF else ""
        cmd(session, f"surface #1/{CHAIN_MHC_REF}{pep_excl}")
        cmd(session, f"color #1/{CHAIN_MHC_REF} {MHC_COLOR} target s")
        cmd(session, f"transparency #1/{CHAIN_MHC_REF} {SURFACE_ALPHA} target s")


def style_trajectory(session, traj_model):
    """Styles the trajectory: hides the MHC, shows only the animated binder."""
    # Clear the session
    cmd(session, f"hide #{traj_model} atoms")
    cmd(session, f"hide #{traj_model} cartoons")
    cmd(session, f"~surface #{traj_model}")

    # Hide the MHC of the trajectory (the reference is shown instead)
    cmd(session, f"hide #{traj_model}/{CHAIN_MHC_TRAJ} cartoons")
    cmd(session, f"hide #{traj_model}/{CHAIN_MHC_TRAJ} atoms")

    # Binder
    if SHOW_CARTOON:
        cmd(session, f"show #{traj_model}/{CHAIN_BINDER} cartoons")
        cmd(session, f"dssp #{traj_model}/{CHAIN_BINDER}")
    if SHOW_ATOMS:
        cmd(session, f"show #{traj_model}/{CHAIN_BINDER} atoms")
        cmd(session, f"style #{traj_model}/{CHAIN_BINDER} {ATOM_STYLE}")

    cmd(session, f"color #{traj_model}/{CHAIN_BINDER} {BINDER_COLOR} target acr")

    if SHOW_SURFACE:
        cmd(session, f"surface #{traj_model}/{CHAIN_BINDER}")
        cmd(session, f"color #{traj_model}/{CHAIN_BINDER} {BINDER_COLOR} target s")
        cmd(session, f"transparency #{traj_model}/{CHAIN_BINDER} {SURFACE_ALPHA} target s")


def main(session):
    print("\n" + "═"*60)
    print("  record_diffusion.py — starting")
    print("═"*60)

    use_reference = bool(REFERENCE_MHC)

    # ── 1. Open the models ─────────────────────────────────────────────────────
    if use_reference:
        print(f"\n[1/7] Opening the reference MHC...")
        cmd(session, f'open "{REFERENCE_MHC}"')
        ref_model  = "1"

        print(f"\n[2/7] Opening the trajectory...")
        cmd(session, f'open "{TRAJ_FILE}" coordsets true')
        traj_model = "2"

        # ── 3. Align the trajectory to the reference ──────────────────────────
        print(f"\n[3/7] Aligning the trajectory to the reference by the MHC...")
        cmd(session,
            f"matchmaker #{traj_model}/{CHAIN_MHC_TRAJ} "
            f"to #{ref_model}/{CHAIN_MHC_REF} "
            f"showAlignment false")

        print("\n[4/7] Styling the reference...")
        style_reference_mhc(session)

        print("\n[5/7] Styling the trajectory (binder)...")
        style_trajectory(session, traj_model)

    else:
        # No reference: use the MHC of the trajectory
        print(f"\n[1/7] REFERENCE_MHC not set — using the MHC of the trajectory")
        print(f"\n[2/7] Opening the trajectory...")
        cmd(session, f'open "{TRAJ_FILE}" coordsets true')
        traj_model = "1"

        print("\n[3/7] (no alignment)")
        print("\n[4/7] Styling...")
        cmd(session, "hide #1 atoms")
        if SHOW_CARTOON:
            cmd(session, "show #1 cartoons")
            cmd(session, "dssp #1")
        cmd(session, f"color #1/{CHAIN_MHC_TRAJ} {MHC_COLOR} target acr")
        if CHAIN_PEP_REF:
            cmd(session, f"color #1/{CHAIN_PEP_REF} {PEPTIDE_COLOR} target acr")
            if PEPTIDE_AS_STICKS:
                cmd(session, f"show #1/{CHAIN_PEP_REF} atoms")
                cmd(session, f"style #1/{CHAIN_PEP_REF} stick")
        if SHOW_SURFACE:
            pep_excl = f" & ~/{CHAIN_PEP_REF}" if CHAIN_PEP_REF else ""
            cmd(session, f"surface #1/{CHAIN_MHC_TRAJ}{pep_excl}")
            cmd(session, f"color #1/{CHAIN_MHC_TRAJ} {MHC_COLOR} target s")
            cmd(session, f"transparency #1/{CHAIN_MHC_TRAJ} {SURFACE_ALPHA} target s")

        print("\n[5/7] Styling the binder...")
        cmd(session, f"color #1/{CHAIN_BINDER} {BINDER_COLOR} target acr")
        if SHOW_SURFACE:
            cmd(session, f"surface #1/{CHAIN_BINDER}")
            cmd(session, f"color #1/{CHAIN_BINDER} {BINDER_COLOR} target s")
            cmd(session, f"transparency #1/{CHAIN_BINDER} {SURFACE_ALPHA} target s")

    # ── 6. Scene and camera ───────────────────────────────────────────────────
    print("\n[6/7] Setting up the scene...")
    cmd(session, f"set bgColor {BG_COLOR}")
    cmd(session, f"lighting {LIGHTING}")
    if SHADOWS:
        cmd(session, "lighting shadows true")
    if SILHOUETTES:
        cmd(session, "graphics silhouettes true")
    cmd(session, f"camera {CAMERA_MODE}")

    cmd(session, "view")
    cmd(session, "turn x -90")
    if PRE_ROTATE_X != 0:
        cmd(session, f"turn x {PRE_ROTATE_X}")
    if PRE_ROTATE_Z != 0:
        cmd(session, f"turn z {PRE_ROTATE_Z}")
    cmd(session, f"zoom {ZOOM_FACTOR}")
    cmd(session, "clip off")
    cmd(session, f"windowsize {WIDTH} {HEIGHT}")

    # -- 7. Record --────────────────────────────────────────────────────────────
    print("\n[7/7] Recording the video...")

    # Actual number of trajectory frames
    traj_m = None
    for m in session.models:
        if hasattr(m, 'num_coordsets') and m.num_coordsets > 1:
            traj_m = m
            break
    total_traj_frames = traj_m.num_coordsets if traj_m else 50
    wait_frames = total_traj_frames * PAUSE_FRAMES + 10
    print(f"  Trajectory: {total_traj_frames} frames × {PAUSE_FRAMES} pause = {wait_frames} video frames")

    cmd(session, f"coordset #{traj_model} 1")

    if SAVE_MP4:
        out_mp4 = f"{OUTPUT_DIR}/{OUTPUT_NAME}.mp4"
        print(f"  Recording MP4 → {out_mp4}")
        cmd(session, f"movie record size {WIDTH},{HEIGHT} supersample {SUPERSAMPLE}")
        cmd(session, f"coordset #{traj_model} "
                     f"computeSs {str(SHOW_CARTOON).lower()} "
                     f"pauseFrames {PAUSE_FRAMES}")
        cmd(session, f"wait {wait_frames}")
        cmd(session, f'movie encode "{out_mp4}" framerate {FPS} quality highest')
        print(f"  ✅ MP4 saved: {out_mp4}")

    if SAVE_GIF:
        import subprocess
        out_gif         = f"{OUTPUT_DIR}/{OUTPUT_NAME}.gif"
        out_mp4_for_gif = f"{OUTPUT_DIR}/{OUTPUT_NAME}_for_gif.mp4"
        print(f"  Recording an intermediate MP4 for the GIF...")
        cmd(session, f"coordset #{traj_model} 1")
        cmd(session, f"movie record size {WIDTH},{HEIGHT} supersample {SUPERSAMPLE}")
        cmd(session, f"coordset #{traj_model} "
                     f"computeSs {str(SHOW_CARTOON).lower()} "
                     f"pauseFrames {PAUSE_FRAMES}")
        cmd(session, f"wait {wait_frames}")
        cmd(session, f'movie encode "{out_mp4_for_gif}" framerate {FPS} quality highest')
        palette = f"{OUTPUT_DIR}/palette.png"
        subprocess.run(["ffmpeg", "-y", "-i", out_mp4_for_gif,
                        "-vf", "fps=15,scale=960:-1:flags=lanczos,palettegen", palette])
        subprocess.run(["ffmpeg", "-y", "-i", out_mp4_for_gif, "-i", palette,
                        "-filter_complex",
                        "fps=15,scale=960:-1:flags=lanczos[x];[x][1:v]paletteuse",
                        out_gif])
        print(f"  ✅ GIF saved: {out_gif}")

    print("\n" + "═"*60)
    print("  Done!")
    print("═"*60 + "\n")


main(session)  # noqa: F821  -- 'session' is provided by ChimeraX
