#!/usr/bin/env python3
"""Prepares the RFdiffusion trajectory (TCR binder over pMHC) for the ChimeraX video.

Steps:
  1. Reads a trajectory without MODEL records (RFdiffusion default)
  2. Rebuilds the carbonyl O atom of the binder chain (needed for DSSP/SS)
  3. Optionally inserts the final structure as frame 1 (separate file)
  4. Filters out frames with NaN/Inf and inconsistent atom counts
  5. Reverses the order (final diffusion state -> initial)
  6. Writes a PDB with proper MODEL/ENDMDL records

Usage:
  python analysis/run.py diffusion-prep

Inputs in data/binders/diffusion_video/; output
results/diffusion_video/traj_ready.pdb. Record the video in ChimeraX with
binders/diffusion_video/record_diffusion.py."""

import os

from collections import Counter, defaultdict

import numpy as np

from analysis.common import paths

# ══════════════════════════════════════════════════════════════════════════════
# FLAGS
# ══════════════════════════════════════════════════════════════════════════════

_DATA = str(paths.BINDER_DATA / "diffusion_video")
INPUT_TRAJ    = os.path.join(_DATA, "tcr_binder_run3-9_754_Xt-1_traj.pdb")

# Final RFdiffusion structure (separate PDB) to insert as frame 1.
# Leave "" to skip it.
FINAL_STRUCT  = os.path.join(_DATA, "tcr_binder_run3-9_754_packed_9_1_af2pred_packed_31_1_af2pred_0001.pdb")

OUTPUT        = str(paths.RESULTS / "diffusion_video" / "traj_ready.pdb")

# Binder chain (backbone-only, where O is rebuilt)
BINDER_CHAIN  = "A"

# Rebuild O in the binder chain?
# True  = DSSP works, correct cartoon
# False = leave as is (no O)
RECONSTRUCT_O = True

# Reverse the trajectory?
# True  = frame 1 = final diffusion structure (recommended for the video)
# False = file order (frame 1 = initial noise)
REVERSE       = True

# ══════════════════════════════════════════════════════════════════════════════
# FUNCTIONS
# ══════════════════════════════════════════════════════════════════════════════

def parse_frames(path):
    """Reads a PDB with or without MODEL records; returns a list of lists of lines."""
    frames, current = [], []
    with open(path) as f:
        for line in f:
            if line.startswith("MODEL"):
                current = []
            elif line.startswith("ENDMDL"):
                if current:
                    frames.append(current)
                current = []
            elif line.startswith("END") and not line.startswith("ENDMDL"):
                if current:
                    frames.append(current)
                current = []
            else:
                current.append(line)
    if current:
        frames.append(current)
    return frames


def has_bad_coords(frame):
    for l in frame:
        if l.startswith(("ATOM", "HETATM")):
            try:
                if not all(np.isfinite(float(l[c:c+8])) for c in [30, 38, 46]):
                    return True
            except ValueError:
                return True
    return False


def n_atoms(frame):
    return sum(1 for l in frame if l.startswith(("ATOM", "HETATM")))


def get_atom_coords(frame, chain):
    """    Returns a dict {resnum: {atom_name: (x,y,z)}} for one chain.
    """
    residues = defaultdict(dict)
    for l in frame:
        if l.startswith(("ATOM", "HETATM")) and l[21] == chain:
            resnum    = int(l[22:26])
            atom_name = l[12:16].strip()
            xyz       = (float(l[30:38]), float(l[38:46]), float(l[46:54]))
            residues[resnum][atom_name] = xyz
    return residues


def reconstruct_O(residues):
    """    Rebuilds the carbonyl O of each residue with standard geometry:
      O_i = C_i + 1.23 * normalize( (C_i - CA_i) + (C_i - N_{i+1}) )
    which places O in the peptide plane, opposite to the N of the next residue.
    The last residue uses the reflected C-CA vector.
    """
    resnums = sorted(residues.keys())
    updated = {}

    for idx, res in enumerate(resnums):
        atoms = residues[res]
        if "O" in atoms:
            updated[res] = atoms
            continue
        if "C" not in atoms or "CA" not in atoms:
            updated[res] = atoms
            continue

        C  = np.array(atoms["C"])
        CA = np.array(atoms["CA"])

        # normalized C→CA vector
        v1 = CA - C
        v1 = v1 / (np.linalg.norm(v1) + 1e-9)

        # C→N_next vector (if available)
        if idx + 1 < len(resnums):
            next_res = resnums[idx + 1]
            if "N" in residues[next_res]:
                N_next = np.array(residues[next_res]["N"])
                v2 = N_next - C
                v2 = v2 / (np.linalg.norm(v2) + 1e-9)
                direction = v1 + v2            # bisector CA-C-N_next
            else:
                direction = v1
        else:
            # last residue: O points away from CA
            direction = v1

        norm = np.linalg.norm(direction)
        if norm < 1e-6:
            direction = v1
            norm = np.linalg.norm(direction)

        O = C - 1.23 * (direction / norm)     # O is opposite to the bisector

        new_atoms = dict(atoms)
        new_atoms["O"] = tuple(O)
        updated[res] = new_atoms

    return updated


def build_atom_line(template_line, x, y, z):
    """Replaces XYZ in an ATOM line, keeping every other field."""
    line = list(template_line)
    for i, val in enumerate([x, y, z]):
        col = 30 + i * 8
        line[col:col+8] = f"{val:8.3f}"
    return "".join(line)


def inject_O_into_frame(frame, chain):
    """    Rebuilds the carbonyl O and inserts it in the frame after the C atom of each residue.
    """
    residues = get_atom_coords(frame, chain)
    residues = reconstruct_O(residues)

    # ATOM line template per (chain, resnum, atom_name), to keep the fields
    templates = {}
    for l in frame:
        if l.startswith(("ATOM", "HETATM")) and l[21] == chain:
            key = (int(l[22:26]), l[12:16].strip())
            templates[key] = l

    # Rebuild the frame line by line, inserting O after C
    new_frame = []
    last_atom_line = None

    # Collect non-ATOM lines and ATOM lines of the other chains, to keep the order
    atom_lines_chain = []

    for l in frame:
        if l.startswith(("ATOM", "HETATM")) and l[21] == chain:
            atom_lines_chain.append(l)
        else:
            # Store non-ATOM lines to put them back later
            pass

    # Rebuild only the binder chain, with O
    seen_residues = set()
    new_chain_lines = []
    for l in atom_lines_chain:
        resnum    = int(l[22:26])
        atom_name = l[12:16].strip()
        new_chain_lines.append(l)

        # After C, insert O (if rebuilt and not already present)
        if atom_name == "C" and "O" in residues.get(resnum, {}) and (resnum, "O") not in templates:
            x, y, z = residues[resnum]["O"]
            # The O line is based on the C line, with a different atom name
            o_line = list(l)
            o_line[12:16] = list(" O  ")
            o_line[30:38] = list(f"{x:8.3f}")
            o_line[38:46] = list(f"{y:8.3f}")
            o_line[46:54] = list(f"{z:8.3f}")
            new_chain_lines.append("".join(o_line))

    # Reassemble the frame: replace the lines of the binder chain
    new_frame = []
    binder_inserted = False
    for l in frame:
        if l.startswith(("ATOM", "HETATM")) and l[21] == chain:
            if not binder_inserted:
                new_frame.extend(new_chain_lines)
                binder_inserted = True
            # Skip these lines (already inserted above)
        else:
            new_frame.append(l)

    return new_frame


def frame_from_struct(final_path, template_frame, chain):
    """    Creates a frame with the final structure, using the atom template of the
    trajectory. Coordinates come from the final PDB, PDB fields from the
    template. Atoms not found in the final PDB keep the template coordinates.
    """
    # Parse the final structure
    final_frames = parse_frames(final_path)
    if not final_frames:
        raise ValueError(f"No frame found in {final_path}")
    final_frame = final_frames[0]

    # Final coordinates: {chain: {(resnum, atom_name): (x,y,z)}}
    final_coords = defaultdict(dict)
    for l in final_frame:
        if l.startswith(("ATOM", "HETATM")):
            ch   = l[21]
            rnum = int(l[22:26])
            anam = l[12:16].strip()
            xyz  = (float(l[30:38]), float(l[38:46]), float(l[46:54]))
            final_coords[ch][(rnum, anam)] = xyz

    # Rebuild the frame from the template (same order/fields) with the final coordinates
    new_frame = []
    for l in template_frame:
        if l.startswith(("ATOM", "HETATM")):
            ch   = l[21]
            rnum = int(l[22:26])
            anam = l[12:16].strip()
            key  = (rnum, anam)
            if key in final_coords.get(ch, {}):
                x, y, z = final_coords[ch][key]
                l = build_atom_line(l, x, y, z)
        new_frame.append(l)

    return new_frame


def write_output(frames, path):
    with open(path, "w") as f:
        for i, frame in enumerate(frames, start=1):
            f.write(f"MODEL     {i:4d}\n")
            for line in frame:
                f.write(line)
            if not any(l.startswith("TER") for l in frame):
                f.write("TER\n")
            f.write("ENDMDL\n")

def align_frame_to_reference(mobile_frame, ref_frame, align_chain="B"):
    """    Aligns mobile_frame to ref_frame using the Cα atoms of the given chain
    (minimum RMSD). Returns mobile_frame with transformed coordinates.
    """
    def get_ca(frame, chain):
        cas = {}
        for l in frame:
            if l.startswith(("ATOM", "HETATM")) and l[21] == chain and l[12:16].strip() == "CA":
                resnum = int(l[22:26])
                cas[resnum] = np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])])
        return cas

    mob_ca = get_ca(mobile_frame, align_chain)
    ref_ca = get_ca(ref_frame, align_chain)

    # Common residues
    common = sorted(set(mob_ca) & set(ref_ca))
    if len(common) < 3:
        print(f"    ⚠️  Few common Cα atoms ({len(common)}) — alignment skipped")
        return mobile_frame

    mob_pts = np.array([mob_ca[r] for r in common])
    ref_pts = np.array([ref_ca[r] for r in common])

    # Kabsch
    mob_c = mob_pts.mean(axis=0)
    ref_c = ref_pts.mean(axis=0)
    mob_pts -= mob_c
    ref_pts -= ref_c

    H = mob_pts.T @ ref_pts
    U, S, Vt = np.linalg.svd(H)
    d = np.linalg.det(Vt.T @ U.T)
    D = np.diag([1, 1, d])
    R = Vt.T @ D @ U.T

    # Apply the transformation to ALL atoms of the mobile frame
    new_frame = []
    for l in mobile_frame:
        if l.startswith(("ATOM", "HETATM")):
            xyz = np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])])
            xyz_new = R @ (xyz - mob_c) + ref_c
            l = build_atom_line(l, xyz_new[0], xyz_new[1], xyz_new[2])
        new_frame.append(l)

    print(f"    Aligned by {len(common)} Cα atoms of chain {align_chain}")
    return new_frame


# ══════════════════════════════════════════════════════════════════════════════
# MAIN
# ══════════════════════════════════════════════════════════════════════════════

def main():
    print("\n" + "═"*60)
    print("  prep_traj.py")
    print("═"*60)

    # 1. Read the trajectory
    print(f"\n[1] Reading {INPUT_TRAJ}...")
    frames = parse_frames(INPUT_TRAJ)
    print(f"    {len(frames)} frames found")

    # 2. Filter NaN/Inf
    print("\n[2] Filtering NaN/Inf...")
    clean = []
    for i, f in enumerate(frames):
        if has_bad_coords(f):
            print(f"    Frame {i+1:3d}: ❌ NaN/Inf — discarded")
        else:
            clean.append(f)
    print(f"    {len(clean)} valid frames")

    # 3. Normalize the atom count (no O yet)
    print("\n[3] Normalizing the atom count...")
    counts = [n_atoms(f) for f in clean]
    target = Counter(counts).most_common(1)[0][0]
    print(f"    Target: {target} atoms/frame")
    consistent = []
    for i, f in enumerate(clean):
        n = n_atoms(f)
        if n != target:
            print(f"    Frame {i+1:3d}: ❌ {n} atoms — discarded")
        else:
            consistent.append(f)
    print(f"    {len(consistent)} consistent frames")

    # 4. Rebuild the carbonyl O of the binder
    if RECONSTRUCT_O:
        print(f"\n[4] Rebuilding the O atom of chain {BINDER_CHAIN}...")
        reconstructed = []
        for i, f in enumerate(consistent):
            new_f = inject_O_into_frame(f, BINDER_CHAIN)
            reconstructed.append(new_f)
            if i == 0:
                # Check the result
                new_n = n_atoms(new_f)
                old_n = n_atoms(f)
                print(f"    Example, frame 1: {old_n} → {new_n} atoms (+{new_n - old_n} rebuilt O)")
        consistent = reconstructed
    else:
        print("\n[4] O rebuilding disabled (RECONSTRUCT_O=False)")

    # 5. Add the final structure
    if FINAL_STRUCT:
        print(f"\n[5] Adding the final structure: {FINAL_STRUCT}...")
        try:
            # Reference frame (after the O rebuilding) used as the template
            template = consistent[-1]  # last trajectory frame = most structured
            final_frame = frame_from_struct(FINAL_STRUCT, template, BINDER_CHAIN)
            # Appended at the END of the list (becomes frame 1 after the reversal)
            final_frame = align_frame_to_reference(final_frame, consistent[-1], align_chain="B")
            consistent.insert(0, final_frame)
            print(f"    ✅ Final structure added ({n_atoms(final_frame)} atoms)")
        except Exception as e:
            print(f"    ❌ Error loading the final structure: {e}")
            print(f"       Continuing without it...")
    else:
        print("\n[5] Final structure not set (FINAL_STRUCT=\"\")")

    # 6. Revert
    if REVERSE:
        consistent.reverse()
        print(f"\n[6] Trajectory reversed ✅")
        if FINAL_STRUCT:
            print(f"    Frame 1 = final structure (most structured)")
        print(f"    Frame {len(consistent)} = initial diffusion noise")
    else:
        print(f"\n[6] Not reversed (REVERSE=False)")

    # 7. Save
    print(f"\n[7] Saving {OUTPUT}...")
    write_output(consistent, OUTPUT)
    print(f"    ✅ {len(consistent)} frames → {OUTPUT}")

    print(f"""
━━━ ChimeraX ━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━
open {OUTPUT} coordsets true
cartoon
dssp #1
coordset #1 computeSs true loop 999 bounce true
━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━
""")


def add_arguments(p):
    pass


def cli(args):
    os.makedirs(os.path.dirname(OUTPUT), exist_ok=True)
    main()


if __name__ == "__main__":
    main()
