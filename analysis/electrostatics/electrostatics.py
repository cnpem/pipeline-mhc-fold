#!/usr/bin/env python3
"""Electrostatics (PDB2PQR + APBS) of the MHC chain of each representative structure.

Input structures come from `run.py contact-bfactor --grouping gene`: the
B-factor of each chain A (MHC) atom holds the % of group members that contact
that residue. The .pqr format replaces occupancy/B-factor with charge/radius,
so the input structure is copied next to the .pqr/.dx with the same base name;
both can then be opened together in ChimeraX.

Groups of the representatives table without any contact interface (e.g. UL18)
have no *_bfactor.pdb. For those, the plain chain A of the representative is
used as input (see find_extra_inputs_without_bfactor()).

Output: results/electrostatics/{pqr,dx,logs,original_bfactor}/"""

import csv
import glob
import logging
import math
import multiprocessing
import os
import re
import shutil
import subprocess
import sys
import traceback
from dataclasses import dataclass, field


# =============================================================================
# CONFIG
# =============================================================================

# Input structures: the *_bfactor.pdb files of `contact-bfactor --grouping gene`
INPUT_GLOB = "bfactor_representatives/*_bfactor.pdb"

# CSV with the representative (by TM-score) of each analysis_group. Used to find
# the groups that are not in INPUT_GLOB (see find_extra_inputs_without_bfactor()).
REPRESENTATIVES_CSV = "top1_representatives_tm_score.csv"

# Folder with the plain chain A (MHC) of EACH representative of the CSV above
# (file name "<lowercase pdb><CHAINA_REP_SUFFIX>").
CHAINA_REP_DIR = "tmp_chainA_pdbs"
CHAINA_FALLBACK_DIR = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                                   "data", "electrostatics", "chainA_fallback")
CHAINA_REP_SUFFIX = "_rep_chainA.pdb"

# The input structures also hold the groove ligand (peptide/lipid).
# Electrostatics is computed ONLY on the MHC chain: the ligand is filtered out
# before pdb2pqr/apbs (see filter_chain()). The copy in original_bfactor/ is the
# complete input file, as a visual reference.
MHC_CHAIN_ID = "A"

# Output folder (pqr/, dx/, logs/ and original_bfactor/ are created in it)
OUTPUT_DIR = "electrostatics_output"

# --- PDB2PQR ---
PDB2PQR_BIN = "pdb2pqr30"          # or "pdb2pqr", depending on what is in the PATH
FORCE_FIELD = "PARSE"              # PARSE / AMBER / CHARMM
PH = 7.4
TITRATION_METHOD = "propka"        # --titration-state-method

# --- APBS ---
APBS_BIN = "apbs"
IONIC_STRENGTH_M = 0.15            # NaCl, mol/L
# Ionic species (charge, radius in Å) inserted in the elec block. The .in file
# written by pdb2pqr 3.x has no "ion" lines, so edit_apbs_input() always writes
# them (standard APBS radii for Na+/Cl-).
ION_SPECIES = ((+1, 2.0), (-1, 1.8))
PROTEIN_DIELECTRIC = 2.0
SOLVENT_DIELECTRIC = 78.54

# --- Grid (cglen/fglen/dime), computed per structure from the bounding box
#     of the .pqr (see build_apbs_grid()) ---
GRID_MARGIN_MODE = "percent"       # "percent" or "fixed"
GRID_MARGIN_PERCENT = 0.20         # used if GRID_MARGIN_MODE == "percent" (20% per side)
GRID_MARGIN_FIXED_ANGSTROM = 20.0  # used if GRID_MARGIN_MODE == "fixed" (Å per side)
COARSE_GRID_FACTOR = 1.7           # cglen = fglen * this factor (coarse grid > fine grid)
FINE_GRID_SPACING_ANGSTROM = 0.5   # target resolution of the fine grid (Å/point); sets the minimum dime
MIN_DIME = 33                      # lower bound (33 = 2^5+1)

# --- Backbone gap detection (logged as a warning, does not abort) ---
GAP_CA_DISTANCE_THRESHOLD_ANGSTROM = 4.5   # a longer consecutive CA-CA distance = gap

# --- Parallelism ---
# Each apbs/pdb2pqr process uses ~1-2 GB of RAM (grids of ~257x129x129), so the
# number of workers is bounded by memory rather than by CPU count.
N_WORKERS = 3

# --- pdb2pqr intermediate files (the generated .in, propka logs, etc.) ---
KEEP_PDB2PQR_INTERMEDIATES = False

# Timeout per step (seconds)
SUBPROCESS_TIMEOUT_SECONDS = 1800


# =============================================================================
# Derived configuration / internal constants
# =============================================================================

PQR_DIR      = os.path.join(OUTPUT_DIR, "pqr")
DX_DIR       = os.path.join(OUTPUT_DIR, "dx")
LOG_DIR      = os.path.join(OUTPUT_DIR, "logs")
ORIGINAL_DIR = os.path.join(OUTPUT_DIR, "original_bfactor")
INTERMEDIATE_DIR = os.path.join(OUTPUT_DIR, "pdb2pqr_intermediates")


@dataclass
class StructureResult:
    name: str
    success: bool
    stage: str = ""            # step where it stopped, if it failed ("gap_check", "pdb2pqr", "apbs_input", "apbs", ...)
    error: str = ""
    warnings: list = field(default_factory=list)
    note: str = ""             # e.g. "no contact B-factor (group without interface)"


# =============================================================================
# Groups without a contact interface (no *_bfactor.pdb): input from the CSV
# =============================================================================

def sanitize_group_name(name):
    """Normalizes analysis_group (e.g. 'HLA Class Ia / HLA-A') to the file name
    style of bfactor_representatives/ (underscores, no special characters)."""
    return re.sub(r"[^0-9A-Za-z]+", "_", name).strip("_")


def find_extra_inputs_without_bfactor(bfactor_paths):
    """Reads REPRESENTATIVES_CSV (one representative per analysis_group) and finds
    the groups whose representative has no *_bfactor.pdb in bfactor_paths,
    i.e. groups without any contact interface (e.g. UL18/3D2U).

    For each of them, takes the plain chain A (MHC) of the representative from
    CHAINA_REP_DIR as an extra input, without contact coloring.

    Returns a list of (pdb_path, name_without_extension) for process_one().
    """
    pdb_ids_with_bfactor = set()
    for p in bfactor_paths:
        m = re.search(r"_([0-9a-zA-Z]{4})_bfactor\.pdb$", os.path.basename(p))
        if m:
            pdb_ids_with_bfactor.add(m.group(1).lower())

    if not os.path.exists(REPRESENTATIVES_CSV):
        logging.warning(
            f"{REPRESENTATIVES_CSV} not found -- skipping the check for "
            "groups without a contact interface"
        )
        return []

    extra_inputs = []
    with open(REPRESENTATIVES_CSV, newline="") as fh:
        for row in csv.DictReader(fh):
            pdb_id = (row.get("pdb") or "").strip().lower()
            group = (row.get("analysis_group") or "").strip()
            if not pdb_id or pdb_id in pdb_ids_with_bfactor:
                continue

            chainA_path = os.path.join(CHAINA_REP_DIR, f"{pdb_id}{CHAINA_REP_SUFFIX}")
            # UL18/3d2u has no interface, so contact-bfactor does not write its chain A
            fb = os.path.join(CHAINA_FALLBACK_DIR, f"{pdb_id}{CHAINA_REP_SUFFIX}")
            if not os.path.exists(chainA_path) and os.path.exists(fb):
                chainA_path = fb
            if not os.path.exists(chainA_path):
                logging.warning(
                    f"Group '{group}' (pdb={pdb_id}) has neither a *_bfactor.pdb nor "
                    f"{chainA_path} -- left out of the electrostatics analysis"
                )
                continue

            name = f"{sanitize_group_name(group)}_{pdb_id}_rep_chainA"
            extra_inputs.append((chainA_path, name))
            logging.info(
                f"Group '{group}' (pdb={pdb_id}) has no contact interface -- "
                f"using the plain chain A of {chainA_path} (no contact B-factor)"
            )

    return extra_inputs


# =============================================================================
# Backbone gap detection (warning only)
# =============================================================================

def detect_backbone_gaps(pdb_path, threshold=GAP_CA_DISTANCE_THRESHOLD_ANGSTROM):
    """Walks the CA atoms of each chain in file order and reports consecutive
    pairs farther apart than the threshold (a backbone gap that pdb2pqr does
    not rebuild). Plain parser: only needs CA, chain and coordinates."""
    warnings = []
    chain_atoms = {}   # chain_id -> list of (resseq, x, y, z)

    with open(pdb_path) as fh:
        for line in fh:
            if not line.startswith(("ATOM", "HETATM")):
                continue
            atom_name = line[12:16].strip()
            if atom_name != "CA":
                continue
            chain_id = line[21].strip() or "_"
            try:
                resseq = int(line[22:26])
                x = float(line[30:38])
                y = float(line[38:46])
                z = float(line[46:54])
            except ValueError:
                continue
            chain_atoms.setdefault(chain_id, []).append((resseq, x, y, z))

    for chain_id, atoms in chain_atoms.items():
        for (r1, x1, y1, z1), (r2, x2, y2, z2) in zip(atoms, atoms[1:]):
            dist = math.dist((x1, y1, z1), (x2, y2, z2))
            if dist > threshold:
                warnings.append(
                    f"chain {chain_id}: gap between residues {r1} and {r2} "
                    f"(CA-CA = {dist:.2f} A > {threshold:.2f} A)"
                )
    return warnings


# =============================================================================
# Chain filtering (removes the groove ligand before the electrostatics)
# =============================================================================

def filter_chain(input_pdb, output_pdb, chain_id=MHC_CHAIN_ID):
    """Writes a copy of input_pdb with only the atoms of chain_id (chain A, the
    MHC, by default), dropping the groove ligand (peptide/lipid)."""
    kept_any = False
    with open(input_pdb) as fin, open(output_pdb, "w") as fout:
        for line in fin:
            if line.startswith(("ATOM", "HETATM")):
                if line[21] == chain_id:
                    fout.write(line)
                    kept_any = True
            elif line.startswith("TER"):
                if line[21:22] == chain_id:
                    fout.write(line)
            elif line.startswith(("HEADER", "CRYST1", "REMARK", "MODEL", "ENDMDL")):
                fout.write(line)
        fout.write("END\n")

    if not kept_any:
        raise RuntimeError(
            f"no atom of chain '{chain_id}' found in {input_pdb} "
            "-- nothing to filter/run"
        )


# =============================================================================
# Bounding box of the .pqr + grid calculation (cglen/fglen/dime)
# =============================================================================

def pqr_bounding_box(pqr_path):
    """Reads x,y,z of each .pqr atom. PQR has no fixed columns for charge/radius,
    so the LAST 5 numeric fields of the line (x, y, z, charge, radius) are
    taken via split(), with or without a chain ID column."""
    xs, ys, zs = [], [], []
    with open(pqr_path) as fh:
        for line in fh:
            if not line.startswith(("ATOM", "HETATM")):
                continue
            fields = line.split()
            if len(fields) < 5:
                continue
            try:
                x, y, z, _charge, _radius = (float(v) for v in fields[-5:])
            except ValueError:
                continue
            xs.append(x)
            ys.append(y)
            zs.append(z)

    if not xs:
        raise ValueError(f"no atom read from {pqr_path}")

    return (max(xs) - min(xs), max(ys) - min(ys), max(zs) - min(zs))


def _nearest_pow2_plus1_at_least(n_points_needed):
    """Smallest value of the form 2^n + 1 that is >= n_points_needed."""
    n = 1
    while (2 ** n) + 1 < n_points_needed:
        n += 1
    return (2 ** n) + 1


def build_apbs_grid(bbox_xyz):
    """Computes cglen/fglen/dime from the .pqr bounding box (Å).

    - fglen = bbox + safety margin (percentage or fixed, see CONFIG)
    - cglen = fglen * COARSE_GRID_FACTOR (the coarse grid covers more space, so
      that the boundary conditions are not too close to the molecule)
    - dime  = smallest (2^n + 1) giving at least FINE_GRID_SPACING_ANGSTROM on
      the fine grid, bounded below by MIN_DIME. 2^n+1 is always a valid grid
      for the APBS multigrid solver.
    """
    fglen = []
    for dim in bbox_xyz:
        if GRID_MARGIN_MODE == "percent":
            fglen.append(dim * (1.0 + GRID_MARGIN_PERCENT))
        elif GRID_MARGIN_MODE == "fixed":
            fglen.append(dim + 2.0 * GRID_MARGIN_FIXED_ANGSTROM)
        else:
            raise ValueError(f"invalid GRID_MARGIN_MODE: {GRID_MARGIN_MODE!r}")

    cglen = [f * COARSE_GRID_FACTOR for f in fglen]

    dime = []
    for f in fglen:
        n_points_needed = math.ceil(f / FINE_GRID_SPACING_ANGSTROM) + 1
        n_points_needed = max(n_points_needed, MIN_DIME)
        dime.append(_nearest_pow2_plus1_at_least(n_points_needed))

    return tuple(cglen), tuple(fglen), tuple(dime)


# =============================================================================
# PDB2PQR
# =============================================================================

def run_pdb2pqr(input_pdb, pqr_path, apbs_in_path, log_fh):
    cmd = [
        PDB2PQR_BIN,
        f"--ff={FORCE_FIELD}",
        f"--with-ph={PH}",
        f"--titration-state-method={TITRATION_METHOD}",
        f"--apbs-input={apbs_in_path}",
        input_pdb,
        pqr_path,
    ]
    log_fh.write(f"$ {' '.join(cmd)}\n")
    log_fh.flush()
    result = subprocess.run(
        cmd, capture_output=True, text=True, timeout=SUBPROCESS_TIMEOUT_SECONDS
    )
    log_fh.write(result.stdout or "")
    log_fh.write(result.stderr or "")
    log_fh.flush()
    if result.returncode != 0:
        raise RuntimeError(
            f"pdb2pqr exited with code {result.returncode}:\n{result.stderr[-4000:]}"
        )
    if not os.path.exists(pqr_path):
        raise RuntimeError("pdb2pqr finished without error but the .pqr was not created")


# =============================================================================
# Editing of the APBS .in written by pdb2pqr (ions, dielectrics, grid, write)
# =============================================================================

def edit_apbs_input(apbs_in_path, pqr_path, dx_basename_no_ext):
    """Reads the .in written by pdb2pqr --apbs-input and sets the ionic strength,
    dielectrics, grid (cglen/fglen/dime) and output name of the potential map
    (write pot dx). The rest of the template (mol, elec type, bcfl, srfm, chgm,
    calcenergy, etc.) is kept as configured by pdb2pqr."""
    bbox = pqr_bounding_box(pqr_path)
    cglen, fglen, dime = build_apbs_grid(bbox)

    with open(apbs_in_path) as fh:
        text = fh.read()

    def fmt3(vals):
        return " ".join(f"{v:.3f}" for v in vals)

    def fmt_int3(vals):
        return " ".join(str(int(v)) for v in vals)

    text = re.sub(r"(?m)^(\s*cglen\s+).*$", lambda m: m.group(1) + fmt3(cglen), text)
    text = re.sub(r"(?m)^(\s*fglen\s+).*$", lambda m: m.group(1) + fmt3(fglen), text)
    text = re.sub(r"(?m)^(\s*dime\s+).*$", lambda m: m.group(1) + fmt_int3(dime), text)
    text = re.sub(r"(?m)^(\s*pdie\s+).*$", lambda m: m.group(1) + f"{PROTEIN_DIELECTRIC:.4f}", text)
    text = re.sub(r"(?m)^(\s*sdie\s+).*$", lambda m: m.group(1) + f"{SOLVENT_DIELECTRIC:.4f}", text)
    # Ions: drop any existing "ion" line and write those of ION_SPECIES right
    # before "pdie", inside the elec block. Without them APBS runs at 0 M.
    text = re.sub(r"(?m)^\s*ion\s+.*\n", "", text)
    ion_lines = "".join(
        f"    ion charge {q:+d} conc {IONIC_STRENGTH_M:.3f} radius {r:.2f}\n"
        for q, r in ION_SPECIES
    )
    text, n_sub = re.subn(r"(?m)^(\s*pdie\s+)", lambda m: ion_lines + m.group(1), text, count=1)
    if n_sub != 1:
        raise RuntimeError(f"'pdie' line not found in {apbs_in_path} -- cannot insert the ions")

    write_line = f"    write pot dx {dx_basename_no_ext}"
    # The "write" line must go INSIDE the "elec ... end" block; the file also has
    # a "read ... end" block before it, so the elec block is isolated first.
    elec_block = re.search(r"(?ms)^(\s*elec\b.*?\n)(\s*end\s*)$", text)
    if not elec_block:
        raise RuntimeError(
            f"'elec ... end' block not found in {apbs_in_path} -- "
            "unexpected format of the .in written by pdb2pqr"
        )
    block_body, block_end = elec_block.group(1), elec_block.group(2)
    if re.search(r"(?m)^\s*write\s+pot\s+dx\s+.*$", block_body):
        block_body = re.sub(r"(?m)^\s*write\s+pot\s+dx\s+.*$", write_line, block_body)
    else:
        block_body = block_body + write_line + "\n"
    text = text[: elec_block.start()] + block_body + block_end + text[elec_block.end():]

    with open(apbs_in_path, "w") as fh:
        fh.write(text)

    return cglen, fglen, dime


# =============================================================================
# APBS
# =============================================================================

def run_apbs(apbs_in_path, run_dir, log_fh):
    cmd = [APBS_BIN, os.path.basename(apbs_in_path)]
    log_fh.write(f"$ (cwd={run_dir}) {' '.join(cmd)}\n")
    log_fh.flush()
    result = subprocess.run(
        cmd, capture_output=True, text=True, timeout=SUBPROCESS_TIMEOUT_SECONDS, cwd=run_dir
    )
    log_fh.write(result.stdout or "")
    log_fh.write(result.stderr or "")
    log_fh.flush()
    if result.returncode != 0:
        raise RuntimeError(
            f"apbs exited with code {result.returncode}:\n{result.stderr[-4000:]}"
        )

    # Check the ionic strength actually used by APBS: every "ion species (X M
    # ionic strength)" line of the log must match IONIC_STRENGTH_M.
    used = [float(x) for x in re.findall(r"ion species \(([\d.]+) M ionic strength\)", result.stdout or "")]
    if not used or any(abs(x - IONIC_STRENGTH_M) > 1e-3 for x in used):
        raise RuntimeError(
            f"ionic strength used by apbs = {used} M, expected {IONIC_STRENGTH_M} M"
        )


# =============================================================================
# Per-structure pipeline
# =============================================================================

def process_one(input_pdb, name_override=None, note=""):
    name = name_override or os.path.splitext(os.path.basename(input_pdb))[0]
    result = StructureResult(name=name, success=False, note=note)

    os.makedirs(LOG_DIR, exist_ok=True)
    log_path = os.path.join(LOG_DIR, f"{name}.log")

    with open(log_path, "w") as log_fh:
        try:
            log_fh.write(f"=== {name} ===\n")

            # copy the COMPLETE input structure (with ligand and B-factor) to the output
            # folder under the same base name as the .pqr/.dx, as a visual reference
            os.makedirs(ORIGINAL_DIR, exist_ok=True)
            shutil.copy2(input_pdb, os.path.join(ORIGINAL_DIR, f"{name}.pdb"))

            # isolated working directory per structure (the apbs .in refers to the .pqr by
            # relative name, so apbs runs with cwd set to its folder)
            work_dir = os.path.join(INTERMEDIATE_DIR, name)
            os.makedirs(work_dir, exist_ok=True)

            # 1. Keep only the MHC chain (drops the groove ligand) -----------
            #    The gap check, pdb2pqr and apbs all run on this filtered version.
            result.stage = "filter_chain"
            filtered_pdb = os.path.join(work_dir, f"{name}_chain{MHC_CHAIN_ID}.pdb")
            filter_chain(input_pdb, filtered_pdb, chain_id=MHC_CHAIN_ID)

            # 2. Input validation (backbone gaps) ----------------------------
            result.stage = "gap_check"
            gap_warnings = detect_backbone_gaps(filtered_pdb)
            if gap_warnings:
                result.warnings.extend(gap_warnings)
                log_fh.write("Backbone gap WARNING(s) (does not abort):\n")
                for w in gap_warnings:
                    log_fh.write(f"  - {w}\n")

            pqr_path     = os.path.join(work_dir, f"{name}.pqr")
            apbs_in_path = os.path.join(work_dir, f"{name}.in")

            # 3. PDB2PQR -----------------------------------------------------
            result.stage = "pdb2pqr"
            run_pdb2pqr(filtered_pdb, pqr_path, apbs_in_path, log_fh)

            # 4. Edit the generated .in (ions, dielectrics, grid, write pot dx)
            result.stage = "apbs_input"
            cglen, fglen, dime = edit_apbs_input(apbs_in_path, pqr_path, name)
            log_fh.write(
                f"Computed grid -> cglen={cglen} fglen={fglen} dime={dime}\n"
            )

            # 5. APBS ----------------------------------------------------------
            result.stage = "apbs"
            run_apbs(apbs_in_path, work_dir, log_fh)

            # 6. Organize the final output: pqr/, dx/ with the same base name -
            result.stage = "organize_output"
            os.makedirs(PQR_DIR, exist_ok=True)
            os.makedirs(DX_DIR, exist_ok=True)

            shutil.copy2(pqr_path, os.path.join(PQR_DIR, f"{name}.pqr"))

            dx_candidates = glob.glob(os.path.join(work_dir, f"{name}*.dx"))
            if not dx_candidates:
                raise RuntimeError(
                    "apbs finished without error but no .dx was found "
                    f"in {work_dir} (expected {name}*.dx)"
                )
            for dx_src in dx_candidates:
                shutil.copy2(dx_src, os.path.join(DX_DIR, os.path.basename(dx_src)))

            if not KEEP_PDB2PQR_INTERMEDIATES:
                shutil.rmtree(work_dir, ignore_errors=True)

            result.success = True
            log_fh.write("OK\n")

        except Exception:
            tb = traceback.format_exc()
            result.error = tb
            log_fh.write("ERROR:\n")
            log_fh.write(tb + "\n")

    return result


# =============================================================================
# main
# =============================================================================

def main():
    input_paths = sorted(glob.glob(INPUT_GLOB))
    if not input_paths:
        print(f"No structure found for the pattern: {INPUT_GLOB}", file=sys.stderr)
        sys.exit(1)

    # tasks: list of (input_pdb, name_override, note). name_override is None for the
    # regular *_bfactor.pdb files (name taken from the file) and set for the groups
    # without a contact interface (see find_extra_inputs_without_bfactor()).
    tasks = [(p, None, "") for p in input_paths]

    no_contact_note = "no contact B-factor (group without a binder interface)"
    extra_inputs = find_extra_inputs_without_bfactor(input_paths)
    tasks.extend((path, name, no_contact_note) for path, name in extra_inputs)

    for d in (OUTPUT_DIR, PQR_DIR, DX_DIR, LOG_DIR, ORIGINAL_DIR, INTERMEDIATE_DIR):
        os.makedirs(d, exist_ok=True)

    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(message)s")
    logging.info(
        f"Processing {len(tasks)} structure(s) ({len(input_paths)} with contact "
        f"B-factor + {len(extra_inputs)} without interface via {REPRESENTATIVES_CSV}) "
        f"with {N_WORKERS} worker(s) (ff={FORCE_FIELD}, pH={PH}, ionic={IONIC_STRENGTH_M} M)"
    )

    with multiprocessing.Pool(processes=N_WORKERS) as pool:
        results = pool.starmap(process_one, tasks)

    n_ok = sum(1 for r in results if r.success)
    n_fail = len(results) - n_ok
    n_warn = sum(1 for r in results if r.warnings)

    summary_path = os.path.join(OUTPUT_DIR, "summary.csv")
    with open(summary_path, "w") as fh:
        fh.write("name,success,failed_stage,n_warnings,note\n")
        for r in results:
            fh.write(f"{r.name},{r.success},{r.stage if not r.success else ''},{len(r.warnings)},{r.note}\n")

    print(f"\n{'=' * 60}")
    print(f"Done: {n_ok} succeeded, {n_fail} failed, {n_warn} with gap warning(s)")
    print(f"Summary: {summary_path}")
    print(f"Per-structure logs: {LOG_DIR}/<name>.log")
    if extra_inputs:
        print(f"\nGroups without a contact interface included via {REPRESENTATIVES_CSV}:")
        for _, name in extra_inputs:
            print(f"  - {name}")
    if n_fail:
        print("\nStructures that failed:")
        for r in results:
            if not r.success:
                print(f"  - {r.name} (stage: {r.stage}) -- see {LOG_DIR}/{r.name}.log")
    print(f"{'=' * 60}")


# =============================================================================
# run.py interface
# =============================================================================
def configure(input_glob=None, representatives_csv=None, chainA_dir=None, output_dir=None,
              n_workers=None):
    """Sets the CONFIG block (module globals). Pool workers inherit the values (fork)."""
    g = globals()
    if input_glob is not None:
        g["INPUT_GLOB"] = str(input_glob)
    if representatives_csv is not None:
        g["REPRESENTATIVES_CSV"] = str(representatives_csv)
    if chainA_dir is not None:
        g["CHAINA_REP_DIR"] = str(chainA_dir)
    if n_workers is not None:
        g["N_WORKERS"] = int(n_workers)
    if output_dir is not None:
        out = str(output_dir)
        g.update(OUTPUT_DIR=out, PQR_DIR=os.path.join(out, "pqr"), DX_DIR=os.path.join(out, "dx"),
                 LOG_DIR=os.path.join(out, "logs"), ORIGINAL_DIR=os.path.join(out, "original_bfactor"),
                 INTERMEDIATE_DIR=os.path.join(out, "pdb2pqr_intermediates"))


def add_arguments(p):
    from analysis.common import paths
    gene = paths.RESULTS / "contact_bfactor" / "gene"
    p.add_argument("--input-glob", default=str(gene / "bfactor_representatives" / "*_bfactor.pdb"),
                   help="*_bfactor.pdb files written by `contact-bfactor --grouping gene`")
    p.add_argument("--representatives-csv", default=paths.REPRESENTATIVES_CSV,
                   help="representative structure per analysis_group (TM-score selection)")
    p.add_argument("--chainA-dir", default=paths.CACHE / "chainA_representatives",
                   help="plain chain A of each representative (written by the same contact-bfactor run)")
    p.add_argument("--out", default=None, help="output folder (default: results/<analysis>/)")
    p.add_argument("--workers", type=int, default=N_WORKERS,
                   help="each apbs process uses ~1-2 GB of RAM")


def cli(args):
    from analysis.common import paths
    # pdb2pqr30/apbs live in the bin/ of the python environment
    os.environ["PATH"] = os.path.dirname(sys.executable) + os.pathsep + os.environ.get("PATH", "")
    configure(args.input_glob, args.representatives_csv, args.chainA_dir,
              args.out or paths.results("electrostatics"), args.workers)
    main()


if __name__ == "__main__":
    main()
