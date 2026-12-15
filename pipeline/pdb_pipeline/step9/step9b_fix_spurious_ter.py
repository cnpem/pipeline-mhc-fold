#!/usr/bin/env python3
"""
NEW: remove TER records spuriously inserted mid-chain by step8's external
loop-remodeling writer, for a fixed, manually-reviewed list of PDB IDs.

A TER between two atoms of the SAME chain is only removed when the
backbone C(prev)-N(next) distance is a real peptide bond (~1.33 A,
threshold < 2.0 A). TER records marking a real structural gap (missing
loop density, larger distance) or a genuine chain-end/chain-boundary are
always kept untouched. No atom, coordinate, or residue numbering is
changed - only the spurious TER lines are dropped.

Scope: only the 4 structures manually reviewed and confirmed as having
spurious TER on a binder chain (see memory note
step8_ter_fragmentation_binder_cgu.md): 9TJX, 6ZKX, 3VWJ, 3VWK.
1KCG was reviewed too but excluded here (unrelated CYS->CGL identity
change introduced by step8, flagged separately, not a TER-only issue).
"""

import math
import os
from pathlib import Path

# NEW: PIPELINE_DIR configurable via env var, with a fallback relative to the script (portable across machines).
PIPELINE_DIR = Path(os.environ.get("PIPELINE_DIR", str(Path(__file__).resolve().parent.parent)))
SRC_DIR = PIPELINE_DIR / "step9" / "pdb" / "5_mhc_complex"
OUT_DIR = PIPELINE_DIR / "step9" / "pdb" / "5_mhc_complex_ter_fixed"
OUT_DIR.mkdir(parents=True, exist_ok=True)

PDB_IDS = ["9tjx", "6zkx", "3vwj", "3vwk"]
BOND_DIST_THRESHOLD = 2.0  # Angstrom; real peptide bond C-N is ~1.33 A


def get_coord(line):
    return (float(line[30:38]), float(line[38:46]), float(line[46:54]))


def dist(a, b):
    return math.sqrt(sum((a[i] - b[i]) ** 2 for i in range(3)))


def find_spurious_ter_indices(lines):
    spurious = []
    log_rows = []
    for i, line in enumerate(lines):
        if not line.startswith("TER"):
            continue

        # previous residue's C atom (scan back within the same residue)
        prev_resid, prev_c = None, None
        k = i - 1
        while k >= 0 and lines[k].startswith(("ATOM", "HETATM")):
            resid_here = lines[k][17:26]
            if prev_resid is None:
                prev_resid = resid_here
            if resid_here != prev_resid:
                break
            if lines[k][12:16].strip() == "C":
                prev_c = lines[k]
            k -= 1

        # next residue's N atom
        next_resid, next_n = None, None
        m = i + 1
        while m < len(lines) and lines[m].startswith(("ATOM", "HETATM")):
            resid_here = lines[m][17:26]
            if next_resid is None:
                next_resid = resid_here
            if resid_here != next_resid:
                break
            if lines[m][12:16].strip() == "N":
                next_n = lines[m]
            m += 1

        if prev_c is None or next_n is None:
            continue
        if prev_c[21] != next_n[21]:
            continue  # real chain boundary

        d = dist(get_coord(prev_c), get_coord(next_n))
        is_spurious = d < BOND_DIST_THRESHOLD
        log_rows.append({
            "chain": prev_c[21],
            "prev_res": prev_resid.strip(),
            "next_res": next_resid.strip(),
            "dist": round(d, 2),
            "removed": is_spurious,
        })
        if is_spurious:
            spurious.append(i)

    return spurious, log_rows


def main():
    all_log_rows = []
    for pdb_id in PDB_IDS:
        src_path = SRC_DIR / f"{pdb_id}_mhc_complex.pdb"
        lines = src_path.read_text().splitlines(keepends=True)

        spurious_idx, log_rows = find_spurious_ter_indices(lines)
        for row in log_rows:
            row_out = {"pdb_id": pdb_id.upper(), **row}
            all_log_rows.append(row_out)

        fixed_lines = [ln for i, ln in enumerate(lines) if i not in set(spurious_idx)]

        out_path = OUT_DIR / f"{pdb_id}_mhc_complex.pdb"
        out_path.write_text("".join(fixed_lines))

        print(f"[{pdb_id.upper()}] TER removidos: {len(spurious_idx)} -> {out_path}")

    import csv
    log_path = OUT_DIR / "ter_fix_log.csv"
    with open(log_path, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=["pdb_id", "chain", "prev_res", "next_res", "dist", "removed"])
        writer.writeheader()
        writer.writerows(all_log_rows)
    print(f"\nLog completo: {log_path}")


if __name__ == "__main__":
    main()
