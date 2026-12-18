#!/usr/bin/env python3
"""
run_tmalign_all_vs_all.py

Generates tmalign_result_db_mhc_only_afdb_reviewed_new.csv: all-vs-all
pairwise TMalign comparisons of every MHC-only structure (PDB
*_mhc_groove.pdb + AFDB *_mhc.pdb), the input the rest of this folder
(and analysis/apo_bound_comparison/find_best_match_with_ligand.py,
analysis/afdb_similarity/sc_vs_base_class.py) builds on. No script for
this step was found anywhere in the repo -- only the resulting CSV
survived; this reconstructs the generating step from scratch, following
the same TMalign invocation/parsing convention already used in
analysis/helices/get_mhc_helices_alignment_based.py.

For N structures this is N*(N-1)/2 TMalign calls (~836k for the current
dataset of ~1,293 structures) -- expensive. Writes incrementally and
supports --resume (skips pairs already present in --output, so an
interrupted run can continue) and --n-workers (process pool).

tm_score_avg is TMalign's own TM-score normalized by the average length
of the two structures (`-a T` flag), not a manual average of the
Chain_1/Chain_2-normalized scores -- those two differ slightly from the
true average-length-normalized value (verified: manually averaging the
Chain_1/Chain_2 TM-scores for 13br_mhc_groove.pdb x 1t20_mhc_groove.pdb
gives 0.83022, not the 0.82966 in the surviving reference CSV; `-a T`
reproduces 0.82966 exactly, matching the Methods' "average TM-score
(normalized by the mean length of each structure pair)" wording).

Usage:
    python3 run_tmalign_all_vs_all.py \\
        --pdb-dir      /path/step9/pdb/1_mhc_only \\
        --afdb-dir     /path/afdb_pipeline_local/final_data/1_mhc_only \\
        --tmalign-exec /home/rocio.maidana/programas/TMalign \\
        --output tmalign_result_db_mhc_only_afdb_reviewed_new.csv \\
        --resume --n-workers 4
"""
import argparse
import csv
import re
import subprocess
from itertools import combinations
from multiprocessing import Pool
from pathlib import Path

TMSCORE_AVG_RE = re.compile(r"TM-score=\s*([\d.]+)\s*\(if normalized by average length")
RMSD_RE = re.compile(r"RMSD=\s*([\d.]+)")

TMALIGN_EXEC = "/home/rocio.maidana/programas/TMalign"
TIMEOUT_S = 120


def list_structures(pdb_dir: Path, afdb_dir: Path):
    files = []
    if pdb_dir and pdb_dir.is_dir():
        files += sorted(pdb_dir.glob("*_mhc_groove.pdb"))
    if afdb_dir and afdb_dir.is_dir():
        files += sorted(afdb_dir.glob("*_mhc.pdb"))
    return files


def run_pair(args):
    tmalign_exec, path1, path2 = args
    file1, file2 = path1.name, path2.name
    try:
        result = subprocess.run(
            [tmalign_exec, str(path1), str(path2), "-a", "T"],
            capture_output=True, text=True, timeout=TIMEOUT_S,
        )
        stdout = result.stdout
        m_tm = TMSCORE_AVG_RE.search(stdout)
        m_rmsd = RMSD_RE.search(stdout)
        if not (m_tm and m_rmsd):
            return {"file1": file1, "file2": file2, "tm_score_avg": "", "rmsd": "", "status": "parse_failed"}
        return {"file1": file1, "file2": file2,
                "tm_score_avg": round(float(m_tm.group(1)), 5), "rmsd": round(float(m_rmsd.group(1)), 2),
                "status": "ok"}
    except subprocess.TimeoutExpired:
        return {"file1": file1, "file2": file2, "tm_score_avg": "", "rmsd": "", "status": "timeout"}
    except Exception as exc:
        return {"file1": file1, "file2": file2, "tm_score_avg": "", "rmsd": "", "status": f"error: {exc}"}


def load_done_pairs(output_path: Path):
    done = set()
    if not output_path.is_file():
        return done
    with open(output_path, newline="") as f:
        for row in csv.DictReader(f):
            done.add((row["file1"], row["file2"]))
    return done


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pdb-dir", type=Path, default=None,
                     help="step9/pdb/1_mhc_only (contains *_mhc_groove.pdb)")
    ap.add_argument("--afdb-dir", type=Path, default=None,
                     help="afdb_pipeline_local/final_data/1_mhc_only (contains *_mhc.pdb)")
    ap.add_argument("--tmalign-exec", default=TMALIGN_EXEC)
    ap.add_argument("--output", default="tmalign_result_db_mhc_only_afdb_reviewed_new.csv")
    ap.add_argument("--resume", action="store_true",
                     help="skip pairs already present in --output; append new ones")
    ap.add_argument("--n-workers", type=int, default=1)
    ap.add_argument("--flush-every", type=int, default=500)
    args = ap.parse_args()

    if not Path(args.tmalign_exec).is_file():
        raise SystemExit(f"ERROR: TMalign executable not found: {args.tmalign_exec}")

    structures = list_structures(args.pdb_dir, args.afdb_dir)
    if not structures:
        raise SystemExit("ERROR: no structures found (check --pdb-dir/--afdb-dir).")
    print(f"Structures: {len(structures)}")

    all_pairs = list(combinations(structures, 2))
    print(f"All-vs-all pairs: {len(all_pairs)}")

    output_path = Path(args.output)
    done_pairs = load_done_pairs(output_path) if args.resume else set()
    if done_pairs:
        print(f"Resuming: {len(done_pairs)} pairs already done, will be skipped.")

    pending = [(args.tmalign_exec, p1, p2) for p1, p2 in all_pairs
               if (p1.name, p2.name) not in done_pairs]
    print(f"Pending: {len(pending)}")

    write_header = not (args.resume and output_path.is_file())
    mode = "a" if (args.resume and output_path.is_file()) else "w"
    fieldnames = ["file1", "file2", "tm_score_avg", "rmsd", "status"]

    with open(output_path, mode, newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames)
        if write_header:
            w.writeheader()
        f.flush()

        n_done = 0
        pool = Pool(args.n_workers) if args.n_workers > 1 else None
        mapper = pool.imap_unordered if pool else map
        try:
            for row in mapper(run_pair, pending):
                w.writerow(row)
                n_done += 1
                if n_done % args.flush_every == 0:
                    f.flush()
                    print(f"[{n_done}/{len(pending)}] ... last: {row['file1']} x {row['file2']} -> {row['status']}")
        finally:
            if pool:
                pool.close()
                pool.join()

    print(f"\nDone. {n_done} new pairs written. Saved: {output_path}")


if __name__ == "__main__":
    main()
