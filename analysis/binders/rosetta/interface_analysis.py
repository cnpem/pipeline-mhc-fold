#!/usr/bin/env python3
"""interface_analysis.py

Orchestrator: does NOT import pyrosetta. Builds the pdb_id list of this shard
and runs process_one_pdb.py as a separate subprocess for EACH pdb_id, so that a
C++-level crash (Rosetta segfault) only loses that pdb_id."""
import os
import sys
import subprocess
from pathlib import Path

import pandas as pd

# Standalone subprocess, configured through environment variables:
# MHC_ROSETTA_OUT sets the output folder.
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))))   # repository root
from analysis.common import paths  # noqa: E402
_OUT = os.environ.get("MHC_ROSETTA_OUT") or str(paths.RESULTS / "rosetta")
INTERFACE_GROUPS_CSV = (os.environ.get("MHC_ROSETTA_INTERFACE_GROUPS")
                        or paths.RESULTS / "chain_inventory" / "interface_groups.csv")
BINDERS_CSV   = paths.BINDERS_ANNOT_CSV

OUTPUT_DIR = _OUT

WORKER_SCRIPT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "process_one_pdb.py")

# --- SLURM array job -----------------------------------------------------------
NUM_SHARDS = int(os.environ.get("NUM_SHARDS", 50))  # run.py passes NUM_SHARDS=1 by default
SHARD_ID   = int(os.environ.get("SLURM_ARRAY_TASK_ID", 0))
# ==============================================================================

CHECKPOINT         = f"{OUTPUT_DIR}/interface_analysis_shard{SHARD_ID}.csv"
HOTSPOT_CHECKPOINT = f"{OUTPUT_DIR}/interface_hotspots_shard{SHARD_ID}.csv"
SKIPPED_CSV        = f"{OUTPUT_DIR}/skipped_shard{SHARD_ID}.csv"
CRASHED_CSV        = f"{OUTPUT_DIR}/crashed_shard{SHARD_ID}.csv"

def main():
    os.makedirs(OUTPUT_DIR, exist_ok=True)
    if not Path(INTERFACE_GROUPS_CSV).exists():
        raise SystemExit(f"{INTERFACE_GROUPS_CSV} not found: run `python analysis/run.py chain-inventory` first\n"
                         "(or point MHC_ROSETTA_INTERFACE_GROUPS at an existing table).")
    interface_groups = pd.read_csv(INTERFACE_GROUPS_CSV)
    binders          = pd.read_csv(BINDERS_CSV)
    interface_groups["pdb_id"] = interface_groups["pdb_id"].str.lower()
    binders["pdb_id"]          = binders["pdb_id"].str.lower()

    valid_pdbs       = set(binders["pdb_id"])
    pdbs_with_binder = interface_groups[interface_groups["type"] == "binder"]["pdb_id"].unique()
    pdbs_to_run_all  = sorted(p for p in pdbs_with_binder if p in valid_pdbs and p not in {"7pdw"})
    pdbs_to_run      = [p for idx, p in enumerate(pdbs_to_run_all) if idx % NUM_SHARDS == SHARD_ID]
    if os.environ.get("MHC_ROSETTA_PDB_IDS"):   # explicit subset (comma-separated)
        _only = {x.strip().lower() for x in os.environ["MHC_ROSETTA_PDB_IDS"].split(",")}
        pdbs_to_run = [p for p in pdbs_to_run if p in _only]

    print(f"Shard {SHARD_ID}/{NUM_SHARDS}: {len(pdbs_to_run)} of {len(pdbs_to_run_all)} complexes", flush=True)

    # Resume: pdb_ids with rows in the checkpoint of this shard
    done_ids = set()
    if os.path.exists(CHECKPOINT):
        done_ids = set(pd.read_csv(CHECKPOINT)["pdb_id"].str.lower())
        print(f"Resuming -- {len(done_ids)} already processed in this shard", flush=True)
    # pdb_ids that crashed in an earlier attempt are skipped too (avoids an endless
    # segfault loop)
    crashed_ids = set()
    if os.path.exists(CRASHED_CSV):
        crashed_ids = set(pd.read_csv(CRASHED_CSV)["pdb_id"].str.lower())
        print(f"{len(crashed_ids)} pdb_ids marked as crashed in an earlier attempt -- skipping", flush=True)

    n_ok, n_crashed, n_error = 0, 0, 0

    for i, pdb_id in enumerate(pdbs_to_run):
        if pdb_id in done_ids or pdb_id in crashed_ids:
            continue

        print(f"[{i+1}/{len(pdbs_to_run)}] {pdb_id}", flush=True)

        result = subprocess.run(
            [sys.executable, WORKER_SCRIPT, pdb_id, CHECKPOINT, HOTSPOT_CHECKPOINT, SKIPPED_CSV],
        )

        if result.returncode == 0:
            n_ok += 1
        elif result.returncode < 0:
            # Process killed by a signal (e.g. -11 = SIGSEGV): there is no traceback.
            # Record it and move on.
            import signal
            try:
                sig_name = signal.Signals(-result.returncode).name
            except ValueError:
                sig_name = f"signal {-result.returncode}"
            print(f"  CRASH on {pdb_id}: process killed by {sig_name} (probably a Rosetta segfault)", flush=True)
            pd.DataFrame([(pdb_id, sig_name)], columns=["pdb_id", "signal"]).to_csv(
                CRASHED_CSV, mode="a", header=not os.path.exists(CRASHED_CSV), index=False
            )
            n_crashed += 1
        else:
            print(f"  {pdb_id} exited with code {result.returncode} (Python exception, see {SKIPPED_CSV})", flush=True)
            n_error += 1

    print(f"\nDone (shard {SHARD_ID}): {n_ok} ok, {n_crashed} crashed, {n_error} with a Python error", flush=True)

    if os.path.exists(CHECKPOINT):
        try:
            df = pd.read_csv(CHECKPOINT)
            print(df.groupby(["interface_type", "binder_class"])[
                ["dG_total", "dSASA_total", "sc_value", "packstat", "contact_molecular_surface"]
            ].mean().round(2))
        except Exception as e:
            print(f"WARNING: could not build the final summary ({e}) -- "
                  f"the data are saved in {CHECKPOINT}.", flush=True)


    if os.path.exists(CRASHED_CSV):
        print(f"\nWARNING: pdb_ids that crashed (see {CRASHED_CSV}) need a manual check.", flush=True)



if __name__ == "__main__":
    main()
