"""Interface metrics with PyRosetta (FastRelax + InterfaceAnalyzer) per sub-interface of each complex.

Each level runs the next one as a subprocess, to isolate Rosetta segfaults:
interface_analysis.py -> process_one_pdb.py -> {relax_one_pdb,process_one_interface}.py

  run    runs the orchestrator. One shard (everything) by default; on a cluster use --shards N
         --shard-id i (or SLURM_ARRAY_TASK_ID). --pdb-ids a,b,c restricts it to a subset.
  merge  joins interface_analysis_shard*.csv -> interface_analysis.csv (input of `run.py curation`)

Inputs:  results/chain_inventory/interface_groups.csv (from `run.py chain-inventory`),
         data/annotations/{binders_annotations_filtered,step9_annotations}.csv,
         data/structures/mhc_binder/
Output:  results/rosetta/; relaxed structures in cache/relaxed_structures/

FastRelax uses a random seed, so the values vary slightly between runs. The relaxed
structures are cached by pdb_id alone: a structure relaxed with one --relax-repeats is
reused as it is by a later run with another. To relax again, remove the file from
cache/relaxed_structures/ or point MHC_ANALYSIS_CACHE somewhere else."""
import glob
import os
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent


def add_arguments(p):
    p.add_argument("step", nargs="?", default="run", choices=["run", "merge"])
    p.add_argument("--shards", type=int, default=1,
                   help="number of shards the structures are split into (one process each)")
    p.add_argument("--shard-id", type=int, default=None, help="default: SLURM_ARRAY_TASK_ID or 0")
    p.add_argument("--pdb-ids", default=None, help="comma-separated subset")
    p.add_argument("--relax-repeats", type=int, default=None, help="default: 5")
    p.add_argument("--out", default=None, help="output folder (default: results/<analysis>/)")


def main(args):
    from analysis.common import paths
    out = Path(args.out) if args.out else paths.results("rosetta")
    if args.step == "merge":
        import pandas as pd
        shards = sorted(glob.glob(str(out / "interface_analysis_shard*.csv")),
                        key=lambda f: int(Path(f).stem.rsplit("shard", 1)[1]))
        if not shards:
            raise SystemExit(f"no interface_analysis_shard*.csv in {out}")
        df = pd.concat([pd.read_csv(f) for f in shards], ignore_index=True)
        df.to_csv(out / "interface_analysis.csv", index=False)
        print(f"{len(shards)} shard(s), {len(df)} rows -> {out / 'interface_analysis.csv'}")
        return
    env = dict(os.environ, NUM_SHARDS=str(args.shards), MHC_ROSETTA_OUT=str(out))
    if args.shard_id is not None:
        env["SLURM_ARRAY_TASK_ID"] = str(args.shard_id)
    if args.pdb_ids:
        env["MHC_ROSETTA_PDB_IDS"] = args.pdb_ids
    if args.relax_repeats is not None:
        env["MHC_ROSETTA_RELAX_REPEATS"] = str(args.relax_repeats)
    return subprocess.run([sys.executable, str(HERE / "interface_analysis.py")], env=env).returncode
