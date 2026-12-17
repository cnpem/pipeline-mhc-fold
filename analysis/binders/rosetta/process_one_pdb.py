#!/usr/bin/env python3
"""process_one_pdb.py

Mid-level orchestrator: does NOT import pyrosetta. Builds the (up to 3)
sub-interfaces of a pdb_id and runs process_one_interface.py as a SEPARATE
subprocess for EACH of them, so that a Rosetta segfault only loses that
sub-interface.

Usage: python process_one_pdb.py <pdb_id> <checkpoint.csv> <hotspot_checkpoint.csv> <skipped.csv>"""
import os
import sys
import json
import tempfile
import subprocess
import signal
import pandas as pd

# Standalone subprocess, configured through environment variables:
# MHC_ROSETTA_OUT sets the output folder.
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))))   # repository root
from analysis.common import paths  # noqa: E402
_OUT = os.environ.get("MHC_ROSETTA_OUT") or str(paths.RESULTS / "rosetta")
INTERFACE_GROUPS_CSV = (os.environ.get("MHC_ROSETTA_INTERFACE_GROUPS")
                        or paths.RESULTS / "chain_inventory" / "interface_groups.csv")
BINDERS_CSV   = paths.BINDERS_ANNOT_CSV
MHC_CSV       = paths.STEP9_CSV

BINDER_CLASS_COL_CANDIDATES   = ["mapped_class_clean", "mapped_class", "classification"]
MHC_CLASS_COL_CANDIDATES      = ["mapped_class", "mhc_class"]
MHC_SUPERCLASS_COL_CANDIDATES = ["mapped_superclass", "mhc_superclass"]

COMPLEXES_DIR = str(paths.MHC_BINDER_DIR)
PDB_FILENAME_TEMPLATE = "{pdb_id}_mhc_complex.pdb"

NCAA_BLACKLIST = {"ABA"}
SAFE_SUBTYPES  = {"mhc", "binder", "peptide"}
ALASCAN_INTERFACE_TYPES = {"mhc_only", "ligand_only"}

# --- Relaxation (FastRelax) ----------------------------------------------------
# Runs ONCE per pdb_id, on the whole structure (all chains), BEFORE the split into
# sub-interfaces, so that all of them (full/mhc_only/ligand_only) are computed from
# the SAME relaxed conformation.
RELAX_REPEATS = int(os.environ.get("MHC_ROSETTA_RELAX_REPEATS", 5))
RELAX_CACHE_DIR = str(paths.CACHE / "relaxed_structures")  # persistent: not relaxed again when the job is resumed
os.makedirs(RELAX_CACHE_DIR, exist_ok=True)

INTERFACE_WORKER = os.path.join(os.path.dirname(os.path.abspath(__file__)), "process_one_interface.py")
RELAX_WORKER      = os.path.join(os.path.dirname(os.path.abspath(__file__)), "relax_one_pdb.py")


def log(msg):
    print(msg, flush=True)


def clean_pdb(fpath):
    with open(fpath) as f:
        lines = f.readlines()
    cleaned = [
        l for l in lines
        if not (l.startswith("HETATM") and l[17:20].strip() in NCAA_BLACKLIST)
    ]
    if len(cleaned) == len(lines):
        return fpath, False
    tmp = tempfile.NamedTemporaryFile(suffix=".pdb", delete=False, mode="w")
    tmp.writelines(cleaned)
    tmp.close()
    return tmp.name, True


def filter_and_reorder_pdb(fpath, side1_chains, side2_chains):
    """    Writes a temporary PDB with ONLY the chains of side1_chains + side2_chains,
    in contiguous blocks (all of side1, then all of side2), with a TER after
    each chain.

    Grouping non-contiguous chains (e.g. "AE_BC", with a two-chain binder such
    as TCR alpha+beta) makes Rosetta rebuild the fold tree and may segfault.
    Contiguous blocks align the default sequential fold tree with the requested
    grouping.
    """
    with open(fpath) as f:
        lines = f.readlines()

    def chain_of(line):
        return line[21] if len(line) > 21 else None

    ordered_chains = list(side1_chains) + list(side2_chains)
    out_lines = []
    serial = 1
    for chain in ordered_chains:
        chain_lines = [
            l for l in lines
            if l.startswith(("ATOM", "HETATM")) and chain_of(l) == chain
        ]
        if not chain_lines:
            continue
        out_lines.extend(chain_lines)
        last = chain_lines[-1]
        resname = last[17:20]
        resseq  = last[22:26]
        icode   = last[26] if len(last) > 26 else " "
        # TER with filled fields (resName/chain/resSeq of the last atom), more portable
        # between parsers than a bare "TER"
        out_lines.append(f"TER   {serial:>5}      {resname} {chain}{resseq}{icode}\n")
        serial += 1
    out_lines.append("END\n")

    tmp = tempfile.NamedTemporaryFile(suffix=".pdb", delete=False, mode="w")
    tmp.writelines(out_lines)
    tmp.close()
    return tmp.name


def pick_column(df, candidates, df_name):
    for col in candidates:
        if col in df.columns:
            return col
    log(f"  WARNING: none of the columns {candidates} found in {df_name}. "
        f"Available columns: {list(df.columns)}. Field set to None.")
    return None


def get_chain_groups_and_subtypes(interface_groups, pdb_id):
    rows = interface_groups[interface_groups["pdb_id"] == pdb_id]
    mhc_chains    = rows[rows["type"] == "mhc"]["Chain"].tolist()
    binder_chains = rows[rows["type"] == "binder"]["Chain"].tolist()
    ligand_chains = rows[rows["type"] == "ligand"]["Chain"].tolist()
    subtype_by_chain = dict(zip(rows["Chain"], rows.get("subtype", rows["type"])))
    return mhc_chains, binder_chains, ligand_chains, subtype_by_chain


def build_sub_interfaces(mhc_chains, binder_chains, ligand_chains, subtype_by_chain):
    sub_interfaces = []
    if not binder_chains:
        return sub_interfaces

    def is_safe(chains):
        return all(subtype_by_chain.get(c, "unknown") in SAFE_SUBTYPES for c in chains)

    if mhc_chains or ligand_chains:
        full_side = mhc_chains + ligand_chains
        sub_interfaces.append(("full", "".join(full_side) + "_" + "".join(binder_chains), full_side, binder_chains, True))

    return sub_interfaces


def relax_full_structure(pdb_id, clean_path, relax_crashed_path):
    """    Runs FastRelax on the whole structure (isolated subprocess), with a
    persistent cache in RELAX_CACHE_DIR.

    Returns (path_to_use, was_relaxed):
      - relax succeeded: (relaxed PDB path, True)
      - relax crashed:   (clean_path, False), recorded in relax_crashed_path
    """
    relaxed_path = os.path.join(RELAX_CACHE_DIR, f"{pdb_id}_relaxed.pdb")

    if os.path.exists(relaxed_path):
        log(f"  [{pdb_id}] relaxed structure found in the cache -- reusing")
        return relaxed_path, True

    log(f"  [{pdb_id}] starting relax (FastRelax, {RELAX_REPEATS} repeats)...")
    result = subprocess.run([sys.executable, RELAX_WORKER, clean_path, relaxed_path, str(RELAX_REPEATS)])

    if result.returncode == 0 and os.path.exists(relaxed_path):
        log(f"  [{pdb_id}] relax OK")
        return relaxed_path, True

    if result.returncode < 0:
        try:
            sig_name = signal.Signals(-result.returncode).name
        except ValueError:
            sig_name = f"signal {-result.returncode}"
        reason = f"process killed by {sig_name}"
    else:
        reason = f"subprocess exited with code {result.returncode}"

    log(f"  [{pdb_id}] RELAX FAILED ({reason}) -- using the NON-relaxed structure")
    pd.DataFrame([(pdb_id, reason)], columns=["pdb_id", "reason"]).to_csv(
        relax_crashed_path, mode="a", header=not os.path.exists(relax_crashed_path), index=False)
    return clean_path, False


def main():
    pdb_id, checkpoint_path, hotspot_checkpoint_path, skipped_path = sys.argv[1:5]
    crashed_interfaces_path = checkpoint_path.replace("interface_analysis_shard", "crashed_interfaces_shard")

    def write_skip(reason):
        log(f"  SKIPPING {pdb_id}: {reason}")
        pd.DataFrame([(pdb_id, reason)], columns=["pdb_id", "reason"]).to_csv(
            skipped_path, mode="a", header=not os.path.exists(skipped_path), index=False)

    def write_crash(interface_type, sig_name):
        log(f"  CRASH on {pdb_id}/{interface_type}: process killed by {sig_name}")
        pd.DataFrame([(pdb_id, interface_type, sig_name)], columns=["pdb_id", "interface_type", "signal"]).to_csv(
            crashed_interfaces_path, mode="a", header=not os.path.exists(crashed_interfaces_path), index=False)

    interface_groups = pd.read_csv(INTERFACE_GROUPS_CSV)
    binders   = pd.read_csv(BINDERS_CSV)
    mhc_annot = pd.read_csv(MHC_CSV)
    interface_groups["pdb_id"] = interface_groups["pdb_id"].str.lower()
    binders["pdb_id"]          = binders["pdb_id"].str.lower()
    mhc_annot["pdb_id"]        = mhc_annot["pdb_id"].str.lower()

    binder_class_col   = pick_column(binders, BINDER_CLASS_COL_CANDIDATES, BINDERS_CSV)
    mhc_class_col      = pick_column(mhc_annot, MHC_CLASS_COL_CANDIDATES, MHC_CSV)
    mhc_superclass_col = pick_column(mhc_annot, MHC_SUPERCLASS_COL_CANDIDATES, MHC_CSV)

    fpath = os.path.join(COMPLEXES_DIR, PDB_FILENAME_TEMPLATE.format(pdb_id=pdb_id))
    if not os.path.exists(fpath):
        write_skip("file not found")
        return 0

    mhc_chains, binder_chains, ligand_chains, subtype_by_chain = \
        get_chain_groups_and_subtypes(interface_groups, pdb_id)
    sub_interfaces = build_sub_interfaces(mhc_chains, binder_chains, ligand_chains, subtype_by_chain)
    if not sub_interfaces:
        write_skip("no binder chain")
        return 0

    mhc_row     = mhc_annot[mhc_annot["pdb_id"] == pdb_id]
    binder_rows = binders[binders["pdb_id"] == pdb_id]
    common_meta = {
        "binder_class": ("|".join(binder_rows[binder_class_col].dropna().unique())
                          if binder_class_col else None),
        "mhc_class": (mhc_row[mhc_class_col].values[0]
                      if mhc_class_col and len(mhc_row) else None),
        "mhc_superclass": (mhc_row[mhc_superclass_col].values[0]
                            if mhc_superclass_col and len(mhc_row) else None),
    }
    # values[0] may be a numpy type, not JSON-serializable: force str/None
    for k, v in common_meta.items():
        if v is not None and not isinstance(v, str):
            common_meta[k] = str(v)

    # Already processed in this shard? (allows resuming per sub-interface)
    already_done = set()
    if os.path.exists(checkpoint_path):
        df_done = pd.read_csv(checkpoint_path)
        already_done = set(zip(df_done["pdb_id"].str.lower(), df_done["interface_type"]))
    already_crashed = set()
    if os.path.exists(crashed_interfaces_path):
        df_crash = pd.read_csv(crashed_interfaces_path)
        already_crashed = set(zip(df_crash["pdb_id"].str.lower(), df_crash["interface_type"]))

    tmp_path = None
    try:
        clean_path, is_tmp = clean_pdb(fpath)
        tmp_path = clean_path if is_tmp else None

        relax_crashed_path = checkpoint_path.replace("interface_analysis_shard", "relax_crashed_shard")
        relaxed_or_fallback_path, was_relaxed = relax_full_structure(pdb_id, clean_path, relax_crashed_path)

        for interface_type, interface_string, side1_chains, side2_chains, is_safe in sub_interfaces:
            key = (pdb_id, interface_type)
            if key in already_done or key in already_crashed:
                continue

            run_alascan = is_safe and interface_type in ALASCAN_INTERFACE_TYPES

            # Filter AND reorder the PDB so that it holds ONLY the chains of this
            # sub-interface, in contiguous blocks per side (see the function above).
            interface_pdb_path = filter_and_reorder_pdb(relaxed_or_fallback_path, side1_chains, side2_chains)

            args = {
                "pdb_id": pdb_id, "interface_type": interface_type,
                "interface_string": interface_string,
                "side1_chains": side1_chains, "side2_chains": side2_chains,
                "is_safe": is_safe, "run_alascan": False,
                "clean_path": interface_pdb_path,
                "checkpoint_path": checkpoint_path,
                "hotspot_checkpoint_path": hotspot_checkpoint_path,
                "common_meta": common_meta,
                "was_relaxed": was_relaxed,
            }
            args_file = tempfile.NamedTemporaryFile(suffix=".json", delete=False, mode="w")
            json.dump(args, args_file)
            args_file.close()

            log(f"  [{pdb_id}][{interface_type}] starting the isolated subprocess...")
            try:
                result = subprocess.run([sys.executable, INTERFACE_WORKER, args_file.name])
                if result.returncode == 0:
                    log(f"  [{pdb_id}][{interface_type}] OK")
                elif result.returncode < 0:
                    try:
                        sig_name = signal.Signals(-result.returncode).name
                    except ValueError:
                        sig_name = f"signal {-result.returncode}"
                    write_crash(interface_type, sig_name)
                else:
                    write_skip(f"{interface_type}: subprocess exited with code {result.returncode}")
            finally:
                if os.path.exists(args_file.name):
                    os.remove(args_file.name)
                if os.path.exists(interface_pdb_path):
                    os.remove(interface_pdb_path)

    finally:
        if tmp_path and os.path.exists(tmp_path):
            os.remove(tmp_path)

    return 0


if __name__ == "__main__":
    sys.exit(main())
