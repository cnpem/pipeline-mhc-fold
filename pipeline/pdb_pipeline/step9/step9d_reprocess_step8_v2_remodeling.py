#!/usr/bin/env python3
"""
NEW: surgically reprocesses the structures affected by the SECOND round of
step8 remodeling (2026-09-18, `compressed_files/MHCs-set1.tar.gz` +
`MHCs-set2.tar.gz`, internal folder `backmapping_noH_OK_TERfixed/`), which
replaced 25 of the 85 old files in `step8/pdb/1_mhc_remodeled/` with
new versions (plus 1 new structure, 8EC5, that had never been remodeled
before) -- the other 60 remodeled files are byte-identical to the old ones,
they do not need reprocessing.

Confirmed before running:
  - All the spurious TERs in the middle of a chain (24 cases previously
    flagged) are gone in the new files -- every TER now falls on a
    real boundary between chains.
  - 7Q15 now has chain C (binder) that was missing in the previous
    step8 round -- matches step7_binders.csv (chain C, resseq 209).
  - 7OKV, 9OHZ and 9OHX did NOT change in this round (files identical to
    the old ones) -- they keep the problems already documented/resolved
    another way (overrides in modified_pdbs/ for the first two; 9OHX
    deliberately remains unfixed, explicit user instruction from
    2026-09-10 to not touch the EKG).

IDs processed here (24): the 24 old TER-fragmented ones + 7Q15, MINUS
9C96 (which was physically removed from the dataset on 2026-09-04 for an
unrelated reason -- binder with many gaps -- and should not be reintroduced
just because step8 provided a new remodeled file for it).

8EC5 (the other "new" structure in this remodeling round) was EXCLUDED
from here -- it does not exist ANYWHERE else in the pipeline (step2/step7/step9),
i.e. it was never part of the v6 dataset. It is not possible to just
"reprocess step9" for it; it would need to go through the entire pipeline
(step1+) or be investigated first as to why the person who remodeled it
included it. Pending user decision, not handled here.

None of these 25 has an entry in modified_pdbs/ (priority 1 in
resolve_pdb_path) -- confirmed before running -- so process_one() will
pick up the new file from step8/pdb/1_mhc_remodeled/ automatically
(priority 2).

Backups of the overwritten output files in .backup_step8_v2_remodeling/.
"""

import os
import shutil
from pathlib import Path

import pandas as pd

# NEW: FILTER_DIR configurable via env var, with a fallback relative to the script (portable across machines).
FILTER_DIR = Path(os.environ.get("PIPELINE_DIR", str(Path(__file__).resolve().parent.parent)))

PDB_IDS = [
    "13BR", "1KCG", "3VWJ", "3VWK", "4EN3", "4L4V", "4PJE", "4PJH", "4PJI",
    "4PJX", "4V3E", "5WHK", "6ZKX", "7Q15", "7RYM", "7ZT9", "8C44",
    "8SGM", "9K2R", "9K2S", "9L4I", "9RU5", "9TJX", "9WBD",
]

MODIFIED_PDB_DIR = FILTER_DIR / "step9" / "pdb" / "modified_pdbs"


def load_module(name: str, path: Path):
    import importlib.util
    spec = importlib.util.spec_from_file_location(name, str(path))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def backup(path: Path) -> None:
    if not path.is_file():
        return
    backup_dir = path.parent / ".backup_step8_v2_remodeling"
    backup_dir.mkdir(exist_ok=True)
    dest = backup_dir / path.name
    if not dest.is_file():
        shutil.copy2(path, dest)
        print(f"[BACKUP] {path} -> {dest}")


def main():
    step9 = load_module(
        "step9_separate_mhc_complexes",
        FILTER_DIR / "step9" / "step9_separate_mhc_complexes.py",
    )

    # Safety check: none of these 25 should have a modified_pdbs override
    # (that would silently take priority over the new step8 file).
    for pdb_id in PDB_IDS:
        prefix = pdb_id.lower()
        clashes = sorted(
            p for p in MODIFIED_PDB_DIR.glob("*.pdb")
            if p.stem.lower().startswith(prefix)
        )
        assert not clashes, (
            f"{pdb_id}: found modified_pdbs override {clashes} -- "
            f"would shadow the new step8 file, aborting"
        )

    binders = step9.load_chain_map(step9.BINDERS_CSV, "binders")
    ligands = step9.load_chain_map(step9.LIGANDS_CSV, "ligands")

    # Backup any existing output files for these IDs before overwriting.
    for out_dir in [
        step9.OUTPUT_MHC_COMPLEX,
        step9.OUTPUT_MHC_BINDER,
        step9.OUTPUT_MHC_ONLY,
        step9.OUTPUT_MHC_ALL,
        step9.OUTPUT_MHC_LIGANDS,
        step9.OUTPUT_BINDERS,
    ]:
        for pdb_id in PDB_IDS:
            for f in out_dir.glob(f"{pdb_id.lower()}*"):
                backup(f)

    all_rows = []
    processed = []
    skipped = []
    for pdb_id in PDB_IDS:
        step7_pdb_path = (
            FILTER_DIR / "step7" / "pdb" / "1_filtered_structures"
            / f"{pdb_id.lower()}_mhc_complex.pdb"
        )
        if not step7_pdb_path.is_file():
            print(f"[SKIP] {pdb_id}: no step7 source at {step7_pdb_path}")
            skipped.append(pdb_id)
            continue
        rows = step9.process_one(pdb_path=step7_pdb_path, binders=binders, ligands=ligands)
        if rows is None:
            print(f"[SKIP] {pdb_id}: process_one returned None")
            skipped.append(pdb_id)
            continue
        all_rows.extend(rows)
        processed.append(pdb_id)
        print(f"[OK] {pdb_id}: {len(rows)} flagged residue rows")

    # Merge into step9_residues.csv: drop old rows for processed IDs, add new ones.
    backup(step9.RESIDUES_CSV)
    cols = ["pdb_id", "resname", "resid", "type", "nonstandard", "in_ptm_dict"]
    old_df = pd.read_csv(step9.RESIDUES_CSV, keep_default_na=False, na_filter=False)
    affected_upper = set(processed)
    kept_df = old_df[~old_df["pdb_id"].astype(str).str.upper().isin(affected_upper)]
    new_df = pd.DataFrame(all_rows)[cols] if all_rows else pd.DataFrame(columns=cols)
    merged = (
        pd.concat([kept_df, new_df], ignore_index=True)
        .drop_duplicates()
        .sort_values(["pdb_id", "type", "resid", "resname"])
    )
    merged.to_csv(step9.RESIDUES_CSV, index=False)
    print(
        f"[PATCHED] step9_residues.csv: {len(old_df)} -> {len(merged)} rows "
        f"(removed {len(old_df) - len(kept_df)} old, added {len(new_df)} new)"
    )

    # Recopy to 6_mhc_binder for any of these that are binder=yes and already
    # have a complex file there (annotations/binder classification unchanged
    # by this reprocessing, only physical chain content changed).
    ann_df = pd.read_csv(step9.ANNOTATIONS_OUT_CSV)
    binder_yes = set(
        ann_df[ann_df["binder"].astype(str).str.lower() == "yes"]["pdb_id"]
        .astype(str).str.upper()
    )
    for pdb_id in processed:
        if pdb_id not in binder_yes:
            continue
        src = step9.OUTPUT_MHC_COMPLEX / f"{pdb_id.lower()}_mhc_complex.pdb"
        dst = step9.OUTPUT_MHC_BINDER / f"{pdb_id.lower()}_mhc_complex.pdb"
        if src.is_file():
            shutil.copy2(src, dst)
            print(f"[RECOPIED to 6_mhc_binder] {dst}")

    print(f"\n[DONE] Reprocessed {len(processed)}/{len(PDB_IDS)} PDBs.")
    if skipped:
        print(f"[WARNING] Skipped: {skipped}")


if __name__ == "__main__":
    main()
