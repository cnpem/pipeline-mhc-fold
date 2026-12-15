#!/usr/bin/env python3
"""
Append whitelist/excluded columns to unique_residues_filtered.csv.

Input:
- check_residues/unique_residues_filtered.csv
- check_residues/current_excluded_resnames.csv

Merge key:
- resname

Output:
- check_residues/current_excluded_resnames_frequency.csv
"""

from pathlib import Path

import pandas as pd


# =========================
# Configuration
# =========================

PIPELINE_DIR = Path(__file__).resolve().parents[3]

CHECK_RESIDUES_DIR = PIPELINE_DIR / "check_residues" / "unique_residues"

UNIQUE_RESIDUES_FILTERED_CSV = CHECK_RESIDUES_DIR / "unique_residues_filtered.csv"
CURRENT_EXCLUDED_RESNAMES_CSV = CHECK_RESIDUES_DIR / "current_excluded_resnames.csv"

OUTPUT_CSV = CHECK_RESIDUES_DIR / "current_excluded_resnames_frequency.csv"


# =========================
# Helpers
# =========================

def log(message: str) -> None:
    print(message, flush=True)


def normalize_resname(value) -> str:
    return str(value).strip().upper()


def validate_inputs() -> None:
    if not UNIQUE_RESIDUES_FILTERED_CSV.is_file():
        raise SystemExit(
            f"ERROR: UNIQUE_RESIDUES_FILTERED_CSV not found: {UNIQUE_RESIDUES_FILTERED_CSV}"
        )

    if not CURRENT_EXCLUDED_RESNAMES_CSV.is_file():
        raise SystemExit(
            f"ERROR: CURRENT_EXCLUDED_RESNAMES_CSV not found: {CURRENT_EXCLUDED_RESNAMES_CSV}"
        )


# =========================
# Main
# =========================

def main() -> None:
    validate_inputs()

    unique_df = pd.read_csv(UNIQUE_RESIDUES_FILTERED_CSV)
    excluded_df = pd.read_csv(CURRENT_EXCLUDED_RESNAMES_CSV)

    if "resname" not in unique_df.columns:
        raise SystemExit("ERROR: unique_residues_filtered.csv must contain column 'resname'")

    required_excluded = {"resname", "whitelist", "excluded"}
    missing_excluded = required_excluded - set(excluded_df.columns)
    if missing_excluded:
        raise SystemExit(
            f"ERROR: current_excluded_resnames.csv missing columns: {sorted(missing_excluded)}"
        )

    unique_df = unique_df.copy()
    excluded_df = excluded_df.copy()

    unique_df["_resname_norm"] = unique_df["resname"].apply(normalize_resname)
    excluded_df["_resname_norm"] = excluded_df["resname"].apply(normalize_resname)

    # Keep one whitelist/excluded annotation per residue.
    # If duplicated, keep the first occurrence from current_excluded_resnames.csv.
    annotation_df = (
        excluded_df[["_resname_norm", "whitelist", "excluded"]]
        .drop_duplicates(subset=["_resname_norm"], keep="first")
    )

    merged_df = unique_df.merge(
        annotation_df,
        on="_resname_norm",
        how="left",
    )

    merged_df = merged_df.drop(columns=["_resname_norm"])

    # Make sure whitelist/excluded are final columns.
    base_columns = [
        col for col in merged_df.columns
        if col not in {"whitelist", "excluded"}
    ]
    merged_df = merged_df[base_columns + ["whitelist", "excluded"]]

    merged_df.to_csv(OUTPUT_CSV, index=False)

    matched = merged_df["whitelist"].notna().sum() + merged_df["excluded"].notna().sum()
    matched_resnames = merged_df[
        merged_df["whitelist"].notna() | merged_df["excluded"].notna()
    ]["resname"].nunique()

    log(f"[INPUT] unique_residues_filtered_rows={len(unique_df)}")
    log(f"[INPUT] current_excluded_rows={len(excluded_df)}")
    log(f"[MERGED] resnames_with_whitelist_or_excluded={matched_resnames}")
    log(f"[CSV] {OUTPUT_CSV}")


if __name__ == "__main__":
    main()
