#!/usr/bin/env python3
"""
fetch_afdb_plddt.py

AFDB counterpart of fetch_pdb_resolution.py: computes the mean predicted
Local Distance Difference Test (pLDDT) of each AFDB model, restricted to
the extracted MHC alpha1/alpha2 domain, joins with
gene_name/mapped_class/mapped_superclass, and saves a CSV ready for
violin_universal.py -- the AFDB-side counterpart used next to
pdb_resolution.csv for the resolution/pLDDT quality-distribution figure.

pLDDT is read directly from the B-factor column of each trimmed MHC-only
AFDB structure file (data/structures/mhc_only/{pdb_id}_mhc.pdb, AlphaFold's
standard convention of storing per-residue pLDDT as B-factor), one CA atom
per residue, not copied from any upstream annotation field -- an
annotation-level avg_pLDDT value, if present, reflects an earlier
processing stage and can differ by a few residues/decimals from the
final, fully trimmed structure used throughout the rest of the dataset.

Usage:
    python3 fetch_afdb_plddt.py \\
        --annotations /path/afdb_filter1_annotation.csv \\
        --structures-dir /path/afdb/mhc_only \\
        --output afdb_avg_plddt.csv
"""
import argparse
import csv
from pathlib import Path


def mhc_only_path(pdb_id: str, structures_dir: Path) -> Path:
    return structures_dir / f"{pdb_id.lower()}_mhc.pdb"


def mean_plddt(pdb_path: Path):
    """Mean B-factor (pLDDT) over CA atoms; returns (n_residues, avg_pLDDT)."""
    bvals = []
    with open(pdb_path) as fh:
        for line in fh:
            if line.startswith("ATOM") and line[12:16].strip() == "CA":
                bvals.append(float(line[60:66]))
    if not bvals:
        return 0, None
    return len(bvals), sum(bvals) / len(bvals)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--annotations", required=True,
                     help="afdb_filter1_annotation.csv (pdb_id, uniprot_id, gene_name, "
                          "mapped_class, mapped_superclass)")
    ap.add_argument("--structures-dir", required=True,
                     help="folder with {pdb_id (lowercase)}_mhc.pdb trimmed MHC-only AFDB structures")
    ap.add_argument("--output", default="afdb_avg_plddt.csv")
    args = ap.parse_args()

    structures_dir = Path(args.structures_dir)

    out_rows = []
    n_missing_structure = 0
    with open(args.annotations, newline="") as f:
        reader = csv.DictReader(f)
        for row in reader:
            pdb_id = row["pdb_id"]
            pdb_path = mhc_only_path(pdb_id, structures_dir)
            if not pdb_path.is_file():
                n_missing_structure += 1
                print(f"  WARNING: structure not found for {pdb_id}: {pdb_path}")
                continue
            n_residues, avg_pLDDT = mean_plddt(pdb_path)
            if avg_pLDDT is None:
                n_missing_structure += 1
                continue
            out_rows.append({
                "pdb_id": pdb_id,
                "uniprot_id": row.get("uniprot_id", ""),
                "gene_name": row.get("gene_name", ""),
                "mapped_class": row.get("mapped_class", ""),
                "mapped_superclass": row.get("mapped_superclass", ""),
                "n_residues": n_residues,
                "avg_pLDDT": round(avg_pLDDT, 2),
            })

    fieldnames = ["pdb_id", "uniprot_id", "gene_name", "mapped_class",
                  "mapped_superclass", "n_residues", "avg_pLDDT"]
    with open(args.output, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames)
        w.writeheader()
        w.writerows(out_rows)

    print(f"\nDone. {len(out_rows)} models with avg_pLDDT.")
    print(f"Missing structure file (skipped): {n_missing_structure}")
    print(f"Saved: {args.output}")


if __name__ == "__main__":
    main()
