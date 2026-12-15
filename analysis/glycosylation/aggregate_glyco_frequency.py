#!/usr/bin/env python3
"""
Aggregates the glycosylation sites already mapped to the numbering of the
representative of each gene (output of map_glyco_to_representatives.py) into
a frequency-per-position table, with the dominant sugar type at that site.

Classification of the "sugar type" per site (reason: the root of every
N-glycan is always NAG -- see glyco_trees.csv/scan_glycosylation_pre_cleaning.py
-- so coloring/grouping by the root resname never varies; what actually
varies is the composition of the full tree at that site):
  Fucosylated             -- tree contains FUC (core fucosylation)
  High-mannose/branched   -- contains MAN/BMA, no FUC
  NAG only (truncated)    -- only the root NAG was modeled (glycan truncated
                              in the electron density, or biologically
                              minimal)
  Other extension         -- other extensions (GLC/NDG) with no FUC/MAN/BMA

Frequency per (gene, position) -- exact formula:
    n_structures = number of UNIQUE structures of that gene with confirmed
                   glycosylation at that position (dedupe: 2+ glycans from
                   the same structure mapped to the same residue count as 1
                   only)
    gene_total   = TOTAL number of structures of that gene in the entire
                   dataset (glycosylated or not -- gene_totals.json, coming
                   from step9_annotations.csv)
    frequency    = n_structures / gene_total
E.g.: EPCR pos 22 -> 6/11 = 0.5455 (6 of the 11 EPCR structures in the
dataset have a glycan there). NOTE: this raw frequency (0-1, comparable
across genes) is different from the color intensity used in the render --
see the header of render_glyco_freq_chimerax.py, which normalizes within
each gene (otherwise large genes like HLA-A/B would never saturate).

Inputs (this analysis folder):
  glyco_mapped_to_representatives.csv  (map_glyco_to_representatives.py)
  glyco_trees.csv                      (scan_glycosylation_pre_cleaning.py)
  gene_totals.json                     (scan_glycosylation_pre_cleaning.py)

Output:
  glyco_frequency_by_gene_representative.csv

Usage:
    python3 aggregate_glyco_frequency.py
"""

import csv
import json
import os
from collections import Counter, defaultdict
from pathlib import Path

ANALYSIS_DIR = Path(os.environ.get("ANALYSIS_DIR", "/home/rocio.maidana/Documents/pMHCfold/version6/analysis/glycosylation"))


def categorize(composition: str) -> str:
    sugars = set(composition.split("|"))
    if "FUC" in sugars:
        return "Fucosylated"
    if "MAN" in sugars or "BMA" in sugars:
        return "High-mannose/branched"
    if sugars == {"NAG"}:
        return "NAG only (truncated)"
    return "Other extension"


def main():
    # site (pdb_id, attach_resseq on chain A) -> composition category
    trees = {
        (t["pdb_id"], int(t["attach_resseq"])): categorize(t["composition"])
        for t in csv.DictReader(open(ANALYSIS_DIR / "glyco_trees.csv"))
        if t["attach_chain"] == "A"
    }

    mapped = list(csv.DictReader(open(ANALYSIS_DIR / "glyco_mapped_to_representatives.csv")))
    gene_totals = json.load(open(ANALYSIS_DIR / "gene_totals.json"))

    agg = defaultdict(lambda: {"pdbs": set(), "categories": Counter()})
    for r in mapped:
        key = (r["gene"], int(r["ref_resnum"]))
        cat = trees.get((r["pdb_id"], int(r["target_resnum"])), "NAG only (truncated)")
        agg[key]["pdbs"].add(r["pdb_id"])
        agg[key]["categories"][cat] += 1

    out_rows = []
    for (gene, resnum), d in agg.items():
        n = len(d["pdbs"])
        total = gene_totals.get(gene, 0)
        freq = n / total if total else 0
        dom_cat, _ = d["categories"].most_common(1)[0]
        breakdown = "; ".join(f"{c}:{n2}" for c, n2 in d["categories"].most_common())
        out_rows.append({
            "gene": gene,
            "ref_resnum": resnum,
            "n_structures": n,
            "gene_total": total,
            "frequency": round(freq, 4),
            "dominant_category": dom_cat,
            "category_breakdown": breakdown,
            "pdbs": ";".join(sorted(d["pdbs"])),
        })

    out_rows.sort(key=lambda r: (r["gene"], -r["frequency"]))

    out_path = ANALYSIS_DIR / "glyco_frequency_by_gene_representative.csv"
    with open(out_path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=[
            "gene", "ref_resnum", "n_structures", "gene_total", "frequency",
            "dominant_category", "category_breakdown", "pdbs",
        ])
        w.writeheader()
        w.writerows(out_rows)

    genes = sorted(set(r["gene"] for r in out_rows))
    print(f"DONE. {len(out_rows)} sites -> {out_path}")
    print(f"Genes with confirmed glycosylation on chain A: {genes}")


if __name__ == "__main__":
    main()
