"""
For each structure with no binder and no ligand (step9_annotations.csv,
binder=no and ligand=no), finds the structure of the SAME gene (gene_name)
WITH ligand (ligand=yes) that has the highest tm_score_avg against it, using
the all-vs-all CSV already existing in analysis/representatives/.

Does not run TMalign again -- queries the already-computed pairwise data.
Candidates restricted to the PDB dataset (excludes AFDB "af-*" structures).

Usage:
    python3 find_best_match_with_ligand.py
"""
import csv
from pathlib import Path
from collections import defaultdict

BASE = Path(__file__).resolve().parents[1]  # .../version6/analysis
ANNOTATIONS_CSV = BASE.parent / "pdb_data/filter/step9/pdb/step9_annotations.csv"
PAIRWISE_CSV = BASE / "representatives/tmalign_result_db_mhc_only_afdb_reviewed_new.csv"

OUT_DIR = Path(__file__).resolve().parent
OUT_SUMMARY = OUT_DIR / "best_match_summary.csv"
OUT_ALL_PAIRS = OUT_DIR / "all_candidate_pairs.csv"


def pdb_to_file(pdb_id: str) -> str:
    return f"{pdb_id.lower()}_mhc_groove.pdb"


def load_annotations():
    """Return (no_ligand_rows, ligand_bearing_by_gene)."""
    no_ligand_rows = []
    ligand_bearing_by_gene = defaultdict(list)
    with open(ANNOTATIONS_CSV, newline="") as f:
        reader = csv.DictReader(f)
        for row in reader:
            binder = row["binder"].strip().lower()
            ligand = row["ligand"].strip().lower()
            gene = row["gene_name"]
            if binder == "no" and ligand == "no":
                no_ligand_rows.append(row)
            if ligand == "yes":
                ligand_bearing_by_gene[gene].append(row["pdb_id"])
    return no_ligand_rows, ligand_bearing_by_gene


def load_pairwise_index():
    """Build a dict[(fileA, fileB) sorted] -> (tm_score_avg, rmsd), PDB-only rows."""
    index = {}
    with open(PAIRWISE_CSV, newline="") as f:
        reader = csv.DictReader(f)
        for row in reader:
            f1, f2 = row["file1"], row["file2"]
            if f1.startswith("af-") or f2.startswith("af-"):
                continue
            if row["status"] != "ok":
                continue
            key = tuple(sorted((f1, f2)))
            index[key] = (float(row["tm_score_avg"]), float(row["rmsd"]))
    return index


def main():
    no_ligand_rows, ligand_bearing_by_gene = load_annotations()
    pairwise = load_pairwise_index()

    print(f"Structures with no binder/ligand: {len(no_ligand_rows)}")
    print(f"Pairs loaded from all-vs-all (PDB-only): {len(pairwise)}")

    summary_rows = []
    all_pairs_rows = []

    for row in no_ligand_rows:
        target_pdb = row["pdb_id"]
        gene = row["gene_name"]
        mapped_class = row["mapped_class"]
        target_file = pdb_to_file(target_pdb)

        candidates = [c for c in ligand_bearing_by_gene.get(gene, []) if c != target_pdb]

        if not candidates:
            summary_rows.append({
                "pdb_id": target_pdb,
                "gene_name": gene,
                "mapped_class": mapped_class,
                "n_candidates_same_gene": 0,
                "best_match_pdb_id": "N/A",
                "tm_score_avg": "N/A",
                "rmsd": "N/A",
                "note": "sem estrutura com ligante do mesmo gene",
            })
            continue

        best = None  # (tm_score_avg, rmsd, candidate_pdb)
        missing_pairs = 0
        for cand_pdb in candidates:
            cand_file = pdb_to_file(cand_pdb)
            key = tuple(sorted((target_file, cand_file)))
            result = pairwise.get(key)
            if result is None:
                missing_pairs += 1
                continue
            tm_score_avg, rmsd = result
            all_pairs_rows.append({
                "pdb_id": target_pdb,
                "gene_name": gene,
                "candidate_pdb_id": cand_pdb,
                "tm_score_avg": tm_score_avg,
                "rmsd": rmsd,
            })
            if best is None or tm_score_avg > best[0]:
                best = (tm_score_avg, rmsd, cand_pdb)

        if best is None:
            summary_rows.append({
                "pdb_id": target_pdb,
                "gene_name": gene,
                "mapped_class": mapped_class,
                "n_candidates_same_gene": len(candidates),
                "best_match_pdb_id": "N/A",
                "tm_score_avg": "N/A",
                "rmsd": "N/A",
                "note": f"nenhum par encontrado no all-vs-all ({missing_pairs} faltando)",
            })
        else:
            tm_score_avg, rmsd, cand_pdb = best
            note = "" if missing_pairs == 0 else f"{missing_pairs} pares faltando no all-vs-all"
            summary_rows.append({
                "pdb_id": target_pdb,
                "gene_name": gene,
                "mapped_class": mapped_class,
                "n_candidates_same_gene": len(candidates),
                "best_match_pdb_id": cand_pdb,
                "tm_score_avg": round(tm_score_avg, 5),
                "rmsd": rmsd,
                "note": note,
            })

    with open(OUT_SUMMARY, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=[
            "pdb_id", "gene_name", "mapped_class", "n_candidates_same_gene",
            "best_match_pdb_id", "tm_score_avg", "rmsd", "note",
        ])
        writer.writeheader()
        writer.writerows(summary_rows)

    with open(OUT_ALL_PAIRS, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=[
            "pdb_id", "gene_name", "candidate_pdb_id", "tm_score_avg", "rmsd",
        ])
        writer.writeheader()
        writer.writerows(all_pairs_rows)

    print(f"Summary saved to: {OUT_SUMMARY}")
    print(f"All candidate pairs saved to: {OUT_ALL_PAIRS}")


if __name__ == "__main__":
    main()
