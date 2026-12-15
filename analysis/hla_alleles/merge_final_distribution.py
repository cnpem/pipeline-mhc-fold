#!/usr/bin/env python3
"""Combines phase 1 (title) + phase 2 (sequence vs IMGT/HLA) into a final CSV
per structure and prints the aggregated distribution (2-digit level / group)."""

import argparse
import csv
from collections import Counter, defaultdict


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--title_csv", required=True)
    ap.add_argument("--sequence_csv", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    with open(args.title_csv, newline="") as fh:
        title_rows = {r["pdb_id"]: r for r in csv.DictReader(fh)}
    with open(args.sequence_csv, newline="") as fh:
        seq_rows = {r["pdb_id"]: r for r in csv.DictReader(fh)}

    out_rows = []
    for pdb_id, trow in sorted(title_rows.items()):
        gene = trow["gene_name"]
        status = trow["status"]

        if status == "hit" and trow["resolution"] == "ambiguous_3digit":
            # status "hit" (only 1 candidate), but the 3-digit number with no
            # separator is ambiguous (e.g.: "A206") -> do not resolve automatically
            source = "title_ambiguous"
            groups = []
            detail = trow["allele_normalized"]
            confidence = "manual_review"
        elif status == "hit":
            source = "title"
            groups = [trow["allele_normalized"].split(":")[0]]
            detail = trow["allele_normalized"]
            confidence = "high" if trow["resolution"] == "4-digit" else "medium"
        elif status == "multiple_candidates":
            source = "title_chimera_or_ambiguous"
            groups = sorted(set(g.split(":")[0] for g in trow["allele_normalized"].split("|")))
            detail = trow["allele_normalized"]
            confidence = "manual_review"
        elif status == "no_hit":
            srow = seq_rows.get(pdb_id)
            if srow is None:
                source, groups, detail, confidence = "unresolved", [], "", "none"
            elif srow["match_type"] == "exact":
                source = "sequence_exact"
                groups = srow["candidate_groups_2digit"].split("|") if srow["candidate_groups_2digit"] else []
                detail = srow["candidate_alleles"]
                confidence = "high" if len(groups) == 1 else "high_but_multi_group_tie"
            elif srow["match_type"] == "closest":
                source = "sequence_closest"
                groups = srow["candidate_groups_2digit"].split("|") if srow["candidate_groups_2digit"] else []
                detail = f"{srow['candidate_alleles']} (id={srow['identity']}, mm={srow['mismatches']})"
                confidence = "medium_closest_match"
            else:
                source, groups, detail, confidence = "unresolved", [], "", "none"
        else:
            source, groups, detail, confidence = "unresolved", [], "", "none"

        out_rows.append({
            "pdb_id": pdb_id,
            "gene_name": gene,
            "source": source,
            "allele_groups_2digit": "|".join(groups),
            "detail": detail,
            "confidence": confidence,
        })

    with open(args.out, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(out_rows[0].keys()))
        writer.writeheader()
        writer.writerows(out_rows)

    # final distribution: only counts structures with exactly 1 resolved group
    # (ties/multiples stay out of the automatic count, by a deliberate
    # decision -- not to arbitrarily choose among tied candidates)
    by_gene = defaultdict(Counter)
    source_counter = Counter()
    unresolved = []
    tie_or_review = []

    for r in out_rows:
        source_counter[r["source"]] += 1
        groups = r["allele_groups_2digit"].split("|") if r["allele_groups_2digit"] else []
        if len(groups) == 1 and groups[0]:
            by_gene[r["gene_name"]][groups[0]] += 1
        elif r["confidence"] in ("manual_review", "high_but_multi_group_tie"):
            tie_or_review.append(r["pdb_id"])
        else:
            unresolved.append(r["pdb_id"])

    total = len(out_rows)
    print(f"Total structures: {total}")
    print()
    print("Allele call origin:")
    for s, c in source_counter.most_common():
        print(f"  {s:30s} {c:4d}  ({c/total:.1%})")
    print()
    print(f"Resolved (1 unique 2-digit group): {total - len(unresolved) - len(tie_or_review)}")
    print(f"Tie/needs manual review: {len(tie_or_review)}  {tie_or_review}")
    print(f"Unresolved: {len(unresolved)}  {unresolved}")
    print()
    for gene in sorted(by_gene):
        n_gene = sum(by_gene[gene].values())
        print(f"--- {gene} (n={n_gene}) ---")
        for allele, c in by_gene[gene].most_common():
            print(f"  {allele:10s} {c:4d}  ({c/n_gene:.1%})")
    print()
    print(f"Final per-structure CSV saved to: {args.out}")


if __name__ == "__main__":
    main()
