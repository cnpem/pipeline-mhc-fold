#!/usr/bin/env python3
"""Checks the 557 cases where the title already gave 4 digits (never
compared against sequence until now). Runs the same match logic
(exact -> closest) against IMGT/HLA and compares the result with the
allele stated in the title. Reports agreement/disagreement explicitly,
without resolving anything arbitrarily."""

import csv
import os
import warnings

warnings.filterwarnings("ignore")

import match_sequence_vs_imgt as m
from Bio.Align import PairwiseAligner, substitution_matrices

TITLE_CSV = "output/allele_from_title.csv"
MHC_ONLY_DIR = "../../pdb_data/filter/step9/pdb/1_mhc_only"
IMGT_FASTA = "reference/hla_prot.fasta"
OUT_CSV = "output/crossvalidation_title_vs_sequence.csv"


def main():
    with open(TITLE_CSV, newline="") as fh:
        rows = list(csv.DictReader(fh))
    targets = [r for r in rows if r["status"] == "hit" and r["resolution"] == "4-digit"]
    print(f"Structures with 4 digits in the title, to cross-check against sequence: {len(targets)}")

    print("Loading the IMGT/HLA database...")
    ref_by_gene = m.load_imgt_reference(IMGT_FASTA)

    aligner = PairwiseAligner()
    aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
    aligner.mode = "local"
    aligner.open_gap_score = -10
    aligner.extend_gap_score = -0.5

    out_rows = []
    n_confirmed = n_tie_includes_title = n_tie_excludes_title = n_group_mismatch = n_fail = 0

    for i, row in enumerate(targets, 1):
        pdb_id = row["pdb_id"]
        gene_letter = row["gene_name"].split("-")[1]
        title_allele = row["allele_normalized"]  # ex: "A*02:01"
        title_group = title_allele.split(":")[0]
        pdb_path = os.path.join(MHC_ONLY_DIR, f"{pdb_id.lower()}_mhc_groove.pdb")

        if not os.path.exists(pdb_path):
            out_rows.append({"pdb_id": pdb_id, "gene_name": row["gene_name"], "title_allele": title_allele,
                              "match_type": "no_structure_file", "n_tied_4digit": "", "tied_groups_2digit": "",
                              "title_in_tie": "", "verdict": "no_structure_file"})
            n_fail += 1
            continue

        query_seq = m.extract_chain_sequence(pdb_path, "A")
        ref_dict = ref_by_gene.get(gene_letter, {})
        exact_matches = [names for seq, names in ref_dict.items() if query_seq and query_seq in seq]

        if exact_matches:
            match_type = "exact"
            all_names = [n for names in exact_matches for n in names]
        else:
            best = m.best_alignment_match(query_seq, ref_dict, aligner)
            all_names = [n for _i, _mm, _al, _s, names in best for n in names]
            match_type = "closest"

        groups2 = sorted(set(n.split(":")[0] for n in all_names))
        # IMGT names have 4 fields (e.g.: "A*02:01:01:01"); the title only
        # declares 2 fields (e.g.: "A*02:01") -- compares at the 2-field
        # level, not the full exact string
        groups4_2field = set(":".join(n.split(":")[:2]) for n in all_names)
        title_in_tie = title_allele in groups4_2field
        unique_2field = sorted(groups4_2field)

        if len(unique_2field) == 1 and unique_2field[0] == title_allele:
            verdict = "confirmed_unique"
            n_confirmed += 1
        elif title_group not in groups2:
            verdict = "GROUP_MISMATCH"
            n_group_mismatch += 1
        elif title_in_tie:
            verdict = "tie_includes_title"
            n_tie_includes_title += 1
        else:
            verdict = "tie_excludes_title_same_group"
            n_tie_excludes_title += 1

        out_rows.append({
            "pdb_id": pdb_id, "gene_name": row["gene_name"], "title_allele": title_allele,
            "match_type": match_type, "n_tied_4digit": len(unique_2field),
            "tied_groups_2digit": "|".join(groups2), "title_in_tie": title_in_tie, "verdict": verdict,
        })

        if verdict == "GROUP_MISMATCH":
            print(f"[{i}/{len(targets)}] {pdb_id}: GROUP MISMATCH title={title_allele} seq_groups={groups2}")

        if i % 100 == 0:
            print(f"[{i}/{len(targets)}] processed")

    with open(OUT_CSV, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(out_rows[0].keys()))
        writer.writeheader()
        writer.writerows(out_rows)

    total = len(out_rows)
    print()
    print(f"confirmed_unique (seq matches exactly AND no tie)     : {n_confirmed:4d} ({n_confirmed/total:.1%})")
    print(f"tie_includes_title (tie, title is among them)         : {n_tie_includes_title:4d} ({n_tie_includes_title/total:.1%})")
    print(f"tie_excludes_title_same_group (tie, title is NOT)      : {n_tie_excludes_title:4d} ({n_tie_excludes_title/total:.1%})")
    print(f"GROUP_MISMATCH (different 2-digit group!)             : {n_group_mismatch:4d} ({n_group_mismatch/total:.1%})")
    print(f"no_structure_file                                      : {n_fail:4d}")
    print()
    print(f"CSV saved to: {OUT_CSV}")


if __name__ == "__main__":
    main()
