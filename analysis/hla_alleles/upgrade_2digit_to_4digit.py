#!/usr/bin/env python3
"""Para as estruturas em que o titulo so deu 2 digitos (serotipo, ex: "A2"),
tenta subir a resolucao pra 4 digitos via a mesma estrategia de match de
sequencia vs IMGT/HLA usada na fase 2 (exact primeiro, closest como fallback).
Reaproveita as funcoes de match_sequence_vs_imgt.py."""

import csv
import os
import warnings

warnings.filterwarnings("ignore")

import match_sequence_vs_imgt as m
from Bio.Align import PairwiseAligner, substitution_matrices

TITLE_CSV = "output/allele_from_title.csv"
MHC_ONLY_DIR = "../../pdb_data/filter/step9/pdb/1_mhc_only"
IMGT_FASTA = "reference/hla_prot.fasta"
OUT_CSV = "output/allele_2digit_upgraded_to_4digit.csv"


def main():
    with open(TITLE_CSV, newline="") as fh:
        rows = list(csv.DictReader(fh))
    targets = [r for r in rows if r["status"] == "hit" and r["resolution"] == "2-digit"]
    print(f"Estruturas 2-digit (titulo) a tentar subir pra 4-digit: {len(targets)}")

    print("Carregando base IMGT/HLA...")
    ref_by_gene = m.load_imgt_reference(IMGT_FASTA)

    aligner = PairwiseAligner()
    aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
    aligner.mode = "local"
    aligner.open_gap_score = -10
    aligner.extend_gap_score = -0.5

    out_rows = []
    n_exact = n_closest = n_fail = 0

    for i, row in enumerate(targets, 1):
        pdb_id = row["pdb_id"]
        gene_letter = row["gene_name"].split("-")[1]
        title_2digit = row["allele_normalized"]  # ex: "A*02"
        pdb_path = os.path.join(MHC_ONLY_DIR, f"{pdb_id.lower()}_mhc_groove.pdb")

        if not os.path.exists(pdb_path):
            out_rows.append({"pdb_id": pdb_id, "gene_name": row["gene_name"],
                              "title_2digit": title_2digit, "match_type": "no_structure_file",
                              "identity": "", "mismatches": "", "candidate_alleles": "",
                              "candidate_groups_4digit": ""})
            n_fail += 1
            continue

        query_seq = m.extract_chain_sequence(pdb_path, "A")
        ref_dict = ref_by_gene.get(gene_letter, {})
        exact_matches = [names for seq, names in ref_dict.items() if query_seq and query_seq in seq]

        if exact_matches:
            all_names = [n for names in exact_matches for n in names]
            groups_4 = sorted(set(":".join(n.split(":")[:2]) for n in all_names))
            out_rows.append({"pdb_id": pdb_id, "gene_name": row["gene_name"],
                              "title_2digit": title_2digit, "match_type": "exact",
                              "identity": "1.000", "mismatches": "0",
                              "candidate_alleles": m.shorten_allele_list(all_names),
                              "candidate_groups_4digit": "|".join(groups_4)})
            n_exact += 1
            print(f"[{i}/{len(targets)}] {pdb_id} ({title_2digit}): EXACT -> {'|'.join(groups_4)}")
            continue

        if not query_seq or not ref_dict:
            out_rows.append({"pdb_id": pdb_id, "gene_name": row["gene_name"],
                              "title_2digit": title_2digit, "match_type": "no_query_or_ref",
                              "identity": "", "mismatches": "", "candidate_alleles": "",
                              "candidate_groups_4digit": ""})
            n_fail += 1
            continue

        best = m.best_alignment_match(query_seq, ref_dict, aligner)
        all_names = [n for _id, _mm, _al, _seq, names in best for n in names]
        identity, mismatches = best[0][0], best[0][1]
        groups_4 = sorted(set(":".join(n.split(":")[:2]) for n in all_names))
        out_rows.append({"pdb_id": pdb_id, "gene_name": row["gene_name"],
                          "title_2digit": title_2digit, "match_type": "closest",
                          "identity": f"{identity:.3f}", "mismatches": str(mismatches),
                          "candidate_alleles": m.shorten_allele_list(all_names),
                          "candidate_groups_4digit": "|".join(groups_4)})
        n_closest += 1
        print(f"[{i}/{len(targets)}] {pdb_id} ({title_2digit}): CLOSEST id={identity:.1%} mm={mismatches} -> {'|'.join(groups_4)}")

    os.makedirs("output", exist_ok=True)
    with open(OUT_CSV, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(out_rows[0].keys()))
        writer.writeheader()
        writer.writerows(out_rows)

    print()
    print(f"exact={n_exact}  closest={n_closest}  fail={n_fail}  total={len(targets)}")
    print(f"CSV salvo em: {OUT_CSV}")


if __name__ == "__main__":
    main()
