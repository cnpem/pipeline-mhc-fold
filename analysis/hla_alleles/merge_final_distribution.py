#!/usr/bin/env python3
"""Combina fase 1 (titulo) + fase 2 (sequencia vs IMGT/HLA) num CSV final
por estrutura e imprime a distribuicao agregada (nivel de 2 digitos / grupo)."""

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
            # status "hit" (1 candidato so), mas o numero de 3 digitos sem
            # separador e ambiguo (ex: "A206") -> nao resolver automaticamente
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

    # distribuicao final: so conta estruturas com exatamente 1 grupo resolvido
    # (empates/multiplos ficam fora da contagem automatica, por decisao
    # deliberada - nao escolher arbitrariamente entre candidatos empatados)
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
    print(f"Total de estruturas: {total}")
    print()
    print("Origem da chamada de alelo:")
    for s, c in source_counter.most_common():
        print(f"  {s:30s} {c:4d}  ({c/total:.1%})")
    print()
    print(f"Resolvidas (1 grupo unico de 2 digitos): {total - len(unresolved) - len(tie_or_review)}")
    print(f"Empate/precisa revisao manual: {len(tie_or_review)}  {tie_or_review}")
    print(f"Sem resolucao: {len(unresolved)}  {unresolved}")
    print()
    for gene in sorted(by_gene):
        n_gene = sum(by_gene[gene].values())
        print(f"--- {gene} (n={n_gene}) ---")
        for allele, c in by_gene[gene].most_common():
            print(f"  {allele:10s} {c:4d}  ({c/n_gene:.1%})")
    print()
    print(f"CSV final por estrutura salvo em: {args.out}")


if __name__ == "__main__":
    main()
