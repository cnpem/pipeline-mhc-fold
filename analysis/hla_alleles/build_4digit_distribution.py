#!/usr/bin/env python3
"""Consolida titulo (fase1) + sequencia (fase2 + upgrade 2->4 digitos) numa
tabela final por estrutura, no nivel de 4 digitos, deixando EXPLICITO quando
a resolucao de 4 digitos e confiavel (dita no titulo, ou sequencia com
empate pequeno) vs quando so da pra confirmar o grupo de 2 digitos (empate
grande na regiao alfa1-alfa2 cristalizada - nao discrimina subtipo)."""

import csv
from collections import Counter, defaultdict

TITLE_CSV = "output/allele_from_title.csv"
NOHIT_SEQ_CSV = "output/allele_from_title.csv"  # usa status via title csv
UPGRADE_CSV = "output/allele_2digit_upgraded_to_4digit.csv"
NOHIT_TIE_CSV = "output/_nohit_4digit_tiecounts.csv"
RCSB_META_CSV = "output/allele_from_rcsb_metadata.csv"
REDUNDANT_TXT = "/tmp/claude-1812056021/-home-rocio-maidana-Documents-pMHCfold/ad64626e-575d-4a5b-8f19-acdb381973a5/scratchpad/exclude_ids_combined.txt"
OUT_CSV = "output/hla_allele_distribution_4digit_final.csv"
SMALL_TIE_MAX = 5

with open(TITLE_CSV, newline="") as fh:
    title_rows = {r["pdb_id"]: r for r in csv.DictReader(fh)}

with open(UPGRADE_CSV, newline="") as fh:
    upgrade_rows = {r["pdb_id"]: r for r in csv.DictReader(fh)}

with open(NOHIT_TIE_CSV, newline="") as fh:
    nohit_tie_rows = {r["pdb_id"]: r for r in csv.DictReader(fh)}

try:
    with open(RCSB_META_CSV, newline="") as fh:
        rcsb_meta_rows = {r["pdb_id"]: r for r in csv.DictReader(fh)}
except FileNotFoundError:
    rcsb_meta_rows = {}

with open(REDUNDANT_TXT) as fh:
    redundant_ids = set(fh.read().split())

out_rows = []
for pdb_id, trow in sorted(title_rows.items()):
    gene = trow["gene_name"]
    status = trow["status"]
    resolution = trow["resolution"]

    allele4, confidence, source = "", "undetermined", "none"

    if status == "hit" and resolution == "4-digit":
        allele4 = trow["allele_normalized"]
        confidence = "stated_in_title"
        source = "title"

    elif status == "hit" and resolution == "2-digit":
        urow = upgrade_rows.get(pdb_id)
        if urow:
            groups4 = urow["candidate_groups_4digit"].split("|") if urow["candidate_groups_4digit"] else []
            if len(groups4) == 1:
                allele4 = groups4[0]
                confidence = f"sequence_{urow['match_type']}_unique"
                source = "sequence"
            elif 2 <= len(groups4) <= SMALL_TIE_MAX:
                allele4 = "|".join(groups4)
                confidence = f"sequence_{urow['match_type']}_small_tie"
                source = "sequence"
            else:
                allele4 = trow["allele_normalized"]  # fica so no grupo de 2 digitos
                confidence = "group_only_large_tie"
                source = "title_2digit"

    elif status == "no_hit":
        tierow = nohit_tie_rows.get(pdb_id)
        if tierow:
            n = int(tierow["n_groups4"])
            if n == 1:
                allele4 = tierow["groups4_sample"]
                confidence = "sequence_unique"
                source = "sequence"
            elif 2 <= n <= SMALL_TIE_MAX:
                allele4 = tierow["groups4_sample"]
                confidence = "sequence_small_tie"
                source = "sequence"
            else:
                confidence = "group_only_large_tie"
                source = "sequence"

    # casos multiple_candidates / ambiguous_3digit do titulo: deixa de fora (revisao manual)
    elif status in ("multiple_candidates",) or (status == "hit" and resolution == "ambiguous_3digit"):
        confidence = "manual_review"
        source = "title"

    # upgrade final: se ficou so no grupo de 2 digitos (empate grande por
    # sequencia), tenta resolver via metadado extra do RCSB (keywords,
    # titulo da citacao, descricao de entidade/cadeia) -- so aceita se
    # bater com o grupo de 2 digitos ja conhecido (nunca usado pra
    # contradizer, so pra refinar)
    if confidence == "group_only_large_tie":
        mrow = rcsb_meta_rows.get(pdb_id)
        if mrow and mrow["resolution"] == "4-digit":
            new_allele = mrow["allele_normalized"]
            known_group = allele4 if allele4 else None
            new_group = new_allele.split(":")[0]
            if known_group is None or known_group == new_group:
                allele4 = new_allele
                confidence = "rcsb_metadata_resolved"
                source = "rcsb_metadata"

    out_rows.append({
        "pdb_id": pdb_id,
        "gene_name": gene,
        "allele_4digit_or_tie": allele4,
        "confidence": confidence,
        "source": source,
        "is_redundant_excluded": "yes" if pdb_id in redundant_ids else "no",
    })

with open(OUT_CSV, "w", newline="") as fh:
    writer = csv.DictWriter(fh, fieldnames=list(out_rows[0].keys()))
    writer.writeheader()
    writer.writerows(out_rows)

# --- distribuicao final: so estruturas com 1 ALELO DE 4 DIGITOS resolvido de
# forma UNICA (sem "|"), nao redundantes
by_gene = defaultdict(Counter)
conf_counter = Counter()
for r in out_rows:
    conf_counter[r["confidence"]] += 1
    if r["is_redundant_excluded"] == "yes":
        continue
    allele = r["allele_4digit_or_tie"]
    if allele and "|" not in allele and r["confidence"] in (
        "stated_in_title", "sequence_exact_unique", "sequence_closest_unique", "sequence_unique",
        "rcsb_metadata_resolved",
    ):
        by_gene[r["gene_name"]][allele] += 1

total = len(out_rows)
print(f"Total de estruturas HLA classico: {total}")
print()
print("Confianca da chamada (todas, antes de excluir redundantes):")
for c, n in conf_counter.most_common():
    print(f"  {c:32s} {n:4d}  ({n/total:.1%})")
print()
n_resolved = sum(sum(c.values()) for c in by_gene.values())
print(f"Resolvidas a 4 digitos UNICO, sem redundantes: {n_resolved}")
print()
for gene in sorted(by_gene):
    n = sum(by_gene[gene].values())
    print(f"--- {gene} (n={n}) ---")
    for allele, c in by_gene[gene].most_common(15):
        print(f"  {allele:14s} {c:4d}  ({c/n:.1%})")
print()
print(f"CSV salvo em: {OUT_CSV}")
