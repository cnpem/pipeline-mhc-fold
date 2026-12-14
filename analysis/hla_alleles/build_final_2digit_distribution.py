#!/usr/bin/env python3
"""Consolidacao final: distribuicao de alelos HLA a nivel de 2 digitos
(serotipo), usando SEQUENCIA como fonte primaria (nao titulo), para as
1031 estruturas HLA classico (A/B/C/E/F/G).

Fontes, por grupo de estrutura:
- no_hit no titulo (173): grupo de 2 digitos vem de allele_from_sequence.csv
  (candidate_groups_2digit)
- titulo deu so 2 digitos (297): grupo de 2 digitos vem de
  allele_2digit_upgraded_to_4digit.csv (candidate_groups_4digit, colapsado
  pro grupo de 2 digitos) -- ja confirmado identico ao titulo em 100% dos
  casos (0 discordancias)
- titulo deu 4 digitos (557): grupo de 2 digitos vem do proprio titulo,
  EXCETO os 2 casos onde crossvalidation_title_vs_sequence.csv reportou
  GROUP_MISMATCH (5VWF, 8ESH) -- nesses, fica como "manual_review",
  sequencia e titulo discordam de verdade e nao escolhemos um lado
- os 4 casos especiais (6P64, 6UJO, 6UJQ, 8ERX): resolvidos manualmente
  nesta sessao via output/allele_from_sequence_special4.csv
"""

import csv
from collections import Counter, defaultdict

TITLE_CSV = "output/allele_from_title.csv"
NOHIT_SEQ_CSV = "output/allele_from_sequence.csv"
UPGRADE_CSV = "output/allele_2digit_upgraded_to_4digit.csv"
CROSSVAL_CSV = "output/crossvalidation_title_vs_sequence.csv"
SPECIAL4_CSV = "output/allele_from_sequence_special4.csv"
REDUNDANT_CSV = "../redundancy/removal_index.csv"
EXTRA_EXCLUDED = {"9C96", "9LLU"}
OUT_CSV = "output/hla_allele_distribution_2digit_final.csv"

# 5VWF: titulo diz B*58:03, mas sequencia bate EXATA (0 mismatches) com
# varios subtipos de B*57:03, e o artigo citado ("HLA-B57 micropolymorphism
# defines the sequence and conformational breadth of the immunopeptidome")
# e sobre B57, nao B58 -- confirmado erro de digitacao no titulo do PDB.
TITLE_TYPO_OVERRIDE = {"5VWF": ["B*57"]}

# 8ERX: domain-swap limpo (alfa1 de A*11:01 + alfa2 de A*02:01), confirmado
# residuo a residuo -- entra como quimera de 2 grupos (excluido da contagem
# de alelo unico, mas com os 2 grupos registrados).
CHIMERA_OVERRIDE = {"8ERX": ["A*11", "A*02"]}

# 8ESH e da mesma serie de construtos engenheirados do 8ERX ("Decoupling
# peptide binding from T cell receptor recognition with engineered chimeric
# MHC-I molecules"), mas NAO e um domain-swap limpo: tem mutacoes pontuais
# espalhadas por toda a cadeia (15-23 mismatches, mesmas posicoes) contra
# QUALQUER candidato unico testado (A*02:01 do titulo, A*11:01, A*03:01,
# A*69:03 mais proximo por sequencia) -- nao corresponde a nenhum alelo
# natural unico. Tratado como construto engenheirado, fora da contagem de
# distribuicao por alelo (grupo vazio, nao "A*02" nem "A*69").
ENGINEERED_CONSTRUCT_IDS = {"8ESH"}

with open(TITLE_CSV, newline="") as fh:
    title_rows = {r["pdb_id"]: r for r in csv.DictReader(fh)}
with open(NOHIT_SEQ_CSV, newline="") as fh:
    nohit_rows = {r["pdb_id"]: r for r in csv.DictReader(fh)}
with open(UPGRADE_CSV, newline="") as fh:
    upgrade_rows = {r["pdb_id"]: r for r in csv.DictReader(fh)}
with open(SPECIAL4_CSV, newline="") as fh:
    special4_rows = {r["pdb_id"]: r for r in csv.DictReader(fh)}

with open(REDUNDANT_CSV, newline="") as fh:
    redundant_ids = {r["PDB_ID"].upper() for r in csv.DictReader(fh)} | EXTRA_EXCLUDED

out_rows = []
for pdb_id, trow in sorted(title_rows.items()):
    gene = trow["gene_name"]
    status = trow["status"]
    resolution = trow["resolution"]

    groups = []
    source = "none"

    if pdb_id in CHIMERA_OVERRIDE:
        groups = CHIMERA_OVERRIDE[pdb_id]
        source = "chimera_confirmed_by_sequence"

    elif pdb_id in ENGINEERED_CONSTRUCT_IDS:
        groups = []
        source = "engineered_construct_not_a_natural_allele"

    elif pdb_id in TITLE_TYPO_OVERRIDE:
        groups = TITLE_TYPO_OVERRIDE[pdb_id]
        source = "title_typo_corrected_by_sequence_and_citation"

    elif pdb_id in special4_rows:
        srow = special4_rows[pdb_id]
        groups = srow["groups_2digit"].split("|")
        source = f"sequence_{srow['match_type']}_special_case"

    elif status == "no_hit":
        srow = nohit_rows.get(pdb_id)
        if srow and srow["candidate_groups_2digit"]:
            groups = srow["candidate_groups_2digit"].split("|")
            source = f"sequence_{srow['match_type']}"

    elif status == "hit" and resolution == "2-digit":
        urow = upgrade_rows.get(pdb_id)
        if urow and urow["candidate_groups_4digit"]:
            groups4 = urow["candidate_groups_4digit"].split("|")
            groups = sorted(set(g.split(":")[0] for g in groups4))
            source = f"sequence_{urow['match_type']}_confirms_title"
        else:
            groups = [trow["allele_normalized"]]
            source = "title_only_no_sequence"

    elif status == "hit" and resolution == "4-digit":
        # 5VWF e 8ESH (os 2 unicos GROUP_MISMATCH encontrados neste grupo)
        # ja foram tratados pelos overrides acima (TITLE_TYPO_OVERRIDE /
        # ENGINEERED_CONSTRUCT_IDS) antes de chegar aqui.
        groups = [trow["allele_normalized"].split(":")[0]]
        source = "title_confirmed_by_sequence_crossval"

    # multiple_candidates / ambiguous_3digit nao cobertos pelos overrides
    # acima nao deveriam sobrar, mas por seguranca:
    if not groups and source == "none":
        groups = []
        source = "manual_review"

    unique_groups = sorted(set(groups))
    out_rows.append({
        "pdb_id": pdb_id,
        "gene_name": gene,
        "allele_group_2digit": "|".join(unique_groups),
        "n_groups": len(unique_groups),
        "source": source,
        "is_redundant_excluded": "yes" if pdb_id in redundant_ids else "no",
    })

with open(OUT_CSV, "w", newline="") as fh:
    writer = csv.DictWriter(fh, fieldnames=list(out_rows[0].keys()))
    writer.writeheader()
    writer.writerows(out_rows)

# --- distribuicao: so conta estrutura com EXATAMENTE 1 grupo, nao redundante
by_gene = defaultdict(Counter)
source_counter = Counter()
multi_group = []
no_group = []

for r in out_rows:
    source_counter[r["source"]] += 1
    if r["is_redundant_excluded"] == "yes":
        continue
    if r["n_groups"] == 1:
        by_gene[r["gene_name"]][r["allele_group_2digit"]] += 1
    elif r["n_groups"] > 1:
        multi_group.append((r["pdb_id"], r["allele_group_2digit"], r["source"]))
    else:
        no_group.append((r["pdb_id"], r["source"]))

total = len(out_rows)
print(f"Total de estruturas HLA classico: {total}")
print()
print("Origem da chamada (todas, antes de excluir redundantes):")
for s, c in source_counter.most_common():
    print(f"  {s:42s} {c:4d}  ({c/total:.1%})")
print()
print(f"Multiplo grupo (quimera): {len(multi_group)} -> {multi_group}")
print(f"Sem grupo (discordancia nao resolvida): {len(no_group)} -> {no_group}")
print()
n_resolved = sum(sum(c.values()) for c in by_gene.values())
print(f"Resolvidas a 2 digitos, unico grupo, sem redundantes: {n_resolved}")
print()
for gene in sorted(by_gene):
    n = sum(by_gene[gene].values())
    print(f"--- {gene} (n={n}) ---")
    for allele, c in by_gene[gene].most_common():
        print(f"  {allele:10s} {c:4d}  ({c/n:.1%})")
print()
print(f"CSV salvo em: {OUT_CSV}")
