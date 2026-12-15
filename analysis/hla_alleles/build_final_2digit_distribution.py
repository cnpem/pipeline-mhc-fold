#!/usr/bin/env python3
"""Final consolidation: HLA allele distribution at the 2-digit level
(serotype), using SEQUENCE as the primary source (not title), for the
1031 classical HLA structures (A/B/C/E/F/G).

Sources, by structure group:
- no_hit in the title (173): 2-digit group comes from allele_from_sequence.csv
  (candidate_groups_2digit)
- title gave only 2 digits (297): 2-digit group comes from
  allele_2digit_upgraded_to_4digit.csv (candidate_groups_4digit, collapsed
  to the 2-digit group) -- already confirmed identical to the title in 100%
  of cases (0 disagreements)
- title gave 4 digits (557): 2-digit group comes from the title itself,
  EXCEPT the 2 cases where crossvalidation_title_vs_sequence.csv reported
  GROUP_MISMATCH (5VWF, 8ESH) -- in those, it stays as "manual_review",
  sequence and title genuinely disagree and we did not pick a side
- the 4 special cases (6P64, 6UJO, 6UJQ, 8ERX): resolved manually in this
  session via output/allele_from_sequence_special4.csv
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

# 5VWF: title says B*58:03, but the sequence matches EXACTLY (0 mismatches)
# several subtypes of B*57:03, and the cited article ("HLA-B57 micropolymorphism
# defines the sequence and conformational breadth of the immunopeptidome")
# is about B57, not B58 -- confirmed typo in the PDB title.
TITLE_TYPO_OVERRIDE = {"5VWF": ["B*57"]}

# 8ERX: clean domain-swap (alpha1 from A*11:01 + alpha2 from A*02:01), confirmed
# residue by residue -- entered as a chimera of 2 groups (excluded from the
# single-allele count, but with the 2 groups recorded).
CHIMERA_OVERRIDE = {"8ERX": ["A*11", "A*02"]}

# 8ESH is from the same series of engineered constructs as 8ERX ("Decoupling
# peptide binding from T cell receptor recognition with engineered chimeric
# MHC-I molecules"), but is NOT a clean domain-swap: it has point mutations
# scattered across the whole chain (15-23 mismatches, same positions) against
# ANY single candidate tested (A*02:01 from the title, A*11:01, A*03:01,
# A*69:03 closest by sequence) -- it does not correspond to any single
# natural allele. Treated as an engineered construct, outside the allele
# distribution count (empty group, neither "A*02" nor "A*69").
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
        # 5VWF and 8ESH (the 2 only GROUP_MISMATCH found in this group)
        # have already been handled by the overrides above (TITLE_TYPO_OVERRIDE /
        # ENGINEERED_CONSTRUCT_IDS) before reaching here.
        groups = [trow["allele_normalized"].split(":")[0]]
        source = "title_confirmed_by_sequence_crossval"

    # multiple_candidates / ambiguous_3digit not covered by the overrides
    # above should not be left over, but just in case:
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

# --- distribution: only counts structure with EXACTLY 1 group, non-redundant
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
print(f"Total classical HLA structures: {total}")
print()
print("Call origin (all, before excluding redundant):")
for s, c in source_counter.most_common():
    print(f"  {s:42s} {c:4d}  ({c/total:.1%})")
print()
print(f"Multiple group (chimera): {len(multi_group)} -> {multi_group}")
print(f"No group (unresolved disagreement): {len(no_group)} -> {no_group}")
print()
n_resolved = sum(sum(c.values()) for c in by_gene.values())
print(f"Resolved to 2 digits, single group, no redundant: {n_resolved}")
print()
for gene in sorted(by_gene):
    n = sum(by_gene[gene].values())
    print(f"--- {gene} (n={n}) ---")
    for allele, c in by_gene[gene].most_common():
        print(f"  {allele:10s} {c:4d}  ({c/n:.1%})")
print()
print(f"CSV saved to: {OUT_CSV}")
