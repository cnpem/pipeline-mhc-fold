#!/usr/bin/env python3
"""Cheap extension of phase 1: for structures that were left only at the
2-digit group (large tie in the sequence), looks for the allele in RCSB
metadata fields that the local cif's _struct.title does NOT have:
struct_keywords.text, rcsb_primary_citation.title, and mainly
polymer_entities.rcsb_polymer_entity.pdbx_description (the description of
the entity/chain itself -- the deposition usually puts the exact allele
there, e.g.: "B*0801", even when the structure title only says "HLA B8").

Reuses the same regex/normalization logic from extract_allele_from_title.py.
"""

import csv
import json
import time
import urllib.request

import extract_allele_from_title as t

GRAPHQL_URL = "https://data.rcsb.org/graphql"
QUERY = """
{ entries(entry_ids: [%s]) {
    rcsb_id
    struct { title }
    struct_keywords { text }
    rcsb_primary_citation { title }
    polymer_entities { rcsb_polymer_entity { pdbx_description } }
} }
"""
BATCH_SIZE = 40
IN_CSV = "output/hla_allele_distribution_4digit_final.csv"
OUT_CSV = "output/allele_from_rcsb_metadata.csv"


def fetch_batch(ids):
    id_list = ",".join(f'"{i}"' for i in ids)
    query = QUERY % id_list
    req = urllib.request.Request(
        GRAPHQL_URL,
        data=json.dumps({"query": query}).encode(),
        headers={"Content-Type": "application/json"},
    )
    with urllib.request.urlopen(req, timeout=60) as resp:
        return json.loads(resp.read())["data"]["entries"]


def main():
    with open(IN_CSV, newline="") as fh:
        rows = list(csv.DictReader(fh))
    targets = [r for r in rows if r["confidence"] == "group_only_large_tie"]
    print(f"Structures to try via RCSB metadata: {len(targets)}")
    gene_map = {r["pdb_id"]: r["gene_name"] for r in targets}
    current_group = {r["pdb_id"]: r["allele_4digit_or_tie"] for r in targets}

    ids = list(gene_map.keys())
    out_rows = []
    n_hit = n_consistent = n_conflict = n_nohit = 0

    for i in range(0, len(ids), BATCH_SIZE):
        batch = ids[i:i + BATCH_SIZE]
        for attempt in range(3):
            try:
                entries = fetch_batch(batch)
                break
            except Exception as e:
                print(f"  error ({e}), retry {attempt+1}/3...")
                time.sleep(3)
        else:
            entries = []

        by_id = {e["rcsb_id"]: e for e in entries if e}
        for pdb_id in batch:
            gene = gene_map[pdb_id]
            known_letter = gene.split("-")[1]
            entry = by_id.get(pdb_id)
            if entry is None:
                out_rows.append({"pdb_id": pdb_id, "gene_name": gene, "status": "no_rcsb_data",
                                  "allele_normalized": "", "resolution": "", "text_blob": ""})
                n_nohit += 1
                continue

            texts = [entry.get("struct", {}).get("title") or ""]
            texts.append(entry.get("struct_keywords", {}).get("text") or "" if entry.get("struct_keywords") else "")
            texts.append(entry.get("rcsb_primary_citation", {}).get("title") or "" if entry.get("rcsb_primary_citation") else "")
            for pe in entry.get("polymer_entities") or []:
                rpe = pe.get("rcsb_polymer_entity") or {}
                desc = rpe.get("pdbx_description") or ""
                texts.append(desc)
            blob = "  |  ".join(t for t in texts if t)

            candidates = t.extract_candidates(blob, known_letter)
            real_hits = [c for c in candidates if c[1] != "conflict_gene_letter"]
            distinct_groups = sorted(set(c[0].split(":")[0].rstrip("?") for c in real_hits))

            if not real_hits:
                status, allele_final, resolution = "no_hit", "", "none"
                n_nohit += 1
            elif len(distinct_groups) == 1:
                status = "hit"
                allele_final, resolution = real_hits[0][0], real_hits[0][1]
                for a, r, _raw in real_hits:
                    if r == "4-digit":
                        allele_final, resolution = a, r
                        break
                n_hit += 1
                if resolution == "4-digit" and allele_final.split(":")[0] == current_group[pdb_id]:
                    n_consistent += 1
                elif resolution == "4-digit":
                    n_conflict += 1
            else:
                status = "multiple_candidates"
                allele_final, resolution = "|".join(sorted(set(c[0] for c in real_hits))), "multiple"
                n_hit += 1

            out_rows.append({"pdb_id": pdb_id, "gene_name": gene, "status": status,
                              "allele_normalized": allele_final, "resolution": resolution,
                              "text_blob": blob})

            if resolution == "4-digit":
                print(f"  {pdb_id} ({gene}, title group={current_group[pdb_id]}): RCSB -> {allele_final}")

        print(f"[{min(i+BATCH_SIZE, len(ids))}/{len(ids)}] processed")
        time.sleep(0.3)

    with open(OUT_CSV, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(out_rows[0].keys()))
        writer.writeheader()
        writer.writerows(out_rows)

    print()
    print(f"hit (some allele found)={n_hit}  no_hit={n_nohit}  total={len(ids)}")
    print(f"  of the 4-digit hits: consistent with known 2-digit group={n_consistent}  CONFLICTING={n_conflict}")
    print(f"CSV saved to: {OUT_CSV}")


if __name__ == "__main__":
    main()
