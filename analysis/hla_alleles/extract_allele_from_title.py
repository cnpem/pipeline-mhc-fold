#!/usr/bin/env python3
"""
Phase 1 of the HLA allele distribution analysis: mine the allele directly
from the _struct.title of the raw .cif files (step2/pdb/1_assemblies),
restricted to the classical HLA-A/B/C/E/F/G structures (step9_annotations.csv).

Usage:
    python3 extract_allele_from_title.py \
        --annotations ../../pdb_data/filter/step9/pdb/step9_annotations.csv \
        --cif_dir ../../pdb_data/filter/step2/pdb/1_assemblies \
        --out output/allele_from_title.csv
"""

import argparse
import csv
import os
import re
from collections import Counter

CLASSICAL_GENES = {"HLA-A", "HLA-B", "HLA-C", "HLA-E", "HLA-F", "HLA-G"}

# Letter of the classical gene, used both to anchor the match and to
# resolve notations without the letter written out (e.g.: "HLA*1101" -> uses
# the known letter from gene_name instead of guessing from the text).
GENE_LETTERS = "ABCEFG"

# Pattern 1: "HLA" (optional "-"/" ") + gene letter (optional) + "*"/" " (optional) + digits (+ ":" + optional digits)
PATTERN_WITH_HLA = re.compile(
    r"HLA[\s\-]?([A-G])?\s*\*?\s*(\d{1,4})(?:\s*:\s*(\d{2,3}))?",
    re.IGNORECASE,
)

# Pattern 2: bare "LETTER*digits(:digits)?" with no HLA prefix (e.g.: "B*4405", "B*3508")
# requires "*" to reduce false positives (avoids "B2M", loose "A2" out of context).
PATTERN_BARE_STAR = re.compile(
    r"\b([A-G])\s*\*\s*(\d{1,4})(?:\s*:\s*(\d{2,3}))?\b",
)

# Pattern 3: bare "LETTERdd" or "LETTERdddd" with no "*" and no HLA, but with a word
# boundary on both sides, digit not followed by a letter (avoids "B2M", "G12D" from
# KRAS-G12D), and NOT preceded by "<letter>-" (avoids false positives in antigen
# names like "MAGE-A10", "MAGE-A3" being read as HLA-A10/A03 allele).
PATTERN_BARE_PLAIN = re.compile(
    r"(?<!\w-)\b([A-G])(\d{2}|\d{4})\b(?![A-Za-z])",
)


def normalize_digits(gene_letter, digits, subtype):
    """Returns (normalized_allele, resolution) from the captured digits."""
    digits = digits.strip()
    if subtype:
        subtype = subtype.strip()

    if subtype:
        group = digits.zfill(2)
        return f"{gene_letter}*{group}:{subtype.zfill(2)}", "4-digit"

    if len(digits) == 4:
        group, sub = digits[:2], digits[2:]
        return f"{gene_letter}*{group}:{sub}", "4-digit"

    if len(digits) in (1, 2):
        group = digits.zfill(2)
        if group == "00":
            # group "00" does not exist in HLA nomenclature -> likely typo
            # in the original title (e.g.: "HLA-A0e" instead of "A02").
            # Rejects instead of inventing an allele.
            return None, None
        return f"{gene_letter}*{group}", "2-digit"

    if len(digits) == 3:
        # ambiguous: could be a truncated 2+1 or a typo. Do not resolve, just flag.
        return f"{gene_letter}*{digits}?", "ambiguous_3digit"

    return None, None


def extract_candidates(title, known_letter):
    """Scans the title with the 3 patterns and returns a list of (allele_norm, resolution, raw_match)."""
    candidates = []

    for m in PATTERN_WITH_HLA.finditer(title):
        letter, digits, subtype = m.groups()
        if letter:
            letter = letter.upper()
            if letter not in GENE_LETTERS:
                continue
            if letter != known_letter:
                # title mentions another classical HLA gene, not the one annotated
                # for this pdb_id -> probably another molecule mentioned
                # in the same sentence (e.g.: a comparison). Do not use, but record.
                candidates.append((None, "conflict_gene_letter", m.group(0).strip()))
                continue
        else:
            letter = known_letter
        norm, res = normalize_digits(letter, digits, subtype)
        if norm:
            candidates.append((norm, res, m.group(0).strip()))

    for m in PATTERN_BARE_STAR.finditer(title):
        letter, digits, subtype = m.groups()
        letter = letter.upper()
        if letter != known_letter:
            continue
        norm, res = normalize_digits(letter, digits, subtype)
        if norm:
            candidates.append((norm, res, m.group(0).strip()))

    for m in PATTERN_BARE_PLAIN.finditer(title):
        letter, digits = m.groups()
        letter = letter.upper()
        if letter != known_letter:
            continue
        norm, res = normalize_digits(letter, digits, None)
        if norm:
            candidates.append((norm, res, m.group(0).strip()))

    return candidates


def read_cif_title(cif_path):
    with open(cif_path, "r", errors="replace") as fh:
        for line in fh:
            if line.strip().startswith("_struct.title"):
                rest = line.split("_struct.title", 1)[1].strip()
                return rest.strip('"').strip("'").strip()
    return ""


def load_gene_map(annotations_csv):
    gene_map = {}
    with open(annotations_csv, newline="") as fh:
        reader = csv.DictReader(fh)
        for row in reader:
            gene = row["gene_name"]
            if gene in CLASSICAL_GENES:
                gene_map[row["pdb_id"]] = gene
    return gene_map


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--annotations", required=True)
    ap.add_argument("--cif_dir", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    gene_map = load_gene_map(args.annotations)
    os.makedirs(os.path.dirname(args.out), exist_ok=True)

    rows_out = []
    resolution_counter = Counter()
    allele_2digit_counter = Counter()

    for pdb_id, gene in sorted(gene_map.items()):
        known_letter = gene.split("-")[1]  # "HLA-A" -> "A"
        cif_path = os.path.join(args.cif_dir, f"{pdb_id.lower()}-assembly1.cif")
        title = read_cif_title(cif_path) if os.path.exists(cif_path) else ""

        candidates = extract_candidates(title, known_letter)
        real_hits = [c for c in candidates if c[1] != "conflict_gene_letter"]
        conflicts = [c for c in candidates if c[1] == "conflict_gene_letter"]

        # groups by 2-digit group (e.g.: "A*02" and "A*02:01" are the SAME
        # allele at different resolutions, not a real ambiguity)
        distinct_groups = sorted(set(c[0].split(":")[0].rstrip("?") for c in real_hits))

        if not real_hits:
            status = "no_hit"
            allele_final, resolution = "", "none"
        elif len(distinct_groups) == 1:
            status = "hit"
            # prefers the finest resolution among repeated hits of the same allele
            allele_final, resolution = real_hits[0][0], real_hits[0][1]
            for a, r, _raw in real_hits:
                if r == "4-digit":
                    allele_final, resolution = a, r
                    break
        else:
            status = "multiple_candidates"
            allele_final = "|".join(sorted(set(c[0] for c in real_hits)))
            resolution = "multiple"

        resolution_counter[resolution] += 1
        if allele_final and resolution in ("2-digit", "4-digit"):
            two_digit = allele_final.split(":")[0]
            allele_2digit_counter[two_digit] += 1

        rows_out.append({
            "pdb_id": pdb_id,
            "gene_name": gene,
            "cif_title": title,
            "status": status,
            "allele_normalized": allele_final,
            "resolution": resolution,
            "raw_matches": "; ".join(c[2] for c in real_hits),
            "conflicting_mentions": "; ".join(c[2] for c in conflicts),
        })

    with open(args.out, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows_out[0].keys()))
        writer.writeheader()
        writer.writerows(rows_out)

    total = len(rows_out)
    print(f"Total classical HLA structures processed: {total}")
    print()
    print("Distribution by resolution (match status):")
    for res, count in resolution_counter.most_common():
        print(f"  {res:20s} {count:4d}  ({count/total:.1%})")
    print()
    print(f"CSV saved to: {args.out}")
    print()
    print("Top 20 alleles (2-digit level, aggregating 4-digits by group):")
    for allele, count in allele_2digit_counter.most_common(20):
        print(f"  {allele:10s} {count:4d}")


if __name__ == "__main__":
    main()
