#!/usr/bin/env python3
"""
Fase 1 da analise de distribuicao de alelos HLA: minerar o alelo diretamente
do _struct.title dos .cif brutos (step2/pdb/1_assemblies), restrito as
estruturas classicas HLA-A/B/C/E/F/G (step9_annotations.csv).

Uso:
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

# Letra do gene classico, usada tanto para ancorar o match quanto para
# resolver notacoes sem a letra escrita (ex: "HLA*1101" -> usa a letra
# conhecida do gene_name em vez de adivinhar do texto).
GENE_LETTERS = "ABCEFG"

# Padrao 1: "HLA" (opcional "-"/" ") + letra do gene (opcional) + "*"/" " (opcional) + digitos (+ ":" + digitos opcional)
PATTERN_WITH_HLA = re.compile(
    r"HLA[\s\-]?([A-G])?\s*\*?\s*(\d{1,4})(?:\s*:\s*(\d{2,3}))?",
    re.IGNORECASE,
)

# Padrao 2: bare "LETRA*digitos(:digitos)?" sem prefixo HLA (ex: "B*4405", "B*3508")
# exige "*" para reduzir falso positivo (evita "B2M", "A2" solto fora de contexto).
PATTERN_BARE_STAR = re.compile(
    r"\b([A-G])\s*\*\s*(\d{1,4})(?:\s*:\s*(\d{2,3}))?\b",
)

# Padrao 3: bare "LETRAdd" ou "LETRAdddd" sem "*" e sem HLA, mas com word boundary
# nos dois lados, digito nao seguido de letra (evita "B2M", "G12D" de KRAS-G12D),
# e NAO precedido por "<letra>-" (evita falso positivo em nomes de antigeno tipo
# "MAGE-A10", "MAGE-A3" sendo lidos como alelo HLA-A10/A03).
PATTERN_BARE_PLAIN = re.compile(
    r"(?<!\w-)\b([A-G])(\d{2}|\d{4})\b(?![A-Za-z])",
)


def normalize_digits(gene_letter, digits, subtype):
    """Retorna (allele_normalizado, resolucao) a partir dos digitos capturados."""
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
            # grupo "00" nao existe na nomenclatura HLA -> provavel erro de
            # digitacao no titulo original (ex: "HLA-A0e" em vez de "A02").
            # Rejeita em vez de inventar um alelo.
            return None, None
        return f"{gene_letter}*{group}", "2-digit"

    if len(digits) == 3:
        # ambiguo: poderia ser 2+1 truncado ou typo. Nao resolver, so sinalizar.
        return f"{gene_letter}*{digits}?", "ambiguous_3digit"

    return None, None


def extract_candidates(title, known_letter):
    """Varre o titulo com os 3 padroes e retorna lista de (allele_norm, resolucao, raw_match)."""
    candidates = []

    for m in PATTERN_WITH_HLA.finditer(title):
        letter, digits, subtype = m.groups()
        if letter:
            letter = letter.upper()
            if letter not in GENE_LETTERS:
                continue
            if letter != known_letter:
                # titulo menciona outro gene HLA classico que nao o anotado
                # para este pdb_id -> provavelmente outra molecula mencionada
                # na mesma frase (ex: comparacao). Nao usar, mas registrar.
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

        # agrupa por grupo de 2 digitos (ex: "A*02" e "A*02:01" sao o MESMO
        # alelo em resolucoes diferentes, nao uma ambiguidade real)
        distinct_groups = sorted(set(c[0].split(":")[0].rstrip("?") for c in real_hits))

        if not real_hits:
            status = "no_hit"
            allele_final, resolution = "", "none"
        elif len(distinct_groups) == 1:
            status = "hit"
            # prefere a resolucao mais fina entre hits repetidos do mesmo alelo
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
    print(f"Total de estruturas HLA classico processadas: {total}")
    print()
    print("Distribuicao por resolucao (status do match):")
    for res, count in resolution_counter.most_common():
        print(f"  {res:20s} {count:4d}  ({count/total:.1%})")
    print()
    print(f"CSV salvo em: {args.out}")
    print()
    print("Top 20 alelos (nivel 2 digitos, agregando 4-digitos pelo grupo):")
    for allele, count in allele_2digit_counter.most_common(20):
        print(f"  {allele:10s} {count:4d}")


if __name__ == "__main__":
    main()
