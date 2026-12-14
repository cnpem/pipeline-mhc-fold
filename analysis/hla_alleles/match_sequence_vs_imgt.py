#!/usr/bin/env python3
"""
Fase 2 da analise de distribuicao de alelos HLA: para as estruturas sem
alelo recuperavel do titulo do PDB (fase 1, status=no_hit), tenta
identificar o alelo por comparacao de sequencia contra a base IMGT/HLA
(hla_prot.fasta, baixada de https://raw.githubusercontent.com/ANHIG/IMGTHLA).

Estrategia (em 2 passos, do mais barato/confiavel pro mais caro):
  1. Match exato: a sequencia da cadeia A (step9/pdb/1_mhc_only, groove,
     numeracao de proteina madura comecando em 1) e testada como SUBSTRING
     literal de cada sequencia de referencia do mesmo gene (ja deduplicada
     por sequencia identica). Isso cobre estruturas naturais (nao
     engenheiradas) e lida automaticamente com o peptideo sinal (~24
     residuos) e com a regiao alpha3/TM/citoplasmatica que a estrutura
     cristalizada nao tem, sem precisar alinhar nada.
  2. Para o que nao bateu exato: alinhamento local (Bio.Align.PairwiseAligner,
     BLOSUM62) contra as referencias do mesmo gene, pra achar o candidato
     mais proximo. Reporta % identidade sobre a regiao alinhada e o numero
     de mismatches -- NAO assume que e o alelo real quando a identidade for
     baixa (ex: construto mutado/engenheirado para estabilidade), so marca
     como "closest match" com a metrica pra decisao humana.

Empates (varios alelos com sequencia identica na regiao cristalizada) sao
reportados como lista, nao resolvidos arbitrariamente para um unico alelo.
"""

import argparse
import csv
import os
import re
import warnings
from collections import defaultdict

warnings.filterwarnings("ignore")

from Bio.PDB import PDBParser
from Bio.Data.IUPACData import protein_letters_3to1
from Bio.Align import PairwiseAligner, substitution_matrices

THREE_TO_ONE = {k.upper(): v for k, v in protein_letters_3to1.items()}
CLASSICAL_GENES = {"A", "B", "C", "E", "F", "G"}


def extract_chain_sequence(pdb_path, chain_id="A"):
    parser = PDBParser(QUIET=True)
    structure = parser.get_structure("x", pdb_path)
    chain = structure[0][chain_id]
    seq = []
    for res in chain:
        if res.id[0] != " ":
            continue  # pula HETATM/agua
        aa = THREE_TO_ONE.get(res.resname)
        if aa is None:
            continue
        seq.append(aa)
    return "".join(seq)


def load_imgt_reference(fasta_path):
    """Retorna dict: gene_letter -> dict(sequencia_unica -> [lista de alelos])."""
    by_gene = defaultdict(lambda: defaultdict(list))
    name, seq_lines = None, []

    def flush():
        if name is None:
            return
        seq = "".join(seq_lines)
        m = re.match(r"([A-Z0-9]+)\*", name)
        if not m:
            return
        gene = m.group(1)
        if gene not in CLASSICAL_GENES:
            return
        by_gene[gene][seq].append(name)

    with open(fasta_path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                flush()
                # header: ">HLA:HLA00001 A*01:01:01:01 365 bp"
                parts = line[1:].split()
                name = parts[1] if len(parts) > 1 else parts[0]
                seq_lines = []
            else:
                seq_lines.append(line.strip())
        flush()
    return by_gene


def shorten_allele_list(names, max_show=6):
    short = sorted(set(n for n in names))
    if len(short) > max_show:
        return ", ".join(short[:max_show]) + f", ... (+{len(short) - max_show})"
    return ", ".join(short)


def two_digit_groups(names):
    groups = set()
    for n in names:
        # "A*01:01:01:01" -> "A*01"
        parts = n.split(":")
        groups.add(parts[0])
    return sorted(groups)


def best_alignment_match(query_seq, ref_dict, aligner):
    """ref_dict: sequencia_unica -> [alelos]. Retorna lista de
    (identidade, n_mismatches_na_regiao_alinhada, seq_ref, alelos) dos
    melhores candidatos (empatados no score maximo)."""
    best_score = None
    best = []
    for ref_seq, allele_names in ref_dict.items():
        aln = aligner.align(query_seq, ref_seq)[0]
        score = aln.score
        if best_score is None or score > best_score:
            best_score = score
            best = [(aln, ref_seq, allele_names)]
        elif score == best_score:
            best.append((aln, ref_seq, allele_names))

    results = []
    for aln, ref_seq, allele_names in best:
        q_aligned, r_aligned = aln[0], aln[1]
        matches = sum(1 for a, b in zip(q_aligned, r_aligned) if a == b and a != "-")
        aligned_len = sum(1 for a, b in zip(q_aligned, r_aligned) if a != "-" and b != "-")
        identity = matches / aligned_len if aligned_len else 0.0
        mismatches = aligned_len - matches
        results.append((identity, mismatches, aligned_len, ref_seq, allele_names))
    return results


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--title_csv", required=True, help="CSV da fase 1 (allele_from_title.csv)")
    ap.add_argument("--mhc_only_dir", required=True)
    ap.add_argument("--imgt_fasta", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--only_status", default="no_hit",
                     help="status da fase 1 a reprocessar (default: no_hit)")
    args = ap.parse_args()

    with open(args.title_csv, newline="") as fh:
        rows = list(csv.DictReader(fh))
    targets = [r for r in rows if r["status"] == args.only_status]
    print(f"Estruturas a reprocessar (status={args.only_status}): {len(targets)}")

    print("Carregando base IMGT/HLA...")
    ref_by_gene = load_imgt_reference(args.imgt_fasta)
    for gene, seqs in ref_by_gene.items():
        n_alleles = sum(len(v) for v in seqs.values())
        print(f"  {gene}: {len(seqs)} sequencias unicas ({n_alleles} alelos)")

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
        pdb_path = os.path.join(args.mhc_only_dir, f"{pdb_id.lower()}_mhc_groove.pdb")

        if not os.path.exists(pdb_path):
            out_rows.append({
                "pdb_id": pdb_id, "gene_name": row["gene_name"], "match_type": "no_structure_file",
                "query_seq": "", "query_len": 0, "identity": "", "mismatches": "",
                "candidate_alleles": "", "candidate_groups_2digit": "",
            })
            n_fail += 1
            continue

        query_seq = extract_chain_sequence(pdb_path, "A")
        ref_dict = ref_by_gene.get(gene_letter, {})

        exact_matches = [names for seq, names in ref_dict.items() if query_seq and query_seq in seq]
        if exact_matches:
            all_names = [n for names in exact_matches for n in names]
            out_rows.append({
                "pdb_id": pdb_id, "gene_name": row["gene_name"], "match_type": "exact",
                "query_seq": query_seq, "query_len": len(query_seq),
                "identity": "1.000", "mismatches": "0",
                "candidate_alleles": shorten_allele_list(all_names),
                "candidate_groups_2digit": "|".join(two_digit_groups(all_names)),
            })
            n_exact += 1
            print(f"[{i}/{len(targets)}] {pdb_id}: EXACT -> {'|'.join(two_digit_groups(all_names))}")
            continue

        if not query_seq or not ref_dict:
            out_rows.append({
                "pdb_id": pdb_id, "gene_name": row["gene_name"], "match_type": "no_query_or_ref",
                "query_seq": query_seq, "query_len": len(query_seq),
                "identity": "", "mismatches": "", "candidate_alleles": "", "candidate_groups_2digit": "",
            })
            n_fail += 1
            continue

        best = best_alignment_match(query_seq, ref_dict, aligner)
        all_names = [n for _id, _mm, _al, _seq, names in best for n in names]
        identity = best[0][0]
        mismatches = best[0][1]
        out_rows.append({
            "pdb_id": pdb_id, "gene_name": row["gene_name"], "match_type": "closest",
            "query_seq": query_seq, "query_len": len(query_seq),
            "identity": f"{identity:.3f}", "mismatches": str(mismatches),
            "candidate_alleles": shorten_allele_list(all_names),
            "candidate_groups_2digit": "|".join(two_digit_groups(all_names)),
        })
        n_closest += 1
        print(f"[{i}/{len(targets)}] {pdb_id}: CLOSEST id={identity:.1%} mm={mismatches} -> {'|'.join(two_digit_groups(all_names))}")

    os.makedirs(os.path.dirname(args.out), exist_ok=True)
    with open(args.out, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(out_rows[0].keys()))
        writer.writeheader()
        writer.writerows(out_rows)

    print()
    print(f"exact={n_exact}  closest={n_closest}  fail={n_fail}  total={len(targets)}")
    print(f"CSV salvo em: {args.out}")


if __name__ == "__main__":
    main()
