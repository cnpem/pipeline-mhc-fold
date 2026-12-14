#!/usr/bin/env python3
"""Testa quanto o uso da cadeia COMPLETA (ectodominio alfa1+alfa2+alfa3,
extraida do .cif bruto do deposito original, antes do pipeline truncar
pra groove-only 1-180) reduz o empate de 4 digitos, comparado ao que
ja temos usando so o groove (1-180).

Estrategia pra achar a cadeia certa no cif bruto sem depender de log de
renomeacao: procura, entre todas as cadeias proteicas do cif, aquela cuja
sequencia CONTEM a sequencia groove ja conhecida (1-180) como substring.
"""

import csv
import warnings

warnings.filterwarnings("ignore")

from Bio.PDB import MMCIFParser
from Bio.Data.IUPACData import protein_letters_3to1

import match_sequence_vs_imgt as m

THREE_TO_ONE = {k.upper(): v for k, v in protein_letters_3to1.items()}
RAW_CIF_DIR = "../../pdb_data/filter/step2/pdb/1_assemblies"
MHC_ONLY_DIR = "../../pdb_data/filter/step9/pdb/1_mhc_only"


def extract_cif_chain_seqs(cif_path):
    parser = MMCIFParser(QUIET=True)
    structure = parser.get_structure("x", cif_path)
    seqs = {}
    for chain in structure[0]:
        seq = []
        for res in chain:
            if res.id[0] != " ":
                continue
            aa = THREE_TO_ONE.get(res.resname)
            if aa:
                seq.append(aa)
        if seq:
            seqs[chain.id] = "".join(seq)
    return seqs


def find_full_chain(pdb_id, groove_seq):
    cif_path = f"{RAW_CIF_DIR}/{pdb_id.lower()}-assembly1.cif"
    chain_seqs = extract_cif_chain_seqs(cif_path)
    candidates = [seq for seq in chain_seqs.values() if groove_seq in seq]
    if not candidates:
        return None
    return max(candidates, key=len)


def main():
    with open("output/hla_allele_distribution_4digit_final.csv", newline="") as fh:
        rows = list(csv.DictReader(fh))
    ambiguous = [r for r in rows if r["confidence"] in ("group_only_large_tie",)]
    print(f"Casos ainda ambiguos (empate grande) a testar: {len(ambiguous)}")

    import random
    random.seed(7)
    sample = random.sample(ambiguous, min(40, len(ambiguous)))

    ref_by_gene = m.load_imgt_reference("reference/hla_prot.fasta")

    results = []
    for i, row in enumerate(sample, 1):
        pdb_id = row["pdb_id"]
        gene_letter = row["gene_name"].split("-")[1]
        groove_path = f"{MHC_ONLY_DIR}/{pdb_id.lower()}_mhc_groove.pdb"
        groove_seq = m.extract_chain_sequence(groove_path, "A")

        full_seq = find_full_chain(pdb_id, groove_seq)
        if full_seq is None:
            results.append((pdb_id, len(groove_seq), None, None, None))
            continue

        refd = ref_by_gene.get(gene_letter, {})
        exact_groove = [names for s, names in refd.items() if groove_seq in s]
        exact_full = [names for s, names in refd.items() if full_seq in s]

        def n_groups(matches):
            names = [n for ns in matches for n in ns]
            return len(set(":".join(n.split(":")[:2]) for n in names))

        n_tie_groove = n_groups(exact_groove) if exact_groove else None
        n_tie_full = n_groups(exact_full) if exact_full else None

        results.append((pdb_id, len(groove_seq), len(full_seq), n_tie_groove, n_tie_full))
        print(f"[{i}/{len(sample)}] {pdb_id}: groove_len={len(groove_seq)} full_len={len(full_seq)} "
              f"tie_groove={n_tie_groove} tie_full={n_tie_full}")

    print()
    resolved_by_full = sum(1 for r in results if r[4] == 1)
    small_tie_by_full = sum(1 for r in results if r[4] is not None and 2 <= r[4] <= 5)
    still_large = sum(1 for r in results if r[4] is not None and r[4] > 5)
    no_exact_full = sum(1 for r in results if r[4] is None)
    print(f"Resolvido unico com ectodominio completo: {resolved_by_full}")
    print(f"Empate pequeno (2-5) com ectodominio completo: {small_tie_by_full}")
    print(f"Ainda empate grande mesmo com ectodominio completo: {still_large}")
    print(f"Sem match exato nem com ectodominio completo: {no_exact_full}")
    print(f"Total testado: {len(results)}")


if __name__ == "__main__":
    main()
