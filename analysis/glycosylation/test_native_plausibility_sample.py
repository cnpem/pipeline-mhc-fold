#!/usr/bin/env python3
"""
Teste de validacao (amostra de 10 casos) pro Metodo 1 (host_org via RCSB
GraphQL) e Metodo 2 (sequence_status via SIFTS+UniProt+alinhamento),
ANTES de escalar pras 127 estruturas -- ver native_plausibility_lib.py.

Amostra escolhida pra cobrir os casos ja documentados manualmente em
analise_por_estrutura.md:
  7QPD (HLA-A, native, site nativo observado)
  9RCV (HLA-B, native)
  8ISN (HLA-A, insect/Sf9)
  2H26 (CD1b, mammalian_other)
  7MX4 (CD1c, JBC 2021 -- Asn52/57/128 mutados pra Gln, Asn20/241 intactos)
  1T7W (ZAG recombinante, Delker et al 2004 -- N89K/N92T)
  1ZAG (ZAG nativo de soro, 3 sites nativos observados)
  1ONQ (CD1a, Zajonc 2003 -- desmanosilacao, NAO mutagenese)
  6D7G (HLA Class Ia SC, glicano fora da cadeia A -- testa pathway nao-MHC)
  9OHT (CD1c, Nat Commun 2025 -- glicosilacao nao mencionada no artigo)
"""

import csv
from pathlib import Path
from collections import defaultdict

import native_plausibility_lib as lib

ANALYSIS_DIR = Path("/home/rocio.maidana/Documents/pMHCfold/version6/analysis/glycosylation")

SAMPLE = ["7QPD", "9RCV", "8ISN", "2H26", "7MX4", "1T7W", "1ZAG", "1ONQ", "6D7G", "9OHT"]

# (pdb_id, attach_chain) -> [attach_resseq, ...] -- dos sites JA confirmados
# no nosso dado (glyco_groove_results_full.csv, valid rows)
confirmed = defaultdict(set)
with open(ANALYSIS_DIR / "glyco_groove_results_full.csv") as f:
    for row in csv.DictReader(f):
        if row["site"] == "no_covalent_ASN_found":
            continue
        if row["pdb_id"] not in SAMPLE:
            continue
        confirmed[(row["pdb_id"], row["attach_chain"])].add(int(row["attach_resseq"]))

pairs = sorted(confirmed.keys())
print("Pares (pdb_id, attach_chain) na amostra:")
for p in pairs:
    print(" ", p, sorted(confirmed[p]))
print()

# ----------------------------------------------------------------------
# Metodo 1: host_org
# ----------------------------------------------------------------------
print("=" * 70)
print("METODO 1 -- host_org_category")
print("=" * 70)
lib.fetch_host_org_batch(SAMPLE)
for pdb_id, chain in pairs:
    old_chain = lib.new_to_old_chain(pdb_id, chain)
    cat = lib.classify_host_org(pdb_id, old_chain)
    print(f"  {pdb_id} chain {chain} (old={old_chain}) -> {cat}")

# ----------------------------------------------------------------------
# Metodo 2: sequence_status
# ----------------------------------------------------------------------
print()
print("=" * 70)
print("METODO 2 -- sequence_status (varredura completa de sequons N-X-S/T)")
print("=" * 70)

for pdb_id, chain in pairs:
    old_chain = lib.new_to_old_chain(pdb_id, chain)
    print(f"\n--- {pdb_id} chain {chain} (old={old_chain}) ---")
    if old_chain is None:
        print("  sem old_chain no chain_map -- unknown")
        continue

    uniprot_id = lib.get_uniprot_id_for_chain(pdb_id, old_chain)
    if uniprot_id is None:
        print("  sem UniProt ID via SIFTS -- unknown")
        continue
    print(f"  uniprot_id = {uniprot_id}")

    unp_seq = lib.get_uniprot_sequence(uniprot_id)
    if unp_seq is None:
        print("  falha ao buscar sequencia UniProt -- unknown")
        continue

    extracted = lib.extract_chain_sequence(pdb_id, chain)
    if extracted is None:
        print(f"  cadeia {chain} nao encontrada no PDB do pipeline -- unknown")
        continue
    ordered_resseq, pdb_seq = extracted

    unp_to_resseq = lib.align_pdb_to_uniprot(ordered_resseq, pdb_seq, unp_seq)
    resseq_to_resname = dict(zip(ordered_resseq, pdb_seq))

    sequons = lib.find_nxs_t_sequons(unp_seq)
    print(f"  {len(sequons)} sequons N-X-S/T nativos no UniProt")

    my_confirmed = confirmed.get((pdb_id, chain), set())

    for unp_pos in sequons:
        resseq = unp_to_resseq.get(unp_pos)
        if resseq is None:
            status = "native_site_not_resolved (fora da regiao alinhada/nao modelado)"
        else:
            pdb_res = resseq_to_resname.get(resseq, "?")
            if pdb_res == "N":
                if resseq in my_confirmed:
                    status = "native_site_observed"
                else:
                    status = "native_site_not_resolved"
            else:
                status = f"site_mutated_out_of_construct (pdb={pdb_res})"
        print(f"    UniProt N{unp_pos} -> pipeline resseq {resseq}: {status}")
