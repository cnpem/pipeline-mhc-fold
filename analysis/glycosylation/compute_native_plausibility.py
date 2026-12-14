#!/usr/bin/env python3
"""
Checagem sistematica de plausibilidade biologica dos sites de N-glicosilacao
confirmados nas 127 estruturas do dataset (ver glyco_groove_results_full.csv),
usando 2 metodos independentes e objetivos -- ver native_plausibility_lib.py
pro detalhe de cada metodo e test_native_plausibility_sample.py pra validacao
numa amostra de 10 casos conhecidos (confirmado batendo com a literatura:
7MX4 -- 3 sites mutados pra Gln detectados exatamente; 1T7W -- N89K/N92T
detectados exatamente; 1ONQ -- distingue corretamente "nao resolvido"
[desmanosilacao] de "mutado" [nunca ocorreu em CD1a]).

METODO 1 (host_org_category): RCSB GraphQL, entity_src_nat/entity_src_gen
por (pdb_id, cadeia original/autor) -- native / mammalian_human /
mammalian_other / insect / bacterial / other / unknown.

METODO 2 (sequence_status): varre a sequencia CANONICA do UniProt inteira
por sequons N-X-S/T nativos (nao so os sites ja confirmados no nosso dado),
mapeia cada um pra numeracao do pipeline via alinhamento proprio
(PairwiseAligner, BLOSUM62 -- nao offset SIFTS direto, porque a cadeia MHC
e renumerada do zero em step5, ver lib) e classifica:
  native_site_observed        -- residuo e Asn no PDB E esse site esta no
                                  nosso dado confirmado (glicano modelado)
  native_site_not_resolved    -- residuo e Asn no PDB mas SEM glicano
                                  modelado (ou fora da regiao alinhada/
                                  nao modelada) -- provavelmente nativo,
                                  so sem densidade eletronica suficiente
  site_mutated_out_of_construct -- residuo NAO e Asn no PDB (Gln/Lys/Thr
                                  etc.) -- sequon nativo removido de
                                  proposito nesse construto especifico
  unknown                     -- SIFTS/UniProt falhou pra essa cadeia

Escopo: so os pares (pdb_id, attach_chain) que aparecem nos sites JA
confirmados como glicosilados no nosso dado (127 estruturas, 85 com site em
chain A + 42 com site em outra cadeia -- sem sobreposicao entre os dois
grupos). Por PDB, varre TODOS os sequons nativos do UniProt daquela mesma
cadeia (nao so os sites que ja tinhamos confirmado) -- decisao do usuario,
2026-09-17, pra capturar os casos de mutagenese/nao-resolucao documentados
na literatura mesmo quando o site nao aparece glicosilado no nosso scan.

Output: glyco_native_plausibility.csv (nesta pasta).

Uso:
    python3 compute_native_plausibility.py
"""

import csv
from collections import defaultdict
from pathlib import Path

import native_plausibility_lib as lib

ANALYSIS_DIR = Path("/home/rocio.maidana/Documents/pMHCfold/version6/analysis/glycosylation")


def load_confirmed_pairs():
    """(pdb_id, attach_chain) -> set(attach_resseq) dos sites JA confirmados."""
    confirmed = defaultdict(set)
    with open(ANALYSIS_DIR / "glyco_groove_results_full.csv") as f:
        for row in csv.DictReader(f):
            if row["site"] == "no_covalent_ASN_found":
                continue
            confirmed[(row["pdb_id"], row["attach_chain"])].add(int(row["attach_resseq"]))
    return confirmed


def main():
    confirmed = load_confirmed_pairs()
    pairs = sorted(confirmed.keys())
    print(f"{len(pairs)} pares (pdb_id, attach_chain) a processar "
          f"({len(set(p[0] for p in pairs))} estruturas unicas)")

    all_pdb_ids = sorted(set(p[0] for p in pairs))
    print("Buscando host_org via RCSB GraphQL (batch)...")
    lib.fetch_host_org_batch(all_pdb_ids)

    rows = []
    n_ok, n_no_old_chain, n_no_uniprot, n_no_seq, n_no_chain_file = 0, 0, 0, 0, 0

    for idx, (pdb_id, chain) in enumerate(pairs, 1):
        if idx % 20 == 0:
            print(f"  ... {idx}/{len(pairs)}")

        old_chain = lib.new_to_old_chain(pdb_id, chain)
        host_cat = lib.classify_host_org(pdb_id, old_chain) if old_chain else "unknown"

        if old_chain is None:
            n_no_old_chain += 1
            rows.append({
                "pdb_id": pdb_id, "chain": chain, "old_chain": "",
                "uniprot_id": "", "unp_position": "", "pipeline_resseq": "",
                "pdb_residue": "", "sequence_status": "unknown",
                "host_org_category": host_cat, "flag_anomaly": False,
            })
            continue

        uniprot_id = lib.get_uniprot_id_for_chain(pdb_id, old_chain)
        if uniprot_id is None:
            n_no_uniprot += 1
            rows.append({
                "pdb_id": pdb_id, "chain": chain, "old_chain": old_chain,
                "uniprot_id": "", "unp_position": "", "pipeline_resseq": "",
                "pdb_residue": "", "sequence_status": "unknown",
                "host_org_category": host_cat, "flag_anomaly": False,
            })
            continue

        unp_seq = lib.get_uniprot_sequence(uniprot_id)
        if unp_seq is None:
            n_no_seq += 1
            rows.append({
                "pdb_id": pdb_id, "chain": chain, "old_chain": old_chain,
                "uniprot_id": uniprot_id, "unp_position": "", "pipeline_resseq": "",
                "pdb_residue": "", "sequence_status": "unknown",
                "host_org_category": host_cat, "flag_anomaly": False,
            })
            continue

        extracted = lib.extract_chain_sequence(pdb_id, chain)
        if extracted is None:
            n_no_chain_file += 1
            rows.append({
                "pdb_id": pdb_id, "chain": chain, "old_chain": old_chain,
                "uniprot_id": uniprot_id, "unp_position": "", "pipeline_resseq": "",
                "pdb_residue": "", "sequence_status": "unknown",
                "host_org_category": host_cat, "flag_anomaly": False,
            })
            continue

        ordered_resseq, pdb_seq = extracted
        unp_to_resseq = lib.align_pdb_to_uniprot(ordered_resseq, pdb_seq, unp_seq)
        resseq_to_resname = dict(zip(ordered_resseq, pdb_seq))

        my_confirmed = confirmed.get((pdb_id, chain), set())
        sequons = lib.find_nxs_t_sequons(unp_seq)

        for unp_pos in sequons:
            resseq = unp_to_resseq.get(unp_pos)
            if resseq is None:
                status = "native_site_not_resolved"
                pdb_res = ""
            else:
                pdb_res = resseq_to_resname.get(resseq, "")
                if pdb_res == "N":
                    status = "native_site_observed" if resseq in my_confirmed else "native_site_not_resolved"
                else:
                    status = "site_mutated_out_of_construct"

            flag_anomaly = bool(host_cat == "bacterial" and status == "native_site_observed")

            rows.append({
                "pdb_id": pdb_id, "chain": chain, "old_chain": old_chain,
                "uniprot_id": uniprot_id, "unp_position": unp_pos,
                "pipeline_resseq": resseq if resseq is not None else "",
                "pdb_residue": pdb_res, "sequence_status": status,
                "host_org_category": host_cat, "flag_anomaly": flag_anomaly,
            })
        n_ok += 1

    # NOVO: manual_review_note -- preenchida a mao apos checagem manual de
    # flag_anomaly=True (ver glicosilacao memory/glycosylation_analysis_v6.md);
    # 4WO4/4X6C confirmados como artefato de metadado do RCSB (entity_src_gen
    # aplicado uniformemente num complexo ternario montado por gel filtration
    # a partir de componentes expressos separadamente), nao anomalia real.
    # Rodar este script de novo REGENERA o CSV do zero e perde essas notas --
    # reaplicar manualmente ou mover a logica pra um passo separado se isso
    # vier a acontecer com frequencia.
    for r in rows:
        r.setdefault("manual_review_note", "")

    out_path = ANALYSIS_DIR / "glyco_native_plausibility.csv"
    with open(out_path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=[
            "pdb_id", "chain", "old_chain", "uniprot_id", "unp_position",
            "pipeline_resseq", "pdb_residue", "sequence_status",
            "host_org_category", "flag_anomaly", "manual_review_note",
        ])
        w.writeheader()
        w.writerows(rows)

    print(f"\n{len(rows)} linhas -> {out_path}")
    print(f"  pares processados com sucesso: {n_ok}")
    print(f"  sem old_chain (chain_map): {n_no_old_chain}")
    print(f"  sem UniProt ID (SIFTS): {n_no_uniprot}")
    print(f"  sem sequencia UniProt: {n_no_seq}")
    print(f"  sem arquivo/cadeia no pipeline: {n_no_chain_file}")

    n_anomaly = sum(1 for r in rows if r["flag_anomaly"])
    print(f"\n  flag_anomaly=True: {n_anomaly} linhas")
    if n_anomaly:
        for r in rows:
            if r["flag_anomaly"]:
                print(f"    {r['pdb_id']} chain {r['chain']} resseq {r['pipeline_resseq']}")

    from collections import Counter
    print("\n  sequence_status counts:", Counter(r["sequence_status"] for r in rows))
    print("  host_org_category counts (por par pdb/chain):",
          Counter(lib.classify_host_org(p, lib.new_to_old_chain(p, c)) for p, c in pairs))


if __name__ == "__main__":
    main()
