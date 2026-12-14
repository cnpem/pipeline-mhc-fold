#!/usr/bin/env python3
"""
Scan de glicosilacao PRE-LIMPEZA (antes do step6 remover a blacklist de
acucares) em todas as 1269 estruturas de step5/pdb/1_mhc_configured/.

Para cada residuo de glicano (NAG, NDG, MAN, BMA, GLC, BGC, FUC), acha a
ligacao N-glicosidica covalente real: atomo do glicano a <=2.0A do ND2 de
uma ASN (qualquer cadeia da estrutura -- pode ser a cadeia MHC/A ou uma
cadeia acessoria/binder/TCR). So o acucar RAIZ de cada arvore de glicano
se liga direto na ASN (regra quimica: todo N-glicano comeca com um GlcNAc);
os demais acucares da mesma arvore (NAG:2, BMA, MAN, FUC...) se ligam uns
aos outros, nao a proteina -- por isso ficam sem "attach" na saida.

Faz parse manual por coluna fixa (nao Biopython) porque ~14 estruturas do
dataset tem codigo CCD de 5 letras (ex: A1CDL) que quebra o parser fixo do
Biopython em linhas HETATM nao relacionadas ao glicano -- ver gotcha
correspondente no CLAUDE.md do projeto.

Saidas (nesta pasta):
  glyco_groove_results_full.csv   -- 1 linha por residuo de glicano (raiz
                                      OU extensao), classificado por site
                                      relativo a helix1/helix2 (so quando
                                      a ancoragem confirmada e na cadeia A)
  glyco_trees.csv                 -- 1 linha por acucar-raiz confirmado,
                                      com a composicao (resnames) de toda
                                      a arvore de glicano daquela cadeia
  gene_totals.json                -- n de estruturas no dataset por gene
                                      base (sufixos _SC/_trimer/_chimera
                                      removidos)
  glyco_all_with_gene_chainA.csv  -- so as raizes confirmadas ancoradas na
                                      cadeia A (MHC), com o gene do pdb_id
                                      (input do map_glyco_to_representatives.py)

Uso:
    python3 scan_glycosylation_pre_cleaning.py
"""

import csv
import json
import math
import os
import re
from collections import Counter, defaultdict

STEP5_DIR = "/home/rocio.maidana/Documents/pMHCfold/version6/pdb_data/filter/step5/pdb/1_mhc_configured"
HELIX_CSV = "/home/rocio.maidana/Documents/pMHCfold/version6/analysis/helices/current/pdb_helix_info_alignment_based.csv"
ANNOT_CSV = "/home/rocio.maidana/Documents/pMHCfold/version6/pdb_data/filter/step9/pdb/step9_annotations.csv"

OUT_DIR = "/home/rocio.maidana/Documents/pMHCfold/version6/analysis/glycosylation"

GLYCO = {"MAN", "BMA", "GLC", "BGC", "FUC", "NAG", "NDG"}

# NOVO: numeracao do step9 (1_mhc_only) e a que o CSV de helices usa; o scan
# le o step5, cuja numeracao difere (step6 recorta e step8 remodela loops).
STEP9_DIR = "/home/rocio.maidana/Documents/pMHCfold/version6/pdb_data/filter/step9/pdb/1_mhc_only"
OUTSIDE_DOMAIN = "outside_trimmed_domain"


# ----------------------------------------------------------------------
# 1. Scan pre-limpeza: acucar -> ASN de ancoragem (covalente, <=2.0A)
# ----------------------------------------------------------------------

def parse_line(line):
    rec = line[0:6].strip()
    if rec not in ("ATOM", "HETATM"):
        return None
    atom_name = line[12:16].strip()
    resname = line[17:20].strip()
    chain = line[21]
    try:
        resseq = int(line[22:26])
    except ValueError:
        return None
    try:
        x = float(line[30:38]); y = float(line[38:46]); z = float(line[46:54])
    except ValueError:
        return None
    return rec, atom_name, resname, chain, resseq, (x, y, z)


def dist(a, b):
    return math.sqrt(sum((a[i] - b[i]) ** 2 for i in range(3)))


# NOVO: mapeia resseq da cadeia A do step5 -> resseq da cadeia A do step9 por
# alinhamento local de sequencia (BLOSUM62). Devolve None se o residuo nao tem
# correspondente (fora do dominio recortado) ou se o residuo mapeado nao e ASN.
_AA3 = {"ALA":"A","ARG":"R","ASN":"N","ASP":"D","CYS":"C","GLN":"Q","GLU":"E","GLY":"G","HIS":"H","ILE":"I",
        "LEU":"L","LYS":"K","MET":"M","PHE":"F","PRO":"P","SER":"S","THR":"T","TRP":"W","TYR":"Y","VAL":"V",
        "MSE":"M"}


def chain_a_residues(path):
    out = []
    with open(path) as f:
        for line in f:
            if line.startswith("ATOM") and line[12:16].strip() == "CA" and line[21] == "A":
                out.append((int(line[22:26]), line[17:20].strip()))
    return out


def build_step5_to_step9_map(step5_path, step9_path):
    from Bio import Align
    a = chain_a_residues(step5_path)
    if not os.path.exists(step9_path):
        return {}
    b = chain_a_residues(step9_path)
    al = Align.PairwiseAligner()
    al.mode = "local"
    al.substitution_matrix = Align.substitution_matrices.load("BLOSUM62")
    al.open_gap_score = -10
    al.extend_gap_score = -1
    sa = "".join(_AA3.get(t, "X") for _, t in a)
    sb = "".join(_AA3.get(t, "X") for _, t in b)
    aln = al.align(sa, sb)[0]
    mapping = {}
    for (s1, e1), (s2, e2) in zip(*aln.aligned):
        for k in range(e1 - s1):
            i, j = s1 + k, s2 + k
            if a[i][1] == b[j][1]:
                mapping[a[i][0]] = b[j][0]
    return mapping


def load_helix_ranges():
    helix_ranges = {}
    with open(HELIX_CSV) as f:
        for row in csv.DictReader(f):
            if row["status"] != "OK":
                continue
            pdbid = row["file"].split("_")[0].lower()
            helix_ranges[pdbid] = {
                "h1": (int(row["helix1_start"]), int(row["helix1_end"])),
                "h2": (int(row["helix2_start"]), int(row["helix2_end"])),
            }
    return helix_ranges


def scan_all_structures(helix_ranges):
    files = sorted(f for f in os.listdir(STEP5_DIR) if f.endswith(".pdb"))
    results = []

    for fname in files:
        pdbid = fname.split("_")[0].lower()
        path = os.path.join(STEP5_DIR, fname)
        glyco_atoms = {}   # (chain, resseq, resname) -> [coords]
        asn_nd2 = []        # (chain, resseq, coord)

        with open(path) as f:
            for line in f:
                p = parse_line(line)
                if p is None:
                    continue
                rec, atom_name, resname, chain, resseq, coord = p
                if rec == "HETATM" and resname in GLYCO:
                    glyco_atoms.setdefault((chain, resseq, resname), []).append(coord)
                if rec == "ATOM" and resname == "ASN" and atom_name == "ND2":
                    asn_nd2.append((chain, resseq, coord))

        if not glyco_atoms:
            continue

        hr = helix_ranges.get(pdbid)
        # NOVO: mapa step5 -> step9, calculado so se alguma ASN de cadeia A for ancora
        s5_to_s9 = None

        for (chain, resseq, resname), coords in glyco_atoms.items():
            best = None
            for aid, aresseq, acoord in asn_nd2:
                for c in coords:
                    d = dist(c, acoord)
                    if best is None or d < best[0]:
                        best = (d, aid, aresseq)

            site = "no_covalent_ASN_found"
            attach_chain = attach_resseq = attach_dist = None
            attach_resseq_step5 = None
            if best and best[0] < 2.0:
                attach_dist, attach_chain, attach_resseq = best
                attach_resseq_step5 = attach_resseq
                if attach_chain == "A":
                    # NOVO: converte pra numeracao do step9 antes de classificar
                    if s5_to_s9 is None:
                        s5_to_s9 = build_step5_to_step9_map(
                            path, os.path.join(STEP9_DIR, f"{pdbid}_mhc_groove.pdb"))
                    attach_resseq = s5_to_s9.get(attach_resseq_step5)
                if attach_chain == "A" and attach_resseq is None:
                    site = OUTSIDE_DOMAIN
                elif hr:
                    h1s, h1e = hr["h1"]
                    h2s, h2e = hr["h2"]
                    if attach_chain == "A" and h1s <= attach_resseq <= h1e:
                        site = "helix1(alpha1)"
                    elif attach_chain == "A" and h2s <= attach_resseq <= h2e:
                        site = "helix2(alpha2)"
                    else:
                        site = "outside_groove_helices"
                else:
                    site = "no_helix_data"

            results.append({
                "pdb_id": pdbid.upper(),
                "glycan_resname": resname,
                "glycan_chain": chain,
                "glycan_resseq": resseq,
                "attach_chain": attach_chain,
                "attach_resseq": attach_resseq,
                "attach_resseq_step5": attach_resseq_step5,
                "attach_dist": round(attach_dist, 2) if attach_dist else None,
                "site": site,
            })

    return results


# ----------------------------------------------------------------------
# 2. Reconstrucao das arvores de glicano: (pdb_id, glycan_chain) -> composicao
# ----------------------------------------------------------------------

def build_trees(scan_rows):
    trees = defaultdict(list)
    for r in scan_rows:
        trees[(r["pdb_id"], r["glycan_chain"])].append(r)

    tree_rows = []
    for (pdbid, chain), members in trees.items():
        roots = [m for m in members if m["attach_chain"] and m["site"] != OUTSIDE_DOMAIN]
        if not roots:
            continue
        for root in roots:
            composition = sorted(set(m["glycan_resname"] for m in members))
            tree_rows.append({
                "pdb_id": pdbid,
                "glycan_chain": chain,
                "attach_chain": root["attach_chain"],
                "attach_resseq": root["attach_resseq"],
                "composition": "|".join(composition),
                "n_sugars": len(members),
            })
    return tree_rows


# ----------------------------------------------------------------------
# 3. Gene por estrutura (base gene, sufixos _SC/_trimer/_chimera removidos)
#    + total de estruturas por gene base (denominador de frequencia)
# ----------------------------------------------------------------------

def base_gene(g):
    return re.sub(r"(_SC|_trimer|_chimera)$", "", g, flags=re.I)


def load_gene_maps():
    pdb_basegene = {}
    with open(ANNOT_CSV) as f:
        for row in csv.DictReader(f):
            gn = row["gene_name"]
            if not gn:
                continue
            pdb_basegene[row["pdb_id"].upper()] = base_gene(gn)
    gene_totals = Counter(pdb_basegene.values())
    return pdb_basegene, gene_totals


# ----------------------------------------------------------------------
# main
# ----------------------------------------------------------------------

def main():
    helix_ranges = load_helix_ranges()

    print("Escaneando step5 (pre-limpeza) por residuos de glicano...")
    scan_rows = scan_all_structures(helix_ranges)
    print(f"  {len(scan_rows)} residuos de glicano em "
          f"{len(set(r['pdb_id'] for r in scan_rows))} estruturas")

    out_full = os.path.join(OUT_DIR, "glyco_groove_results_full.csv")
    with open(out_full, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=[
            "pdb_id", "glycan_resname", "glycan_chain", "glycan_resseq",
            "attach_chain", "attach_resseq", "attach_resseq_step5", "attach_dist", "site",
        ])
        w.writeheader()
        w.writerows(scan_rows)
    print(f"  -> {out_full}")

    print("Reconstruindo arvores de glicano...")
    tree_rows = build_trees(scan_rows)
    out_trees = os.path.join(OUT_DIR, "glyco_trees.csv")
    with open(out_trees, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=[
            "pdb_id", "glycan_chain", "attach_chain", "attach_resseq",
            "composition", "n_sugars",
        ])
        w.writeheader()
        w.writerows(tree_rows)
    print(f"  {len(tree_rows)} arvores com raiz confirmada -> {out_trees}")

    print("Carregando gene por estrutura + totais por gene...")
    pdb_basegene, gene_totals = load_gene_maps()
    out_totals = os.path.join(OUT_DIR, "gene_totals.json")
    json.dump(dict(gene_totals), open(out_totals, "w"), indent=2)
    print(f"  {len(gene_totals)} genes -> {out_totals}")

    print("Filtrando raizes confirmadas na cadeia A (MHC) + juntando gene...")
    chainA_rows = []
    for r in scan_rows:
        if r["attach_chain"] != "A" or r["site"] == OUTSIDE_DOMAIN:
            continue
        gene = pdb_basegene.get(r["pdb_id"], "UNKNOWN")
        row = dict(r)
        row["gene"] = gene
        chainA_rows.append(row)

    out_chainA = os.path.join(OUT_DIR, "glyco_all_with_gene_chainA.csv")
    with open(out_chainA, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=[
            "pdb_id", "glycan_resname", "glycan_chain", "glycan_resseq",
            "attach_chain", "attach_resseq", "attach_resseq_step5", "attach_dist", "site", "gene",
        ])
        w.writeheader()
        w.writerows(chainA_rows)
    print(f"  {len(chainA_rows)} raizes na cadeia A "
          f"({len(set(r['pdb_id'] for r in chainA_rows))} estruturas) -> {out_chainA}")

    print("\nDONE. Proximo passo: map_glyco_to_representatives.py")


if __name__ == "__main__":
    main()
