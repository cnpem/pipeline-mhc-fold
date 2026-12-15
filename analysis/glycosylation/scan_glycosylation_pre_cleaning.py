#!/usr/bin/env python3
"""
PRE-CLEANING glycosylation scan (before step6 removes the sugar
blacklist) across all 1269 structures of step5/pdb/1_mhc_configured/.

For each glycan residue (NAG, NDG, MAN, BMA, GLC, BGC, FUC), finds the
real covalent N-glycosidic bond: glycan atom at <=2.0A from the ND2 of
an ASN (any chain of the structure -- can be the MHC/A chain or an
accessory/binder/TCR chain). Only the ROOT sugar of each glycan tree
bonds directly to the ASN (chemical rule: every N-glycan starts with a
GlcNAc); the other sugars of the same tree (NAG:2, BMA, MAN, FUC...) bond
to each other, not to the protein -- which is why they end up with no
"attach" in the output.

Does manual fixed-column parsing (not Biopython) because ~14 structures
in the dataset have a 5-letter CCD code (e.g.: A1CDL) that breaks
Biopython's fixed parser on HETATM lines unrelated to the glycan -- see
the corresponding gotcha in the project's CLAUDE.md.

Outputs (in this folder):
  glyco_groove_results_full.csv   -- 1 row per glycan residue (root
                                      OR extension), classified by site
                                      relative to helix1/helix2 (only when
                                      the anchoring is confirmed on chain A)
  glyco_trees.csv                 -- 1 row per confirmed root sugar,
                                      with the composition (resnames) of the
                                      whole glycan tree of that chain
  gene_totals.json                -- number of structures in the dataset per
                                      base gene (suffixes _SC/_trimer/_chimera
                                      removed)
  glyco_all_with_gene_chainA.csv  -- only the confirmed roots anchored on
                                      chain A (MHC), with the gene of the
                                      pdb_id (input of map_glyco_to_representatives.py)

Usage:
    python3 scan_glycosylation_pre_cleaning.py
"""

import csv
import json
import math
import os
import re
from collections import Counter, defaultdict

STEP5_DIR = os.environ.get("STEP5_DIR", "/home/rocio.maidana/Documents/pMHCfold/version6/pdb_data/filter/step5/pdb/1_mhc_configured")
HELIX_CSV = os.environ.get("HELIX_CSV", "/home/rocio.maidana/Documents/pMHCfold/version6/analysis/helices/current/pdb_helix_info_alignment_based.csv")
ANNOT_CSV = os.environ.get("ANNOT_CSV", "/home/rocio.maidana/Documents/pMHCfold/version6/pdb_data/filter/step9/pdb/step9_annotations.csv")

OUT_DIR = os.environ.get("OUT_DIR", "/home/rocio.maidana/Documents/pMHCfold/version6/analysis/glycosylation")

GLYCO = {"MAN", "BMA", "GLC", "BGC", "FUC", "NAG", "NDG"}

# NEW: the step9 (1_mhc_only) numbering is the one the helices CSV uses; the
# scan reads step5, whose numbering differs (step6 trims and step8 remodels loops).
STEP9_DIR = os.environ.get("STEP9_DIR", "/home/rocio.maidana/Documents/pMHCfold/version6/pdb_data/filter/step9/pdb/1_mhc_only")
OUTSIDE_DOMAIN = "outside_trimmed_domain"


# ----------------------------------------------------------------------
# 1. Pre-cleaning scan: sugar -> anchoring ASN (covalent, <=2.0A)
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


# NEW: maps resseq of chain A of step5 -> resseq of chain A of step9 via
# local sequence alignment (BLOSUM62). Returns None if the residue has no
# counterpart (outside the trimmed domain) or if the mapped residue is not ASN.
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
        # NEW: step5 -> step9 map, computed only if some chain A ASN is an anchor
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
                    # NEW: converts to step9 numbering before classifying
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
# 2. Reconstruction of the glycan trees: (pdb_id, glycan_chain) -> composition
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
# 3. Gene per structure (base gene, _SC/_trimer/_chimera suffixes removed)
#    + total number of structures per base gene (frequency denominator)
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

    print("Scanning step5 (pre-cleaning) for glycan residues...")
    scan_rows = scan_all_structures(helix_ranges)
    print(f"  {len(scan_rows)} glycan residues in "
          f"{len(set(r['pdb_id'] for r in scan_rows))} structures")

    out_full = os.path.join(OUT_DIR, "glyco_groove_results_full.csv")
    with open(out_full, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=[
            "pdb_id", "glycan_resname", "glycan_chain", "glycan_resseq",
            "attach_chain", "attach_resseq", "attach_resseq_step5", "attach_dist", "site",
        ])
        w.writeheader()
        w.writerows(scan_rows)
    print(f"  -> {out_full}")

    print("Reconstructing glycan trees...")
    tree_rows = build_trees(scan_rows)
    out_trees = os.path.join(OUT_DIR, "glyco_trees.csv")
    with open(out_trees, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=[
            "pdb_id", "glycan_chain", "attach_chain", "attach_resseq",
            "composition", "n_sugars",
        ])
        w.writeheader()
        w.writerows(tree_rows)
    print(f"  {len(tree_rows)} trees with a confirmed root -> {out_trees}")

    print("Loading gene per structure + totals per gene...")
    pdb_basegene, gene_totals = load_gene_maps()
    out_totals = os.path.join(OUT_DIR, "gene_totals.json")
    json.dump(dict(gene_totals), open(out_totals, "w"), indent=2)
    print(f"  {len(gene_totals)} genes -> {out_totals}")

    print("Filtering confirmed roots on chain A (MHC) + joining gene...")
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
    print(f"  {len(chainA_rows)} roots on chain A "
          f"({len(set(r['pdb_id'] for r in chainA_rows))} structures) -> {out_chainA}")

    print("\nDONE. Next step: map_glyco_to_representatives.py")


if __name__ == "__main__":
    main()
