import csv, os, re, subprocess, sys, json
from pathlib import Path
from collections import defaultdict, Counter

HELICES_CURRENT_DIR = os.environ.get("HELICES_CURRENT_DIR", "/home/rocio.maidana/Documents/pMHCfold/version6/analysis/helices/current")
sys.path.insert(0, HELICES_CURRENT_DIR)
from get_mhc_helices_alignment_based import (
    get_chain_residues, run_tmalign, parse_tmalign_output, build_residue_correspondence
)

TMALIGN = os.environ.get("TMALIGN_EXEC", "/home/rocio.maidana/programas/TMalign")
MHC_ONLY_DIR = Path(os.environ.get("MHC_ONLY_DIR", "/home/rocio.maidana/Documents/pMHCfold/version6/pdb_data/filter/step9/pdb/1_mhc_only"))

SCRATCH = Path(os.environ.get("ANALYSIS_DIR", "/home/rocio.maidana/Documents/pMHCfold/version6/analysis/glycosylation"))

# ---- load glycan rows with gene ----
rows = list(csv.DictReader(open(SCRATCH / "glyco_all_with_gene_chainA.csv")))
genes_present = sorted(set(r["gene"] for r in rows))
print("genes present:", genes_present)

# ---- reference per gene: the GLYCOSYLATED structure itself with the most
# confirmed sites (user decision, 2026-09-15) -- no longer the top1-TM-score
# from representatives/top1_representatives_tm_score.csv. Ties broken by
# alphabetical order of the pdb_id (deterministic). The structure itself is
# opened from step9/pdb/1_mhc_only (post-cleaning, without the physical
# glycan -- used only for the numbering/fold for TMalign and for the
# render; the color comes from the aggregated CSV, not from the glycan
# atoms in the PDB).
gene_site_counts = defaultdict(Counter)
for r in rows:
    gene_site_counts[r["gene"]][r["pdb_id"]] += 1

gene_rep = {}
for gene, counts in gene_site_counts.items():
    best_n = max(counts.values())
    candidates = sorted(pdb for pdb, n in counts.items() if n == best_n)
    gene_rep[gene] = candidates[0]

print("gene->rep (glycosylated structure with the most sites) map:", gene_rep)
json.dump(gene_rep, open(SCRATCH / "gene_rep_glyco.json", "w"), indent=2)

gene_totals = json.load(open(SCRATCH / "gene_totals.json"))

results = []  # gene, rep_pdb, ref_resnum, pdb_id, glycan_resname, target_resnum, tm_score

for gene in genes_present:
    rep_pdb = gene_rep.get(gene)
    if rep_pdb is None:
        print(f"WARN: no representative found for gene {gene}, skipping")
        continue
    ref_path = MHC_ONLY_DIR / f"{rep_pdb.lower()}_mhc_groove.pdb"
    if not ref_path.exists():
        print(f"WARN: ref pdb file missing for {gene} -> {rep_pdb}: {ref_path}")
        continue
    ref_residues = get_chain_residues(ref_path)

    gene_rows = [r for r in rows if r["gene"] == gene]
    for r in gene_rows:
        pdbid = r["pdb_id"].lower()
        target_resnum = int(r["attach_resseq"])
        if pdbid == rep_pdb.lower():
            # identity mapping
            results.append({
                "gene": gene, "rep_pdb": rep_pdb, "ref_resnum": target_resnum,
                "pdb_id": r["pdb_id"], "glycan_resname": r["glycan_resname"],
                "target_resnum": target_resnum, "tm_score": 1.0,
            })
            continue
        target_path = MHC_ONLY_DIR / f"{pdbid}_mhc_groove.pdb"
        if not target_path.exists():
            print(f"WARN: target mhc_only missing for {r['pdb_id']}")
            continue
        target_residues = get_chain_residues(target_path)
        stdout = run_tmalign(TMALIGN, target_path, ref_path)
        parsed = parse_tmalign_output(stdout)
        if parsed is None:
            print(f"WARN: TMalign parse failed for {r['pdb_id']} vs {rep_pdb}")
            continue
        pairs = build_residue_correspondence(parsed["seq1"], parsed["seq2"], target_residues, ref_residues)
        target_to_ref = {t: rf for t, rf in pairs}
        ref_resnum = target_to_ref.get(target_resnum)
        if ref_resnum is None:
            print(f"  {r['pdb_id']} ({gene}): glycan residue {target_resnum} not aligned to any ref residue, skip")
            continue
        results.append({
            "gene": gene, "rep_pdb": rep_pdb, "ref_resnum": ref_resnum,
            "pdb_id": r["pdb_id"], "glycan_resname": r["glycan_resname"],
            "target_resnum": target_resnum, "tm_score": parsed["tm_score"],
        })
    print(f"gene {gene}: rep={rep_pdb}, {len(gene_rows)} glycan rows processed")

OUT = SCRATCH / "glyco_mapped_to_representatives.csv"
with open(OUT, "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=["gene","rep_pdb","ref_resnum","pdb_id","glycan_resname","target_resnum","tm_score"])
    w.writeheader()
    w.writerows(results)

print(f"\nDONE. {len(results)} mapped glycan rows -> {OUT}")
