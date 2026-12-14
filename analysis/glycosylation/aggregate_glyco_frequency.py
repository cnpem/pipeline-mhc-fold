#!/usr/bin/env python3
"""
Agrega os sites de glicosilacao ja mapeados pra numeracao da representante
de cada gene (saida de map_glyco_to_representatives.py) numa tabela de
frequencia por posicao, com o tipo de acucar dominante naquele site.

Classificacao do "tipo de acucar" por site (motivo: a raiz de todo
N-glicano e sempre NAG -- ver glyco_trees.csv/scan_glycosylation_pre_cleaning.py
-- entao colorir/agrupar pelo resname da raiz nunca varia; o que varia de
verdade e a composicao da arvore completa naquele site):
  Fucosylated             -- arvore contem FUC (core-fucosilacao)
  High-mannose/branched   -- contem MAN/BMA, sem FUC
  NAG only (truncated)    -- so o NAG raiz foi modelado (glicano truncado
                              na densidade eletronica, ou biologicamente
                              minimo)
  Other extension         -- outras extensoes (GLC/NDG) sem FUC/MAN/BMA

Frequencia por (gene, posicao) -- formula exata:
    n_structures = nº de estruturas UNICAS desse gene com glicosilacao
                   confirmada naquela posicao (dedupe: 2+ glicanos da
                   mesma estrutura mapeados pro mesmo residuo contam 1 so)
    gene_total   = nº TOTAL de estruturas desse gene no dataset inteiro
                   (glicosiladas ou nao -- gene_totals.json, vindo de
                   step9_annotations.csv)
    frequency    = n_structures / gene_total
Ex.: EPCR pos 22 -> 6/11 = 0.5455 (6 das 11 estruturas de EPCR no dataset
tem glicano ali). NOTA: essa frequencia bruta (0-1, comparavel entre genes)
e diferente da intensidade de cor usada no render -- ver header de
render_glyco_freq_chimerax.py, que normaliza por dentro de cada gene
(senao genes grandes tipo HLA-A/B nunca ficariam saturados).

Inputs (pasta desta analise):
  glyco_mapped_to_representatives.csv  (map_glyco_to_representatives.py)
  glyco_trees.csv                      (scan_glycosylation_pre_cleaning.py)
  gene_totals.json                     (scan_glycosylation_pre_cleaning.py)

Output:
  glyco_frequency_by_gene_representative.csv

Uso:
    python3 aggregate_glyco_frequency.py
"""

import csv
import json
from collections import Counter, defaultdict
from pathlib import Path

ANALYSIS_DIR = Path("/home/rocio.maidana/Documents/pMHCfold/version6/analysis/glycosylation")


def categorize(composition: str) -> str:
    sugars = set(composition.split("|"))
    if "FUC" in sugars:
        return "Fucosylated"
    if "MAN" in sugars or "BMA" in sugars:
        return "High-mannose/branched"
    if sugars == {"NAG"}:
        return "NAG only (truncated)"
    return "Other extension"


def main():
    # site (pdb_id, attach_resseq na cadeia A) -> categoria de composicao
    trees = {
        (t["pdb_id"], int(t["attach_resseq"])): categorize(t["composition"])
        for t in csv.DictReader(open(ANALYSIS_DIR / "glyco_trees.csv"))
        if t["attach_chain"] == "A"
    }

    mapped = list(csv.DictReader(open(ANALYSIS_DIR / "glyco_mapped_to_representatives.csv")))
    gene_totals = json.load(open(ANALYSIS_DIR / "gene_totals.json"))

    agg = defaultdict(lambda: {"pdbs": set(), "categories": Counter()})
    for r in mapped:
        key = (r["gene"], int(r["ref_resnum"]))
        cat = trees.get((r["pdb_id"], int(r["target_resnum"])), "NAG only (truncated)")
        agg[key]["pdbs"].add(r["pdb_id"])
        agg[key]["categories"][cat] += 1

    out_rows = []
    for (gene, resnum), d in agg.items():
        n = len(d["pdbs"])
        total = gene_totals.get(gene, 0)
        freq = n / total if total else 0
        dom_cat, _ = d["categories"].most_common(1)[0]
        breakdown = "; ".join(f"{c}:{n2}" for c, n2 in d["categories"].most_common())
        out_rows.append({
            "gene": gene,
            "ref_resnum": resnum,
            "n_structures": n,
            "gene_total": total,
            "frequency": round(freq, 4),
            "dominant_category": dom_cat,
            "category_breakdown": breakdown,
            "pdbs": ";".join(sorted(d["pdbs"])),
        })

    out_rows.sort(key=lambda r: (r["gene"], -r["frequency"]))

    out_path = ANALYSIS_DIR / "glyco_frequency_by_gene_representative.csv"
    with open(out_path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=[
            "gene", "ref_resnum", "n_structures", "gene_total", "frequency",
            "dominant_category", "category_breakdown", "pdbs",
        ])
        w.writeheader()
        w.writerows(out_rows)

    genes = sorted(set(r["gene"] for r in out_rows))
    print(f"DONE. {len(out_rows)} sites -> {out_path}")
    print(f"Genes com glicosilacao confirmada na cadeia A: {genes}")


if __name__ == "__main__":
    main()
