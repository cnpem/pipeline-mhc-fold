"""Best same-class PDB match (lowest RMSD) for each AlphaFold model.

  best-match         TM-score x RMSD scatter + table (default)
  filter-annotation  keeps the rows of an AFDB annotation whose UniProt ID appears in a metrics CSV

Inputs:  TM-align pair table (analysis/cluster_representative_selection/tm-score/),
         data/annotations/{afdb_filter1_annotation,step9_annotations}.csv
Output:  results/afdb_similarity/afdb_best_match_{scatter.png,scatter.pdf,table.csv}"""
import os
import re
from pathlib import Path

import pandas as pd

from analysis.common import paths
from analysis.common.style import apply_nature_style, build_manual_legend

PAIRWISE_CSV = paths.TMALIGN_CSV
AFDB_ANNOT_CSV = paths.AFDB_ANNOT_CSV

# Palette specific to this figure.
ORDERED_CLASSES = [
    "2L", "OMCP", "UL18", "ULBP", "MIC", "FcRn", "HFE", "ZAG", "EPCR",
    "CD1 chimera", "CD1 SC", "CD1", "MR1 SC", "MR1",
    "HLA Class Ib", "HLA Class Ia SC", "HLA Class Ia",
]
CLASS_COLORS = {
    "HLA Class Ia": "#3182bd", "HLA Class Ia SC": "#9ecae1", "HLA Class Ib": "#756bb1",
    "MR1": "#fd8d3c", "MR1 SC": "#fdae6b", "CD1": "#31a354", "CD1 SC": "#74c476",
    "CD1 chimera": "#bae4b3", "EPCR": "#e6550d", "ZAG": "#fd8d3c", "HFE": "#fdae6b",
    "FcRn": "#fdd0a2", "MIC": "#756bb1", "ULBP": "#9e9ac8", "UL18": "#636363",
    "OMCP": "#969696", "2L": "#bdbdbd",
}


def get_fill_edge(cls):
    if cls in CLASS_COLORS:
        return CLASS_COLORS[cls], CLASS_COLORS[cls]
    return "#dddddd", "#999999"


def classes_in_order(values_present, order=ORDERED_CLASSES):
    values_present = set(values_present)
    return [c for c in order if c in values_present] + sorted(values_present - set(order))


def _uniprot_from_af_filename(filename):
    stem, ext = os.path.splitext(os.path.basename(filename))
    if ext.lower() != ".pdb":
        return None
    parts = stem.split("-")
    if len(parts) >= 2 and parts[0].lower() == "af":
        return parts[1].upper()
    return None


def best_match(pairwise=PAIRWISE_CSV, afdb_annot=AFDB_ANNOT_CSV, pdb_annot=paths.STEP9_CSV, out=None):
    import matplotlib.pyplot as plt

    apply_nature_style(14)
    out = Path(out) if out else paths.results("afdb_similarity")
    pairs = pd.read_csv(pairwise)
    afdb_map = {}
    for _, row in pd.read_csv(afdb_annot).iterrows():
        pdb_id = str(row["pdb_id"]).strip()
        if pdb_id.startswith("AF-") and len(pdb_id.split("-")) >= 2:
            afdb_map[pdb_id.split("-")[1]] = {"pdb_id": pdb_id, "mapped_class": row.get("mapped_class", None)}
    pdb_map = {str(r["pdb_id"]).strip().lower(): r["mapped_class"] for _, r in pd.read_csv(pdb_annot).iterrows()}
    print(f"mapped AFDB: {len(afdb_map)} | mapped PDB: {len(pdb_map)}")

    pairs["uniprot1"] = pairs["file1"].apply(_uniprot_from_af_filename)
    pairs["uniprot2"] = pairs["file2"].apply(_uniprot_from_af_filename)
    pairs["is_af1"] = pairs["uniprot1"].notna()
    pairs["is_af2"] = pairs["uniprot2"].notna()
    if "status" in pairs.columns:
        pairs = pairs[pairs["status"] == "ok"].copy()

    afdb_data = {}
    for row in pairs.itertuples(index=False):
        if row.is_af1 and not row.is_af2:
            af_uniprot, partner_file = row.uniprot1, row.file2
        elif row.is_af2 and not row.is_af1:
            af_uniprot, partner_file = row.uniprot2, row.file1
        else:
            continue
        if af_uniprot not in afdb_map:
            continue
        base = os.path.basename(partner_file)
        if not base.endswith("_mhc_groove.pdb"):
            continue
        partner = base[:-len("_mhc_groove.pdb")].lower()
        partner_class = pdb_map.get(partner, None)
        if partner_class is None:
            continue
        afdb_data.setdefault(af_uniprot, []).append({"partner_pdb_id": partner, "partner_class": partner_class,
                                                     "tm_score": row.tm_score_avg, "rmsd": row.rmsd})

    selected = []
    for af_uniprot, comps in afdb_data.items():
        info = afdb_map[af_uniprot]
        af_class = info["mapped_class"]
        if af_class is None:
            continue
        same = [c for c in comps if c["partner_class"] == af_class]
        if not same:
            print(f"WARNING: AFDB {info['pdb_id']} (class {af_class}) has no same-class partner.")
            continue
        best = min(same, key=lambda x: x["rmsd"])
        selected.append({"afdb_pdb_id": info["pdb_id"], "afdb_class": af_class,
                         "partner_pdb_id": best["partner_pdb_id"], "partner_class": best["partner_class"],
                         "tm_score": best["tm_score"], "rmsd": best["rmsd"]})
    print(f"Selected: {len(selected)} AFDB models with a same-class partner")
    if not selected:
        return
    df_plot = pd.DataFrame(selected)

    fig, ax = plt.subplots(figsize=(6.2, 5.4))
    present = classes_in_order(df_plot["afdb_class"].unique())
    for cls in present:
        sub = df_plot[df_plot["afdb_class"] == cls]
        fill, edge = get_fill_edge(cls)
        ax.scatter(sub["tm_score"], sub["rmsd"], s=32, facecolor=fill, edgecolor=edge,
                   linewidth=1.0, alpha=1.0, zorder=2, label=cls)
    ax.set_xlabel("TM-score vs. best match in PDB")
    ax.set_ylabel("RMSD (Å) vs. best match in PDB")
    ax.set_title("AFDB structures: best structural match in PDB", loc="left")
    build_manual_legend(ax, [("mapped_class", [{"label": c, **dict(zip(("fill", "edge"), get_fill_edge(c)))}
                                               for c in present])])
    fig.tight_layout()
    fig.savefig(out / "afdb_best_match_scatter.png", dpi=300, bbox_inches="tight")
    fig.savefig(out / "afdb_best_match_scatter.pdf", bbox_inches="tight")
    plt.close(fig)
    df_plot.to_csv(out / "afdb_best_match_table.csv", index=False)
    print(f"Saved to {out}")


def extract_uniprot(name):
    pattern = r'[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2}'
    m = re.search(pattern, str(name))
    return m.group(0) if m else None


def filter_annotation(metrics_csv, annot_csv, out_csv):
    """Keeps the annotation rows whose UniProt ID appears in the 'file' column of the metrics CSV."""
    uniprots = set(pd.read_csv(metrics_csv)["file"].dropna().apply(extract_uniprot).dropna())
    annot = pd.read_csv(annot_csv)
    annot["_uniprot"] = annot["pdb_id"].apply(extract_uniprot)
    filt = annot[annot["_uniprot"].isin(uniprots)].drop(columns=["_uniprot"])
    print(f"{len(annot)} -> {len(filt)} rows")
    filt.to_csv(out_csv, index=False)


def add_arguments(p):
    p.add_argument("step", nargs="?", default="best-match", choices=["best-match", "filter-annotation"])
    p.add_argument("--pairwise", default=PAIRWISE_CSV,
                   help="all-vs-all TM-align table (PDB x AFDB)")
    p.add_argument("--afdb-annot", default=AFDB_ANNOT_CSV, help="AFDB annotation (mapped_class per UniProt ID)")
    p.add_argument("--pdb-annot", default=paths.STEP9_CSV, help="PDB annotation (mapped_class per pdb_id)")
    p.add_argument("--metrics", help="(filter-annotation) CSV with a 'file' column")
    p.add_argument("--out-csv", help="(filter-annotation) output CSV")


def main(args):
    if args.step == "filter-annotation":
        filter_annotation(args.metrics, args.afdb_annot, args.out_csv)
    else:
        best_match(args.pairwise, args.afdb_annot, args.pdb_annot)
