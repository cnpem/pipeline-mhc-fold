"""One representative PDB WITH a binder per analysis_group (for the ChimeraX binder photos).

For each analysis_group of the representatives table:
  1. the representative is used if it has a crystallized binder, i.e. a
     {pdb}_mhc_complex.pdb file in data/structures/mhc_binder/;
  2. otherwise, the first structure with a binder in the TM-score ranking of the
     same analysis_group (mean_tm_score_avg, decreasing);
  3. if no structure of the group has a binder, the group is listed in the
     summary without a file.

Inputs:  analysis/redundancy/top1_representatives_tm_score.csv
         analysis/cluster_representative_selection/tm-score/tm-score_classes/results/
         (per-group rankings; run separate_in_mapped_class.py and then
         tm-score_classes/mean_tmscore_by_class.py to create them)
Output:  results/representative_binders/
"""
import re
import shutil

import pandas as pd

from analysis.common import paths


def _norm(s):
    return re.sub(r"[^A-Za-z0-9]+", "_", str(s)).strip("_")


def binder_path(pdb_id):
    return paths.MHC_BINDER_DIR / f"{pdb_id.lower()}_mhc_complex.pdb"


def load_group_ranking(analysis_group):
    """pdb_ids of the group, highest mean_tm_score_avg first (None if there is no ranking file)."""
    f = paths.TM_RANKING_DIR / f"{_norm(analysis_group)}_mean_tm_score_avg_per_pdb.csv"
    if not f.exists():
        return None
    df = pd.read_csv(f).sort_values("mean_tm_score_avg", ascending=False, kind="stable")
    return df["pdb"].astype(str).str.lower().tolist()


def choose(analysis_group, rep_pdb):
    """(pdb, source, rank) of the structure with a binder, or (None, 'none', None)."""
    if binder_path(rep_pdb).exists():
        return rep_pdb, "representative", None
    for rank, pdb in enumerate(load_group_ranking(analysis_group) or [], start=1):
        if binder_path(pdb).exists():
            return pdb, "ranking", rank
    return None, "none", None


def add_arguments(p):
    pass


def main(args=None):
    if not paths.TM_RANKING_DIR.is_dir():
        raise SystemExit(f"{paths.TM_RANKING_DIR} not found: run the TM-score representative selection first "
                         f"(see analysis/cluster_representative_selection/README.md)")
    out = paths.results("representative_binders")
    reps = pd.read_csv(paths.REPRESENTATIVES_CSV)
    rows = []
    for r in reps.itertuples():
        rep_pdb = str(r.pdb).lower()
        chosen, source, rank = choose(r.analysis_group, rep_pdb)
        out_name = None
        if chosen is None:
            print(f"[{r.analysis_group}] no structure with a binder")
        else:
            out_name = f"{_norm(r.analysis_group)}_{chosen}_mhc_complex.pdb"
            shutil.copy2(binder_path(chosen), out / out_name)
            print(f"[{r.analysis_group}] {chosen} ({source}{f' #{rank}' if rank else ''})")
        rows.append({"analysis_group": r.analysis_group, "mapped_class": r.mapped_class,
                     "gene_name": r.gene_name, "group_representative": rep_pdb, "chosen_pdb": chosen,
                     "source": source, "ranking_position": rank, "output_file": out_name})
    summary = pd.DataFrame(rows)
    summary["ranking_position"] = summary["ranking_position"].astype("Int64")
    summary.to_csv(out / "representative_binders_summary.csv", index=False)
    print(f"{summary['chosen_pdb'].notna().sum()}/{len(summary)} groups with a binder structure -> {out}")
