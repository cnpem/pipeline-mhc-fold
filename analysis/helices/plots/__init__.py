"""Geometry of the groove helices (alpha1/alpha2): 2D scatters, violins and amino-acid heatmap.

  scatter   helix COM distance x % helical residues, by class and by binding status (png/pdf/html)
  violins   helix metrics per class / bound status
  heatmap   amino-acid composition of the exposed helices (PDB and AFDB)
  summary   structures with the smallest / closest-to-mean / largest groove opening
            (helix_mean_nn_ca_dist)
  all       scatter + violins + heatmap + summary

Inputs:  data/helices/{pdb,afdb}_helix_info.csv (groove helix geometry),
         data/helices/{pdb,afdb}_helix_statistics_class.txt (amino-acid composition),
         data/annotations/{step9_annotations,afdb_filter1_annotation}.csv
Output:  results/helices/"""
from analysis.common import paths

from . import aa_heatmap, scatter, violins

HELIX = paths.DATA / "helices"
PDB_HELICES = HELIX / "pdb_helix_info.csv"
AFDB_HELICES = HELIX / "afdb_helix_info.csv"
PDB_STATS = HELIX / "pdb_helix_statistics_class.txt"
AFDB_STATS = HELIX / "afdb_helix_statistics_class.txt"
AFDB_ANNOT = paths.AFDB_ANNOT_CSV


def groove_opening_summary(helices_csv, col="helix_mean_nn_ca_dist"):
    """Smallest, closest-to-mean and largest groove opening (mean nearest-neighbor
    CA-CA distance between the helices)."""
    import pandas as pd
    df = pd.read_csv(helices_csv)
    lo, hi = df.loc[df[col].idxmin()], df.loc[df[col].idxmax()]
    mean = df[col].mean()
    mid = df.loc[(df[col] - mean).abs().idxmin()]
    print(f"Smallest opening:  {lo['file']}  (value: {lo[col]:.3f})")
    print(f"Closest to the mean ({mean:.3f}): {mid['file']}  (value: {mid[col]:.3f}, "
          f"difference: {abs(mid[col] - mean):.3f})")
    print(f"Largest opening:  {hi['file']}  (value: {hi[col]:.3f})")


def _common_args(args, out):
    return ["--pdb-helices", str(args.pdb_helices), "--afdb-helices", str(args.afdb_helices),
            "--pdb-annot", str(args.pdb_annot), "--afdb-annot", str(args.afdb_annot), "--out-dir", str(out)]


def add_arguments(p):
    p.add_argument("step", nargs="?", default="all", choices=["scatter", "violins", "heatmap", "summary", "all"])
    p.add_argument("--pdb-helices", default=PDB_HELICES, help="helix table of the PDB structures")
    p.add_argument("--afdb-helices", default=AFDB_HELICES, help="helix table of the AFDB models")
    p.add_argument("--pdb-annot", default=paths.STEP9_CSV, help="PDB annotation (mapped_class per pdb_id)")
    p.add_argument("--afdb-annot", default=AFDB_ANNOT, help="AFDB annotation (mapped_class per UniProt ID)")
    p.add_argument("--out", default=None, help="output folder (default: results/<analysis>/)")


def main(args):
    from analysis.common.style import reset_rc
    out = args.out or paths.results("helices")
    steps = ["scatter", "violins", "heatmap", "summary"] if args.step == "all" else [args.step]
    for s in steps:
        reset_rc()
        if s == "scatter":
            scatter.main(_common_args(args, out))
        elif s == "violins":
            violins.main(_common_args(args, out))
        elif s == "summary":
            groove_opening_summary(args.pdb_helices)
        elif s == "heatmap":
            for src, stats in (("pdb", PDB_STATS), ("afdb", AFDB_STATS)):
                reset_rc()
                aa_heatmap.main(["--input", str(stats), "--output", f"{out}/heatmap_aminoacids_{src}.png",
                                 "--title", f"Amino Acid Composition per Class ({src.upper()})"])
