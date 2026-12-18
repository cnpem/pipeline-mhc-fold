"""Paths shared by the analyses run through analysis/run.py.

Tables live in analysis/data/, not versioned -- reproduce them from the
Zenodo deposit by running the analyses. Structures, results and caches are
also local; all these folders can be moved with environment variables:

  MHC_ANALYSIS_STRUCTURES   default: analysis/data/structures
  MHC_ANALYSIS_RESULTS      default: analysis/results
  MHC_ANALYSIS_CACHE        default: analysis/cache
"""
import os
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent   # analysis/
REPO = ROOT.parent


def _folder(env_var, default):
    return Path(os.environ.get(env_var) or default).expanduser().resolve()


DATA = ROOT / "data"
STRUCTURES = _folder("MHC_ANALYSIS_STRUCTURES", DATA / "structures")
RESULTS = _folder("MHC_ANALYSIS_RESULTS", ROOT / "results")
CACHE = _folder("MHC_ANALYSIS_CACHE", ROOT / "cache")

# Structures: one file per PDB, MHC always as chain A
MHC_ONLY_DIR = STRUCTURES / "mhc_only"        # {pdb}_mhc_groove.pdb   MHC groove alone
MHC_LIGANDS_DIR = STRUCTURES / "mhc_ligands"  # {pdb}_mhc_ligands.pdb  MHC + groove ligand
MHC_BINDER_DIR = STRUCTURES / "mhc_binder"    # {pdb}_mhc_complex.pdb  MHC + binder [+ ligand]

# Annotations
ANNOTATIONS = DATA / "annotations"
STEP9_CSV = ANNOTATIONS / "step9_annotations.csv"                     # MHC annotation
BINDERS_ANNOT_CSV = ANNOTATIONS / "binders_annotations_filtered.csv"  # binder chain annotation
AFDB_ANNOT_CSV = ANNOTATIONS / "afdb_filter1_annotation.csv"          # AFDB model annotation

# Outputs of other analyses of the repository
REMOVAL_INDEX_CSV = ROOT / "redundancy" / "outputs" / "removal_index.csv"
REPRESENTATIVES_CSV = ROOT / "redundancy" / "top1_representatives_tm_score.csv"
TM_SCORE = ROOT / "cluster_representative_selection" / "tm-score"
TMALIGN_CSV = TM_SCORE / "tmalign_result_db_mhc_only_afdb_reviewed_new.csv"
TM_RANKING_DIR = TM_SCORE / "tm-score_classes" / "results"   # written by mean_tmscore_by_class.py
MANUAL_CHECK_CSV = (REPO / "pipeline" / "pdb_pipeline" / "supplementary_scripts"
                    / "check_pdb_assemblies" / "needs_manual_check.csv")

# Binder tables
BINDER_DATA = DATA / "binders"


def results(analysis):
    """Output folder of an analysis (created if needed)."""
    p = RESULTS / analysis
    p.mkdir(parents=True, exist_ok=True)
    return p


def cache(name):
    """Cache folder (created if needed)."""
    p = CACHE / name
    p.mkdir(parents=True, exist_ok=True)
    return p
