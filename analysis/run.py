#!/usr/bin/env python3
"""Entry point of the analyses that share analysis/common.

Usage:
    python analysis/run.py --list
    python analysis/run.py <analysis> [options]
    python analysis/run.py <analysis> --help

Each analysis is a module with add_arguments(parser) and main(args) or
cli(args). ChimeraX scripts run inside ChimeraX (see analysis/README.md).
"""
import argparse
import importlib
import logging
import os
import sys
from pathlib import Path

# The modules are imported as analysis.<...>: the repository root goes on
# sys.path, and analysis/ leaves it (its umap/ folder would hide umap-learn).
_HERE = Path(__file__).resolve().parent
sys.path[:] = [str(_HERE.parent)] + [p for p in sys.path if Path(p or ".").resolve() != _HERE]
os.environ.setdefault("MPLBACKEND", "Agg")
logging.getLogger("matplotlib.font_manager").setLevel(logging.ERROR)

# subcommand -> module
REGISTRY = {
    "umap-mhc": "analysis.umap.plot_mhc_umap",
    "umap-binders": "analysis.umap.plot_binder_umap",
    "helices": "analysis.helices.plots",
    "cavities": "analysis.cavity.plots.cavity_scatter",
    "afdb-similarity": "analysis.afdb_similarity.afdb_best_match",
    "electrostatics": "analysis.electrostatics.electrostatics",
    "chain-inventory": "analysis.binders.chain_inventory",
    "rosetta": "analysis.binders.rosetta",
    "curation": "analysis.binders.curation",
    "contact-bfactor": "analysis.binders.contact_bfactor",
    "interface-composition": "analysis.binders.interface_composition",
    "fig-ss-metrics": "analysis.binders.fig_ss_metrics",
    "ss-metric-violins": "analysis.binders.ss_metric_violins",
    "ligand-violins": "analysis.binders.ligand_violins",
    "peptide-tcr": "analysis.binders.peptide_tcr",
    "chord-classes": "analysis.binders.chord_classes",
    "chord-atoms": "analysis.binders.chord_atoms",
    "representative-binders": "analysis.binders.representative_binders",
    "diffusion-prep": "analysis.binders.diffusion_video.prep_traj",
}


def list_analyses():
    for name, module in REGISTRY.items():
        doc = (importlib.import_module(module).__doc__ or "").strip()
        print(f"  {name:22s} {doc.splitlines()[0] if doc else ''}")


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    if not argv or argv[0] in ("--list", "-l", "-h", "--help"):
        if argv and argv[0] in ("-h", "--help"):
            print(__doc__)
        list_analyses()
        return 0
    name = argv[0]
    if name not in REGISTRY:
        print(f"unknown analysis: {name}\n")
        list_analyses()
        return 2
    mod = importlib.import_module(REGISTRY[name])
    ap = argparse.ArgumentParser(prog=f"run.py {name}", description=mod.__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    mod.add_arguments(ap)
    args = ap.parse_args(argv[1:])
    rc = (getattr(mod, "cli", None) or mod.main)(args)
    return rc if isinstance(rc, int) else 0


if __name__ == "__main__":
    sys.exit(main())
