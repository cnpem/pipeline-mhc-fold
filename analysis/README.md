# Analyses run through `analysis/run.py`

These analyses share paths, colors and helpers (`analysis/common/`) and one entry point. The other folders of `analysis/` hold independent scripts, each with its own usage notes.

```bash
python analysis/run.py --list              # all analyses
python analysis/run.py chord-atoms --help  # options of one analysis
python analysis/run.py chord-atoms --group HLA-I TCR
```

## Inputs

Neither the small tables nor the structures are shipped in this repo: `analysis/data/` is not versioned. Reproduce it from the Zenodo deposit (raw structures + base annotation) by running the analyses below, and place the structures (or a symbolic link) in `analysis/data/structures/`, with the MHC always as chain A.

| Folder | File name | Content |
|---|---|---|
| `mhc_only/` | `{pdb}_mhc_groove.pdb` | MHC groove alone |
| `mhc_ligands/` | `{pdb}_mhc_ligands.pdb` | MHC + groove ligand |
| `mhc_binder/` | `{pdb}_mhc_complex.pdb` | MHC + binder (+ ligand) |

PDB files are ignored by git, so these also have to be copied locally:

- `data/electrostatics/chainA_fallback/3d2u_rep_chainA.pdb` (UL18 in `electrostatics`).

Folders can be moved with environment variables:

| Variable | Default |
|---|---|
| `MHC_ANALYSIS_STRUCTURES` | `analysis/data/structures` |
| `MHC_ANALYSIS_RESULTS` | `analysis/results` |
| `MHC_ANALYSIS_CACHE` | `analysis/cache` |

Representatives, the redundancy list, the TM-align table and the list of assemblies to check are read from `analysis/redundancy/`, `analysis/cluster_representative_selection/` and `pipeline/pdb_pipeline/supplementary_scripts/`.

## Requirements

Python with numpy, pandas, scipy and Biopython. Some analyses need more:

| Analysis | Extra |
|---|---|
| `fig-ss-metrics`, `interface-composition` | pydssp |
| `contact-bfactor` | TMalign (in the `PATH`) |
| `chord-atoms`, `electrostatics` | pdb2pqr30 + PROPKA |
| `electrostatics` | APBS |
| `rosetta` | PyRosetta |

## Analyses

| Command | Module | Content |
|---|---|---|
| `afdb-similarity` | `afdb_similarity/` | Closest same-class PDB of each AlphaFold model |
| `electrostatics` | `electrostatics/` | Surface electrostatics of the representatives |
| `chain-inventory`, `rosetta`, `curation` | `binders/` | Preparation of the interface tables |
| other commands | `binders/` | Binder interfaces, see [binders/README.md](binders/README.md) |

Outputs go to `analysis/results/<analysis>/`.

Note: this `analysis/` folder holds analysis (data-processing) scripts only.
Plotting and ChimeraX-rendering scripts that used to live alongside them
(`analysis/plots/`, `*_chimerax.py`, `binders/chimerax/`, `binders/diffusion_video/`,
`helices/plots/`, `cavity/plots/`, `umap/plot_*.py`, etc.) were removed by
request -- this repo tracks analysis, not visualization.

## Order

Most analyses are independent. The exceptions:

- `chain-inventory` → `rosetta run` → `rosetta merge` → `curation`: creates the tables of `data/binders/`;
- `contact-bfactor --grouping gene` → `electrostatics`;
- TM-score representative selection (`cluster_representative_selection/`) → `representative-binders`.
