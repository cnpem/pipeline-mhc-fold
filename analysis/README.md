# Analyses run through `analysis/run.py`

These analyses share paths, colors and plotting helpers (`analysis/common/`) and one entry point. The other folders of `analysis/` hold independent scripts, each with its own usage notes.

```bash
python analysis/run.py --list              # all analyses
python analysis/run.py helices --help      # options of one analysis
python analysis/run.py chord-atoms --group HLA-I TCR
```

## Inputs

Small tables are versioned in `analysis/data/`. Structures are not: place them (or a symbolic link) in `analysis/data/structures/`, with the MHC always as chain A.

| Folder | File name | Content |
|---|---|---|
| `mhc_only/` | `{pdb}_mhc_groove.pdb` | MHC groove alone |
| `mhc_ligands/` | `{pdb}_mhc_ligands.pdb` | MHC + groove ligand |
| `mhc_binder/` | `{pdb}_mhc_complex.pdb` | MHC + binder (+ ligand) |

PDB files are ignored by git, so these also have to be copied locally:

- `data/binders/diffusion_video/`: RFdiffusion trajectory, final structure and reference MHC (`diffusion-prep` and the ChimeraX video);
- `data/cavity/pykvfinder_cavity/{pdb}_mhc_groove/cavity_groove.pdb` (`groove_cavities_chimerax.py`);
- `data/electrostatics/chainA_fallback/3d2u_rep_chainA.pdb` (UL18 in `electrostatics`).

Folders can be moved with environment variables:

| Variable | Default |
|---|---|
| `MHC_ANALYSIS_STRUCTURES` | `analysis/data/structures` |
| `MHC_ANALYSIS_RESULTS` | `analysis/results` |
| `MHC_ANALYSIS_CACHE` | `analysis/cache` |

Representatives, the redundancy list, the TM-align table and the list of assemblies to check are read from `analysis/redundancy/`, `analysis/cluster_representative_selection/` and `pipeline/pdb_pipeline/supplementary_scripts/`.

## Requirements

Python with numpy, pandas, scipy, matplotlib, seaborn, plotly and Biopython. Some analyses
need more:

| Analysis | Extra |
|---|---|
| `fig-ss-metrics`, `ss-metric-violins`, `interface-composition` | pydssp |
| `contact-bfactor` | TMalign (in the `PATH`) |
| `chord-atoms`, `electrostatics` | pdb2pqr30 + PROPKA |
| `electrostatics` | APBS |
| `rosetta` | PyRosetta |
| `*_chimerax.py`, `binders/chimerax/`, `binders/diffusion_video/record_diffusion.py` | ChimeraX (open the script inside it) |

## Analyses

| Command | Module | Content |
|---|---|---|
| `umap-mhc` | `umap/plot_mhc_umap.py` | UMAP of the MHC structural family |
| `umap-binders` | `umap/plot_binder_umap.py` | UMAP colored by binder class |
| `helices` | `helices/plots/` | Geometry and composition of the groove helices |
| `cavities` | `cavity/plots/` | Groove cavity volume and depth |
| `afdb-similarity` | `afdb_similarity/` | Closest same-class PDB of each AlphaFold model |
| `electrostatics` | `electrostatics/` | Surface electrostatics of the representatives |
| `chain-inventory`, `rosetta`, `curation` | `binders/` | Preparation of the interface tables |
| other commands | `binders/` | Binder interfaces, see [binders/README.md](binders/README.md) |

Outputs go to `analysis/results/<analysis>/`. For a scatter of any other table with a
`mapped_class` column, `analysis/plots/plot_scatter_universal.py` takes the columns as
arguments and uses the same style and palette.

## Order

Most analyses are independent. The exceptions:

- `chain-inventory` → `rosetta run` → `rosetta merge` → `curation`: creates the tables of `data/binders/` (already versioned);
- `fig-ss-metrics` → `ss-metric-violins` (secondary-structure cache);
- `contact-bfactor --grouping gene` → `electrostatics` → `electrostatics/electrostatics_chimerax.py`;
- `contact-bfactor --grouping supergroup` → `binders/chimerax/gene_binder_panel.py`;
- TM-score representative selection (`cluster_representative_selection/`) → `representative-binders` → `binders/chimerax/binder_photos.py`;
- `diffusion-prep` → `binders/diffusion_video/record_diffusion.py`.
