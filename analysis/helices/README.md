# MHC groove helices (α1/α2)

Maps the two canonical groove helices onto each MHC-fold structure by
structural homology rather than per-structure DSSP, which yields
inconsistent boundaries across divergent families. Characterizes the
amino-acid composition of the solvent-exposed helical surface and its
similarity across MHC classes.

## Requirements

- `data/structures/mhc_only/` (PDB and AFDB structures). Not versioned
  in this repository; reproducible from the Zenodo deposit by running
  the pipeline.
- The `TMalign` executable.
- `mkdssp`, version 4.5.7. Version 4.5.8 yields different helix
  boundaries in borderline regions; 4.5.7 is the version cited for this
  project.
- The 3H7B reference structure file, path supplied explicitly via
  `--ref_pdb` in step 1.

## Execution order

Each step takes the previous step's output as an explicit argument
(`--input`/`--info_csv`); no default path is shared between them.

**1. `python3 get_mhc_helices_alignment_based.py`**
```
--in_dir      data/structures/mhc_only/            (PDB or AFDB structures)
--ref_pdb     fixed PDB reference (3H7B); the same file for both runs,
              independent of which dataset --in_dir points to
--ref_helix1  51-85    (default)
--ref_helix2  136-180  (default)
--tmalign_exec /home/rocio.maidana/programas/TMalign
--dssp_exec    mkdssp (v4.5.7)
--out_csv     pdb_helix_info.csv   (or afdb_helix_info.csv for the AFDB run)
```
Aligns each structure in `--in_dir` to the reference by TM-align and
records, per structure: the helix1/helix2 span in the structure's own
numbering (minimum-maximum residue range aligned to the reference's
helix1/helix2), the mean nearest-neighbor Cα distance between the two
helices (groove openness), and the DSSP-derived percentage of helical
residues over the whole chain (independent of the alignment). Executed
once per dataset (PDB, AFDB); the reference and helix limits are shared,
but `--in_dir`/`--out_csv` differ between runs.

**2. `python3 get_helix_aminoacids_v2.py`**
```
--pdb_dir   same structures as step 1
--info_csv  pdb_helix_info.csv (or afdb_helix_info.csv) from step 1
--dssp_exec mkdssp (v4.5.7)
--mode      all | class | superclass | gene
```
Computes per-residue relative solvent accessibility (RSA) by DSSP.
Residues within the helix1/helix2 span from step 1 with RSA > 0.2 are
classified as solvent-exposed, pooled according to `--mode`, and written
to `helix_statistics_<mode>.txt` as amino-acid and physicochemical-class
frequencies per group.

**3. `python3 cluster_aa_composition.py`**
```
--input  helix_statistics_<mode>.txt from step 2
--output dendrogram/heatmap image
```
Computes a distance matrix between groups from their amino-acid
composition profiles (`--metric`: `euclidean_std`, `correlation`, or
`aitchison`) and performs hierarchical clustering (`--linkage-method`,
default `average`). `--dist-csv` exports the distance matrix
independently of the figure.

## Exclusions

Only `9C96` and `9LLU` are excluded from analyses in this folder
(`--exclude_ids` in step 2), per the project-wide outlier rule
established 2026-09-02. The earlier 8-PDB exclusion list from the
superseded DSSP-based method (`6ILM,8VRB,9RUP,9C3E,9RWI,6ZKX,9NKH`, plus
`9C96`) must not be reintroduced: 7 of those 8 were artifacts of the
per-structure DSSP method, not genuine structural outliers, and are
retained in the dataset under the alignment-based method used here.
