# Step 8 — Missing-Loop Identification and Modeling

## What this workflow does

This pipeline identifies internal residues missing from an MHC structure and models them with Rosetta.

It has two stages:

1. **Alignment (`run_aln.slurm`)** — prepares the input complex, downloads the reference PDB structure (or mmCIF if PDB is unavailable), retrieves the full chain sequence, and aligns it with the sequence observed in the local structure. Missing residues are represented by gaps in `alignment.fasta`.
2. **Modeling (`run_modeling.slurm`)** — builds a Rosetta Remodel blueprint from the alignment, inserts the missing residues, and runs Remodel followed by LoopModel/KIC refinement.

Rosetta runs inside a **Singularity container**. No Rosetta Conda environment is activated by these scripts.

## Input files

- `pdbs_with_gaps_chain_info.csv`: one entry per structure, with three comma-separated columns:
  1. PDB ID
  2. Chain ID in the RCSB reference structure
  3. Additional chain field (currently not used by `run_aln.slurm`)
- `1_filtered_structures/<pdbid>_mhc_complex.pdb`: filtered input complex for each PDB ID (not included in this repository -- these are the step7-filtered structures for the PDB IDs listed in `pdbs_with_gaps_chain_info.csv`).
- `job_scripts/`: scripts copied to each structure-specific working directory.

The local chain used for alignment is currently hard-coded as **chain A**.

## How to run

Run commands from the `step8/` directory.

### 1. Prepare structures and generate alignments

```bash
sbatch run_aln.slurm
```

Each array task creates a lowercase PDB-ID directory (for example, `6zkx/`), copies the job scripts, prepares `input_files/<pdbid>_A.pdb`, downloads the reference structure, and runs `scripts/make_aln.py`.

Sequence source:
- PDB file: Biopython reads the chain's `SEQRES` sequence.
- mmCIF fallback: Biopython reads the corresponding entity polymer sequence.

`make_aln.py` detects backbone breaks using the C–N distance (threshold **2.5 Å**) and performs a global sequence alignment. The output is:

```text
<pdbid>/alignment.fasta
```

The FASTA contains `structural_with_gaps` and `full_sequence`. Gaps in the structural sequence indicate positions present in the reference sequence but absent from the local structure.

### 2. Model the missing internal loops

After the alignment jobs finish successfully, run:

```bash
sbatch run_modeling.slurm
```

For each structure, `run_modeling.sh`:

1. Generates an initial blueprint with `getBluePrintFromCoords.pl`.
2. Runs `scripts/patch_remodel.py` to add missing residues and create the loop definition file.
3. Runs Rosetta Remodel.
4. Uses the Remodel intermediate structure as input for Rosetta LoopModel with `refine_kic`.

The current `patch_remodel.py` call uses a minimum gap length of **1 residue**. Only **internal gaps** flanked by resolved residues are modeled; N- and C-terminal gaps are skipped.

Important outputs include:

```text
<pdbid>/alignment.fasta
<pdbid>/input_files/<pdbid>_A_mod.remodel
<pdbid>/input_files/<pdbid>_refine_loop.loops
<pdbid>/input_files/<pdbid>_refine_loop.pdb
```

Remodel is configured to write to `output_files/`. The final LoopModel command does not set an explicit output directory or filename, so check the structure-specific working directory for its output PDB.

## Software and paths

Required tools:
- SLURM
- Singularity
- Python 3 with Biopython
- `pdb-tools` (`pdb_tidy`, `pdb_selchain`, `pdb_delchain`, `pdb_occ`)
- `wget`

The Rosetta version is rosetta.source.release-371 r371 2024.09+release.06b3cf8container and configured into a singularity file as it is used in `job_scripts/run_modeling.sh`:

```text
rosetta-3.14-r371-mpi-tflow.sif
```

Both Rosetta options files use this database path:

```text
rosetta.source.release-371/main/database
```

Verify that the database path is visible **inside the Singularity container** on the compute nodes.

Both paths are configurable via environment variables (falling back to the original cluster defaults if unset):

```bash
export ROSETTA_SIF=/path/to/rosetta-3.14-r371-mpi-tflow.sif
export ROSETTA_DB=/path/to/rosetta.source.release-371/main/database
```

## Checks before submitting

- `run_aln.slurm` reads columns 1 and 2 only; the local chain is fixed as A. The third CSV column is currently unused.
- `run_up-to-aln.sh` calls `make_aln.py` once before downloading the reference file and then calls it again after the download. The first call is redundant and may fail; the script continues because `set -e` is commented out.
- Run Stage 2 only after Stage 1 has completed successfully for the corresponding structures.
- Before rerunning a structure, check or clean its existing working directory because the scripts use `mkdir` without `-p`.

## Workflow summary

```text
CSV + filtered PDB complexes
          |
          v
     run_aln.slurm
          |
          v
 Prepare local structure
 Download PDB / mmCIF
 Retrieve full chain sequence
          |
          v
   make_aln.py
          |
          v
    alignment.fasta
          |
          v
  run_modeling.slurm
          |
          v
 Generate Remodel blueprint
   patch missing residues
          |
          v
     Rosetta Remodel
          |
          v
  Rosetta LoopModel / KIC
          |
          v
     Refined loop model
```
