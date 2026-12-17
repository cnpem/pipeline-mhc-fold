#!/usr/bin/env python3
"""Chain inventory of each MHC-binder complex (probable type: mhc/binder/peptide/ligand...).

Lists, directly from the structures, the chains of each PDB and their sizes
(residues and atoms), and classifies those that are NOT covered by the binder
(`new_chain`) or MHC annotations, which are candidates for peptide, ligand,
beta-2-microglobulin, etc.

In the *_mhc_complex.pdb files the MHC is ALWAYS chain A (MHC_FIXED_CHAIN). The
'binder' column of the MHC annotation is used to discard rows that describe a
binder rather than an MHC (see DISCARD_MHC_ROWS_WHERE_BINDER).

Segments
--------
One chain letter may cover several physical chains, typically when there is
  (a) a physical break (TER in the middle of the file), and/or
  (b) a large jump in the residue numbering, and/or
  (c) a large spatial distance between consecutive CA atoms.
Each letter is therefore split into physical segments, which are reported
separately and then matched to the annotations.

Output (results/chain_inventory/)
---------------------------------
1) chain_inventory.csv -- one row per chain segment:
     pdb_id, raw_chain, segment_index, n_segments_in_chain,
     n_residues, n_atoms, res_start, res_end,
     matched_source (binder / mhc / unmatched / binder+mhc(conflict)),
     matched_annotation_value, probable_type, note

2) interface_groups.csv -- one row per CHAIN, the input of `run.py rosetta`:
     pdb_id, Chain, type (mhc/binder/ligand), subtype, note

3) interface_groups_review.csv -- chains to check by hand before running
   Rosetta (binder+mhc conflict, or subtype == unknown_ligand). They are also
   kept in interface_groups.csv.

PDBs without annotation
-----------------------
The processed pdb_ids are the union of the annotations AND the files of
PDB_DIR. For a PDB without annotation, chain A is the MHC and the type of the
other chains is inferred from their size; its rows carry a note, and the list
is written to UNANNOTATED_CSV.

Checkpoint
----------
pdb_ids already present in OUTPUT_CSV are skipped."""

import os
import re
import sys
from datetime import datetime

import pandas as pd
from Bio.PDB import PDBParser
from Bio.PDB.Polypeptide import is_aa

from analysis.common import paths

# ============================== CONFIG ======================================
BINDERS_CSV     = str(paths.BINDERS_ANNOT_CSV)   # overridden by configure()
MHC_CSV         = str(paths.STEP9_CSV)           # overridden by configure()

PDB_DIR              = "mhc_binder"
PDB_FILENAME_TEMPLATE = "{pdb_id}_mhc_complex.pdb"   # {pdb_id} in lowercase

OUTPUT_DIR   = "chain_inventory"
OUTPUT_CSV   = f"{OUTPUT_DIR}/chain_inventory.csv"
INTERFACE_GROUPS_CSV = f"{OUTPUT_DIR}/interface_groups.csv"
INTERFACE_GROUPS_REVIEW_CSV = f"{OUTPUT_DIR}/interface_groups_review.csv"
# PDBs of PDB_DIR that are in no annotation (binders/step9).
UNANNOTATED_CSV = f"{OUTPUT_DIR}/pdbs_without_annotation.csv"

# Distance threshold (Angstrom) between consecutive CA atoms for a real chain
# break (rather than a numbering gap from unmodeled residues)
CA_BREAK_DISTANCE_A = 4.5

# Residue-numbering jump for a "strong" break (auxiliary signal)
RESSEQ_JUMP_THRESHOLD = 20

# The MHC is ALWAYS chain A in the *_mhc_complex.pdb files.
MHC_FIXED_CHAIN = "A"

# The 'binder' column of the MHC annotation marks the rows that describe a binder.
# Rows with this value are DISCARDED before a pdb_id is considered to have a valid
# MHC annotation.
DISCARD_MHC_ROWS_WHERE_BINDER = "no"

# --- Automatic classification of 'unmatched' chains --------------------------
# Classical MHC-I peptide: typically 8-13 residues (the range leaves some slack
# for extended cases).
PEPTIDE_MIN_RES = 7
PEPTIDE_MAX_RES = 14

# Single-residue chain with few atoms = probable ion/solvent (Na+, Cl-, I-,
# water). Single-residue chain with MANY atoms = probable lipid/glycolipid (e.g.
# antigens presented by CD1/MR1, such as alpha-galactosylceramide).
ION_OR_SOLVENT_MAX_ATOMS = 5
# =============================================================================


COLS = [
    "pdb_id", "raw_chain", "segment_index", "n_segments_in_chain",
    "n_residues", "n_atoms", "res_start", "res_end",
    "matched_source", "matched_annotation_value", "probable_type", "note",
]


def log(msg):
    ts = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
    print(f"[{ts}] {msg}", flush=True)


# --------------------------------------------------------------------------
# Annotation loading
# --------------------------------------------------------------------------
def load_annotations():
    binders = pd.read_csv(BINDERS_CSV)
    mhc_raw = pd.read_csv(MHC_CSV)

    binders["pdb_id"] = binders["pdb_id"].str.lower()
    mhc_raw["pdb_id"] = mhc_raw["pdb_id"].str.lower()

    if "new_chain" not in binders.columns:
        raise ValueError(
            "Column 'new_chain' not found in the binder annotation CSV"
        )
    if "binder" not in mhc_raw.columns:
        raise ValueError(
            "Column 'binder' not found in the MHC annotation CSV"
        )

    binder_chains_by_pdb = (
        binders.groupby("pdb_id")["new_chain"]
        .apply(lambda s: sorted(set(s.dropna().astype(str))))
        .to_dict()
    )

    # Distribution of the 'binder' column BEFORE filtering, as a check of
    # DISCARD_MHC_ROWS_WHERE_BINDER.
    log("Distribution of the 'binder' column in the MHC annotation (before filtering):")
    log(str(mhc_raw["binder"].astype(str).str.lower().value_counts(dropna=False).to_dict()))

    binder_col = mhc_raw["binder"].astype(str).str.strip().str.lower()
    discard_mask = binder_col == DISCARD_MHC_ROWS_WHERE_BINDER.lower()

    discarded_rows = mhc_raw[discard_mask]
    mhc = mhc_raw[~discard_mask]

    log(
        f"Discarded {len(discarded_rows)} rows out of {len(mhc_raw)} "
        f"({discarded_rows['pdb_id'].nunique()} pdb_ids affected) with binder=='{DISCARD_MHC_ROWS_WHERE_BINDER}'"
    )

    # The MHC is always the fixed chain (e.g. "A").
    mhc_pdb_ids = set(mhc["pdb_id"].unique())
    mhc_chains_by_pdb = {pdb_id: {MHC_FIXED_CHAIN} for pdb_id in mhc_pdb_ids}

    return binder_chains_by_pdb, mhc_chains_by_pdb, discarded_rows


# --------------------------------------------------------------------------
# PDBs present in PDB_DIR (with or without annotation)
# --------------------------------------------------------------------------
def list_pdb_ids_in_dir():
    prefix, suffix = PDB_FILENAME_TEMPLATE.split("{pdb_id}")
    ids = set()
    if os.path.isdir(PDB_DIR):
        for name in os.listdir(PDB_DIR):
            if name.startswith(prefix) and name.endswith(suffix):
                ids.add(name[len(prefix):len(name) - len(suffix)].lower())
    return ids


# --------------------------------------------------------------------------
# TER detection in the raw file (per chain letter, in order of occurrence)
# --------------------------------------------------------------------------
def get_ter_break_count(pdb_path):
    """    Returns a dict {raw_chain_letter: number_of_TER_records}, an auxiliary
    signal of more than one physical segment under the same letter.
    """
    counts = {}
    with open(pdb_path) as f:
        for line in f:
            if line.startswith("TER"):
                # the chain column of TER follows the ATOM layout (position 21)
                chain = line[21:22].strip()
                if not chain and len(line) > 22:
                    # fallback: some writers do not follow the column exactly
                    parts = line.split()
                    if len(parts) >= 3:
                        chain = parts[-1][:1] if parts[-1][:1].isalpha() else ""
                if chain:
                    counts[chain] = counts.get(chain, 0) + 1
    return counts


# --------------------------------------------------------------------------
# Splitting of a Bio.PDB Chain into physical segments
# --------------------------------------------------------------------------
def split_chain_into_segments(chain):
    """    Takes a Bio.PDB Chain (all residues under one letter) and returns a list of
    segments, each a list of Residue objects, split wherever there is a
    numbering discontinuity OR a large spatial jump between consecutive CAs.
    """
    residues = [r for r in chain if r.id[0] == " " or r.id[0].startswith("H_") or r.id[0] == "W"]
    # keeps the file order (Bio.PDB preserves insertion order)
    residues = list(chain.get_residues())

    if not residues:
        return []

    segments = [[residues[0]]]
    prev_res = residues[0]

    for res in residues[1:]:
        broke = False

        # signal 1: large jump in the residue number
        try:
            prev_num = prev_res.id[1]
            cur_num = res.id[1]
            if cur_num - prev_num > RESSEQ_JUMP_THRESHOLD:
                broke = True
        except Exception:
            pass

        # signal 2: large spatial distance between consecutive CAs
        if not broke:
            try:
                prev_ca = prev_res["CA"]
                cur_ca = res["CA"]
                dist = prev_ca - cur_ca  # Bio.PDB Atom subtraction -> distance
                if dist > CA_BREAK_DISTANCE_A:
                    broke = True
            except KeyError:
                # residue without CA (e.g. HETATM/ligand): not a decisive signal
                pass

        if broke:
            segments.append([res])
        else:
            segments[-1].append(res)

        prev_res = res

    return segments


def count_atoms(residues):
    return sum(len(list(r.get_atoms())) for r in residues)


# --------------------------------------------------------------------------
# Input CSV of interface_analysis.py
# --------------------------------------------------------------------------
def build_interface_groups(df):
    """    Aggregates chain_inventory.csv by (pdb_id, raw_chain) into the
    pdb_id/Chain/type table read by interface_analysis.py.

    type is one of mhc / binder / ligand (peptide, lipid_or_glycolipid,
    ion_or_solvent and unknown_ligand become "ligand"); the detail is kept in
    the 'subtype' column.

    Chains that need a manual check (binder+mhc conflict, or subtype
    unknown_ligand) stay in the main CSV and are also listed in
    interface_groups_review.csv.
    """
    TYPE_MAP = {
        "mhc": "mhc",
        "binder": "binder",
        "peptide": "ligand",
        "lipid_or_glycolipid": "ligand",
        "ion_or_solvent": "ligand",
        "unknown_ligand": "ligand",
        "conflict_binder_mhc": "ligand",  # provisional, listed in the review CSV
    }

    # probable_type is constant across the segments of a chain: take the first
    grouped = (
        df.groupby(["pdb_id", "raw_chain"])
        .agg(
            probable_type=("probable_type", "first"),
            n_residues_total=("n_residues", "sum"),
            n_atoms_total=("n_atoms", "sum"),
            n_segments_in_chain=("n_segments_in_chain", "first"),
        )
        .reset_index()
    )

    grouped["type"] = grouped["probable_type"].map(TYPE_MAP)
    grouped["Chain"] = grouped["raw_chain"]

    review_mask = grouped["probable_type"].isin(["conflict_binder_mhc", "unknown_ligand"])
    review = grouped[review_mask].copy()

    interface_groups = grouped[
        ["pdb_id", "Chain", "type", "probable_type", "n_residues_total", "n_atoms_total"]
    ].rename(columns={"probable_type": "subtype"})

    return interface_groups, review


# --------------------------------------------------------------------------
# Matching of segments to annotations
# --------------------------------------------------------------------------
def match_segment(raw_chain, n_segments_for_letter, binder_chains, mhc_chains):
    """    Matches the raw chain letter to the binder/mhc annotations. If the letter
    covers more than one physical segment, the match is ambiguous and the note
    says so.
    """
    in_binder = raw_chain in binder_chains
    in_mhc = raw_chain in mhc_chains

    if in_binder and in_mhc:
        source = "binder+mhc(conflict)"
        note = "Letter annotated as both binder and MHC -- check manually."
    elif in_binder:
        source = "binder"
        note = ""
    elif in_mhc:
        source = "mhc"
        note = ""
    else:
        source = "unmatched"
        note = "Chain not referenced in any annotation -- candidate peptide/ligand/beta2m."

    if n_segments_for_letter > 1:
        extra = (
            f"WARNING: letter '{raw_chain}' occurs in {n_segments_for_letter} distinct "
            f"physical segments of the PDB -- "
            f"matching by letter is ambiguous, check which segment is which entity."
        )
        note = f"{note} {extra}".strip()

    return source, note


# --------------------------------------------------------------------------
# Probable type of an 'unmatched' chain
# --------------------------------------------------------------------------
def classify_type(matched_source, total_n_residues, total_n_atoms):
    """    Classifies the chain (aggregating ALL its segments) into a readable
    subtype. The annotation has priority; the size heuristic is only used for
    'unmatched' chains.
    """
    if matched_source == "mhc":
        return "mhc"
    if matched_source == "binder":
        return "binder"
    if matched_source == "binder+mhc(conflict)":
        return "conflict_binder_mhc"

    # matched_source == "unmatched" -> infer from size
    if PEPTIDE_MIN_RES <= total_n_residues <= PEPTIDE_MAX_RES:
        return "peptide"
    if total_n_residues == 1:
        if total_n_atoms <= ION_OR_SOLVENT_MAX_ATOMS:
            return "ion_or_solvent"
        else:
            return "lipid_or_glycolipid"
    return "unknown_ligand"


# --------------------------------------------------------------------------
# Processing of one PDB
# --------------------------------------------------------------------------
def process_pdb(pdb_id, pdb_path, binder_chains, mhc_chains, parser, unannotated=False):
    structure = parser.get_structure(pdb_id, pdb_path)
    model = next(structure.get_models())

    ter_counts = get_ter_break_count(pdb_path)

    rows = []
    for chain in model:
        raw_chain = chain.id.strip()
        if not raw_chain:
            continue

        segments = split_chain_into_segments(chain)
        n_segments = len(segments)

        source, note = match_segment(raw_chain, n_segments, binder_chains, mhc_chains)

        # The classification uses the chain TOTAL (all segments added), so that a
        # binder with a disordered loop does not become a "peptide" because of one
        # small segment.
        total_n_res = sum(len(seg) for seg in segments)
        total_n_atoms = sum(count_atoms(seg) for seg in segments)
        probable_type = classify_type(source, total_n_res, total_n_atoms)

        for idx, seg_residues in enumerate(segments, start=1):
            n_res = len(seg_residues)
            n_atoms = count_atoms(seg_residues)
            try:
                res_start = seg_residues[0].id[1]
                res_end = seg_residues[-1].id[1]
            except Exception:
                res_start, res_end = None, None

            rows.append({
                "pdb_id": pdb_id,
                "raw_chain": raw_chain,
                "segment_index": idx,
                "n_segments_in_chain": n_segments,
                "n_residues": n_res,
                "n_atoms": n_atoms,
                "res_start": res_start,
                "res_end": res_end,
                "matched_source": source,
                "matched_annotation_value": raw_chain if source != "unmatched" else "",
                "probable_type": probable_type,
                "note": (f"PDB without annotation (binders/step9): type inferred from size only -- check. {note}".strip()
                         if unannotated and source != "mhc" else note),
            })

    return rows


# --------------------------------------------------------------------------
# Main
# --------------------------------------------------------------------------
def main(argv=None):
    log("Loading annotations...")
    binder_chains_by_pdb, mhc_chains_by_pdb, discarded_mhc_rows = load_annotations()

    if len(discarded_mhc_rows):
        discarded_path = f"{OUTPUT_DIR}/mhc_rows_discarded_as_binder.csv"
        discarded_mhc_rows.to_csv(discarded_path, index=False)
        log(f"Discarded MHC rows (binder=='{DISCARD_MHC_ROWS_WHERE_BINDER}') saved to {discarded_path}")

    annotated_ids = set(binder_chains_by_pdb) | set(mhc_chains_by_pdb)
    dir_ids = list_pdb_ids_in_dir()
    unannotated_ids = dir_ids - annotated_ids
    all_pdb_ids = sorted(annotated_ids | dir_ids)
    log(f"Total pdb_ids: {len(all_pdb_ids)} ({len(annotated_ids)} in the annotations, "
        f"{len(dir_ids)} in {PDB_DIR}/, {len(unannotated_ids)} in {PDB_DIR}/ WITHOUT annotation)")
    if unannotated_ids:
        pd.DataFrame({"pdb_id": sorted(unannotated_ids)}).to_csv(UNANNOTATED_CSV, index=False)
        log(f"WARNING: PDB(s) in {PDB_DIR}/ without any annotation: {sorted(unannotated_ids)} "
            f"-- processed with MHC=chain {MHC_FIXED_CHAIN}, other chains by size; "
            f"list in {UNANNOTATED_CSV}")

    done_ids = set()
    if os.path.exists(OUTPUT_CSV):
        done_ids = set(pd.read_csv(OUTPUT_CSV)["pdb_id"].str.lower())
        log(f"Resuming -- {len(done_ids)} pdb_ids already processed in {OUTPUT_CSV}")

    parser = PDBParser(QUIET=True)

    all_rows = []
    skipped = []

    for i, pdb_id in enumerate(all_pdb_ids):
        if pdb_id in done_ids:
            continue

        pdb_path = os.path.join(PDB_DIR, PDB_FILENAME_TEMPLATE.format(pdb_id=pdb_id))
        if not os.path.exists(pdb_path):
            skipped.append((pdb_id, "file not found"))
            continue

        binder_chains = set(binder_chains_by_pdb.get(pdb_id, []))
        mhc_chains = set(mhc_chains_by_pdb.get(pdb_id, []))
        is_unannotated = pdb_id in unannotated_ids
        if is_unannotated:
            mhc_chains = {MHC_FIXED_CHAIN}   # the MHC is always chain A

        log(f"  [{i+1}/{len(all_pdb_ids)}] {pdb_id}")

        try:
            rows = process_pdb(pdb_id, pdb_path, binder_chains, mhc_chains, parser,
                               unannotated=is_unannotated)
            all_rows.extend(rows)

            # incremental save (checkpoint per finished pdb_id)
            df_tmp = pd.DataFrame(rows, columns=COLS)
            write_header = not os.path.exists(OUTPUT_CSV)
            df_tmp.to_csv(OUTPUT_CSV, mode="a", header=write_header, index=False)

        except Exception as e:
            log(f"  SKIPPING {pdb_id}: {e}")
            skipped.append((pdb_id, str(e)))

    log(f"Done: {len(all_rows)} segments recorded, {len(skipped)} pdb_ids skipped")

    if skipped:
        skipped_path = f"{OUTPUT_DIR}/chain_inventory_skipped.csv"
        pd.DataFrame(skipped, columns=["pdb_id", "reason"]).to_csv(skipped_path, index=False)
        log(f"List of skipped pdb_ids saved to {skipped_path}")

    if os.path.exists(OUTPUT_CSV):
        df = pd.read_csv(OUTPUT_CSV)
        n_unmatched = (df["matched_source"] == "unmatched").sum()
        n_ambiguous = df["n_segments_in_chain"].gt(1).sum()
        log(f"Summary: {n_unmatched} unmatched segments, {n_ambiguous} segments in chains with >1 physical segment")
        print(df["matched_source"].value_counts())

        log("Distribution of probable_type (per segment, not per chain):")
        print(df["probable_type"].value_counts())

        log("Writing interface_groups.csv (input of interface_analysis.py)...")
        interface_groups, review = build_interface_groups(df)
        interface_groups.to_csv(INTERFACE_GROUPS_CSV, index=False)
        log(f"Saved to {INTERFACE_GROUPS_CSV} -- {len(interface_groups)} chains, "
            f"{interface_groups['pdb_id'].nunique()} pdb_ids")
        print(interface_groups["type"].value_counts())

        if len(review):
            review.to_csv(INTERFACE_GROUPS_REVIEW_CSV, index=False)
            log(
                f"WARNING: {len(review)} chains need a manual check "
                f"(binder+mhc conflict or unidentified type) -- see {INTERFACE_GROUPS_REVIEW_CSV} "
                f"before running interface_analysis.py"
            )
        else:
            log("No chain needs a manual check.")


# =============================================================================
# run.py interface
# =============================================================================
def configure(binders_csv=None, mhc_csv=None, pdb_dir=None, output_dir=None):
    """Sets the CONFIG block (module globals)."""
    g = globals()
    if binders_csv is not None:
        g["BINDERS_CSV"] = str(binders_csv)
    if mhc_csv is not None:
        g["MHC_CSV"] = str(mhc_csv)
    if pdb_dir is not None:
        g["PDB_DIR"] = str(pdb_dir)
    if output_dir is not None:
        out = str(output_dir)
        os.makedirs(out, exist_ok=True)
        g.update(OUTPUT_DIR=out, OUTPUT_CSV=f"{out}/chain_inventory.csv",
                 INTERFACE_GROUPS_CSV=f"{out}/interface_groups.csv",
                 INTERFACE_GROUPS_REVIEW_CSV=f"{out}/interface_groups_review.csv",
                 UNANNOTATED_CSV=f"{out}/pdbs_without_annotation.csv")


def add_arguments(p):
    p.add_argument("--binders-csv", default=paths.BINDERS_ANNOT_CSV,
                   help="binder annotation (chains and class per pdb_id)")
    p.add_argument("--mhc-csv", default=paths.STEP9_CSV, help="PDB annotation (mapped_class per pdb_id)")
    p.add_argument("--pdb-dir", default=paths.MHC_BINDER_DIR,
                   help="folder with the {pdb}_mhc_complex.pdb files")
    p.add_argument("--out", default=None, help="output folder (default: results/<analysis>/)")


def cli(args):
    from analysis.common import paths
    configure(args.binders_csv, args.mhc_csv, args.pdb_dir, args.out or paths.results("chain_inventory"))
    main()


if __name__ == "__main__":
    main()
