"""Contact B-factor per (MHC SUPERGROUP x binder_class).

For each MHC SUPERGROUP (genes merged into biological classes, see
SUPERGROUP_MAP) x binder class, writes a structure with the contact frequency
of the binder as the B-factor of chain A (MHC). This module also defines the
population used by `run.py peptide-tcr`.

Supergroups:
  - HLA-I: HLA-A + HLA-B + HLA-C + HLA-B_SC (classical)
  - HLA-E: non-classical
  - CD1: CD1a + CD1b + CD1c + CD1d + CD1c_SC + CD1d_chimera
  - MIC: MICA + MICB
  - every other gene (EPCR, FcRn, MR1, ULBP, ZAG, 2L, OMCP, ...) stands alone.

Genes without any binder interface data are not included (e.g. UL18, which only
has an MHC+ligand structure).

PDB that receives the B-factor, per (supergroup, binder_class):
  1) a group MEMBER that is itself the representative of its gene in
     top1_representatives_tm_score.csv. Tie between genes: the gene with more
     members in the group.
  2) otherwise, the member structurally MOST SIMILAR (TMalign, lowest RMSD) to
     the representative of its OWN gene. HLA-B_SC/CD1c_SC/CD1d_chimera use the
     representative of the parent gene (see REP_FALLBACK_GENE).

The contact frequency is the mean over ALL members of the group, each aligned
to the chosen PDB with TMalign.

Output: one PDB per (supergroup, binder_class) in OUTPUT_BFACTOR_DIR, with
chain A carrying the B-factor + the groove ligand(s) unchanged.

TCR chain pairs (TCRα|TCRβ, TCRβ|TCRδ, TCRδ|TCRγ) of a gene form a single "TCR"
category (see _collapse_tcr_binder_class). A chimeric binder such as TCRα|VHH has
a non-TCR token and keeps its own category."""

import os

from analysis.common import paths
import re
import subprocess
from collections import Counter

import numpy as np
import pandas as pd
from Bio import PDB
from Bio.PDB import PDBIO, NeighborSearch

# ---------------- FLAGS / PATHS ----------------
COMPLEXES_DIR       = str(paths.MHC_BINDER_DIR)
LIGANDS_DIR          = str(paths.MHC_LIGANDS_DIR)
GROOVE_ONLY_DIR      = str(paths.MHC_ONLY_DIR)
OUTPUT_BFACTOR_DIR   = str(paths.RESULTS / "contact_bfactor" / "supergroup" / "bfactor_by_gene_binder_class")
TMP_CHAIN_DIR        = str(paths.CACHE / "chainA_supergroup")

CATEGORY_CSV         = str(paths.BINDER_DATA / "interface_analysis_curated.csv")
ANNOTATIONS_CSV      = str(paths.STEP9_CSV)
CHAIN_INV_CSV        = str(paths.BINDER_DATA / "chain_inventory.csv")
# Structures with a binder that have no Rosetta metrics. They enter the population
# without dG_total: only binder<->MHC contacts are counted here.
SUPPLEMENT_CSV       = str(paths.BINDER_DATA / "rosetta_missing_supplement.csv")
REPRESENTATIVES_CSV  = str(paths.REPRESENTATIVES_CSV)

INTERFACE_TYPE_MAIN  = "full"
CONTACT_CUTOFF       = 4
MIN_CONTACTS         = 2
TMALIGN_BIN          = "TMalign"

EXCLUDE_PDB_IDS: list[str] = [
    "6v80",  # CD1d / TCRα|VHH
]

LIGAND_TYPES = {"peptide", "lipid_or_glycolipid", "unknown_ligand"}

# Gene -> supergroup; genes absent from this dict stand alone
# (supergroup == gene_name).
SUPERGROUP_MAP = {
    "HLA-A": "HLA-I", "HLA-B": "HLA-I", "HLA-C": "HLA-I", "HLA-B_SC": "HLA-I",
    "CD1a": "CD1", "CD1b": "CD1", "CD1c": "CD1", "CD1d": "CD1",
    "CD1c_SC": "CD1", "CD1d_chimera": "CD1",
    "MICA": "MIC", "MICB": "MIC",
}

# Members whose gene has no representative of its own in
# top1_representatives_tm_score.csv (SC/chimeric variants) use the one of the
# parent gene in criterion 2.
REP_FALLBACK_GENE = {
    "HLA-B_SC": "HLA-B",
    "CD1c_SC": "CD1c",
    "CD1d_chimera": "CD1d",
}

# Manually assigned binder_class, for structures whose binder_class is empty in
# CATEGORY_CSV (groupby drops NaN keys).
BINDER_CLASS_OVERRIDE = {
    "6v7y": "VHH",
    "8sos": "VHH",
    "4en3": "TCR",
    "6d78": "TCR",
}

TCR_GREEK_LETTER_MAP = {
    "TCRa": "TCRα",
    "TCRb": "TCRβ",
    "TCRg": "TCRγ",
    "TCRd": "TCRδ",
}


parser = PDB.PDBParser(QUIET=True)


def _norm(c):
    """Normalizes to a file name keeping the Greek letters (TCRα/β/γ/δ): only
    separators/punctuation (e.g. '|', space) become '_'."""
    return re.sub(r"[^\w]+", "_", str(c)).strip("_")


def _fix_tcr_greek_letters(binder_class):
    if pd.isna(binder_class):
        return binder_class
    tokens = str(binder_class).split("|")
    tokens = [TCR_GREEK_LETTER_MAP.get(t, t) for t in tokens]
    return "|".join(tokens)


# TCR chains that, when they appear only with each other, are merged into the
# single category "TCR". A chimeric binder such as TCRα|VHH has a token outside
# this set and keeps its own category.
TCR_CHAIN_TOKENS = {"TCRα", "TCRβ", "TCRγ", "TCRδ"}


def _collapse_tcr_binder_class(binder_class):
    if pd.isna(binder_class):
        return binder_class
    tokens = str(binder_class).split("|")
    if tokens and all(t in TCR_CHAIN_TOKENS for t in tokens):
        return "TCR"
    return binder_class


# Additional binder_class merges: variants/subtypes of the same binder form a
# single category.
#   - Echo 11 / Echo 18 / Echo 30 (echovirus serotypes) -> "Echo"
#   - Synthetic PfEMP1 -> "PfEMP1"
#   - ALB|AbH -> "ALB"
BINDER_CLASS_COLLAPSE_MAP = {
    "Echo 11": "Echo",
    "Echo 18": "Echo",
    "Echo 30": "Echo",
    "Echo 6": "Echo",
    "Synthetic PfEMP1": "PfEMP1",
    "ALB|AbH": "ALB",
}


def _collapse_binder_class_variants(binder_class):
    if pd.isna(binder_class):
        return binder_class
    return BINDER_CLASS_COLLAPSE_MAP.get(binder_class, binder_class)


# ============================================================================
# 1) Canonical population + all (supergroup, binder_class) groups
# ============================================================================
def load_canonical_categories(category_csv_path=CATEGORY_CSV,
                              supplement_csv_path=SUPPLEMENT_CSV):
    df_cat = pd.read_csv(category_csv_path)
    df_cat["pdb_id"] = df_cat["pdb_id"].astype(str).str.lower()
    df_cat["rosetta_missing"] = False

    df_supp = pd.read_csv(supplement_csv_path)
    df_supp["pdb_id"] = df_supp["pdb_id"].astype(str).str.lower()
    dup = set(df_supp["pdb_id"]) & set(df_cat["pdb_id"])
    assert not dup, f"supplement repeats pdb_id of {category_csv_path}: {sorted(dup)}"
    # gene_name of the supplement goes in its own column: the merge with
    # ANNOTATIONS_CSV (step9) in get_supergroup_binder_class_groups() has
    # priority, and this one is the fallback for structures without a gene there.
    df_supp = df_supp.rename(columns={"gene_name": "gene_name_supp"}).drop(columns=["note"])
    df_cat = pd.concat([df_cat, df_supp], ignore_index=True)

    for pdb_id, binder_class in BINDER_CLASS_OVERRIDE.items():
        df_cat.loc[df_cat["pdb_id"] == pdb_id, "binder_class"] = binder_class

    df_cat["binder_class"] = df_cat["binder_class"].apply(
        lambda x: "|".join(sorted(str(x).split("|"))) if pd.notna(x) else x
    )
    df_cat["binder_class"] = df_cat["binder_class"].apply(_fix_tcr_greek_letters)
    df_cat["binder_class"] = df_cat["binder_class"].apply(_collapse_tcr_binder_class)
    df_cat["binder_class"] = df_cat["binder_class"].apply(_collapse_binder_class_variants)

    df_cat = df_cat[df_cat["dG_total"].between(-200, 0) | df_cat["rosetta_missing"]]
    df_cat = df_cat[df_cat["interface_type"] == INTERFACE_TYPE_MAIN].copy()
    df_cat = df_cat.drop_duplicates("pdb_id", keep="first")

    if EXCLUDE_PDB_IDS:
        exclude_set = {p.strip().lower() for p in EXCLUDE_PDB_IDS}
        df_cat = df_cat[~df_cat["pdb_id"].isin(exclude_set)].copy()

    return df_cat


def get_supergroup_binder_class_groups(category_csv_path=CATEGORY_CSV,
                                        annotations_csv_path=ANNOTATIONS_CSV):
    """Returns (df_cat_with_gene_and_supergroup, groups), where groups is a list
    of dicts {supergroup, binder_class, members(list[pdb_id])}."""
    df_cat = load_canonical_categories(category_csv_path)

    annotations = pd.read_csv(annotations_csv_path)[["pdb_id", "gene_name"]]
    annotations["pdb_id"] = annotations["pdb_id"].astype(str).str.lower()

    df_cat = df_cat.merge(annotations, on="pdb_id", how="left")
    df_cat["gene_name"] = df_cat["gene_name"].fillna(df_cat["gene_name_supp"])
    df_cat["supergroup"] = df_cat["gene_name"].map(SUPERGROUP_MAP).fillna(df_cat["gene_name"])

    groups = []
    for (supergroup, binder_class), sub in df_cat.groupby(["supergroup", "binder_class"]):
        groups.append({
            "supergroup": supergroup,
            "binder_class": binder_class,
            "members": sub["pdb_id"].tolist(),
        })
    groups.sort(key=lambda g: (g["supergroup"], g["binder_class"]))
    return df_cat, groups


# ============================================================================
# 2) Choice of the target PDB (a member that is the representative of its gene
#    -> the member most similar, via TMalign, to the representative of its gene)
# ============================================================================
def load_representative_lookup(representatives_csv_path=REPRESENTATIVES_CSV):
    df_reps = pd.read_csv(representatives_csv_path)
    df_reps["pdb"] = df_reps["pdb"].astype(str).str.lower()

    lookup = {}
    for _, row in df_reps.iterrows():
        gene = row["gene_name"] if pd.notna(row["gene_name"]) else row["mapped_class"]
        lookup[gene] = row["pdb"]
    return lookup


def pick_direct_target_pdb(members, member_gene, rep_lookup):
    """Criterion 1: a group member that is itself the representative of its
    gene. Returns (pdb, True) if found, else (None, False). Tie between genes:
    the gene with more members in the group."""
    direct = [m for m in members if rep_lookup.get(member_gene.get(m)) == m]
    if not direct:
        return None, False
    counts = Counter(member_gene[m] for m in members)
    direct.sort(key=lambda m: -counts[member_gene[m]])
    return direct[0], True


# ============================================================================
# 3) Structure / contact / TMalign helpers
# ============================================================================
def get_chain_A_ca_residues(model):
    if "A" not in model:
        return []
    return [r for r in model["A"].get_residues() if "CA" in r]


def get_ligand_chain_ids(pdb_id, model, contacts, from_ligands_dir):
    if from_ligands_dir:
        return [c.id for c in model if c.id != "A"]
    rows = contacts[
        (contacts["pdb_id"] == pdb_id) &
        (contacts["probable_type"].isin(LIGAND_TYPES))
    ]
    return sorted(rows["raw_chain"].unique().tolist())


def get_ligand_residues(model, ligand_chain_ids):
    residues = []
    for chain_id in ligand_chain_ids:
        if chain_id in model:
            residues.extend(list(model[chain_id].get_residues()))
    return residues


def get_binder_chains_for_pdb(pdb_id, row, contacts):
    chs = contacts[
        (contacts["pdb_id"] == pdb_id) &
        (contacts["probable_type"] == "binder")
    ]["raw_chain"].unique().tolist()
    if not chs and pd.notna(row.get("interface_string", np.nan)):
        chs = list(row["interface_string"].split("_")[1])
    return chs


def get_mhc_interface_flags(model, binder_chains, ca_residues):
    binder_atoms = []
    for ch in binder_chains:
        if ch in model:
            binder_atoms.extend(list(model[ch].get_atoms()))
    if not binder_atoms:
        return np.zeros(len(ca_residues), dtype=bool)

    ns = NeighborSearch(binder_atoms)
    flags = np.zeros(len(ca_residues), dtype=bool)
    for i, res in enumerate(ca_residues):
        n_contacts = sum(
            1 for atom in res.get_atoms()
            if ns.search(atom.get_vector().get_array(), CONTACT_CUTOFF)
        )
        flags[i] = n_contacts >= MIN_CONTACTS
    return flags


class _ResidueListSelect(PDB.Select):
    def __init__(self, residues):
        self.residue_set = set(residues)

    def accept_residue(self, residue):
        return residue in self.residue_set


def extract_chain_A_pdb(pdb_id, structure_full, ca_residues, cache, suffix="_chainA.pdb"):
    key = (pdb_id, suffix)
    if key in cache:
        return cache[key]
    out_path = os.path.join(TMP_CHAIN_DIR, f"{pdb_id}{suffix}")
    io = PDBIO()
    io.set_structure(structure_full)
    io.save(out_path, select=_ResidueListSelect(ca_residues))
    cache[key] = out_path
    return out_path


def run_tmalign(pdb1_path, pdb2_path):
    try:
        result = subprocess.run(
            [TMALIGN_BIN, pdb1_path, pdb2_path],
            capture_output=True, text=True, timeout=120,
        )
    except Exception:
        return None

    out = result.stdout
    if not out:
        return None

    m = re.search(r"Aligned length=\s*(\d+),\s*RMSD=\s*([\d.]+)", out)
    if not m:
        return None
    rmsd = float(m.group(2))

    lines = out.splitlines()
    align_start = None
    for i, line in enumerate(lines):
        if "denotes" in line:
            align_start = i + 1
            break
    if align_start is None or align_start + 2 >= len(lines):
        return {"rmsd": rmsd, "seq1": None, "match": None, "seq2": None}

    seq1 = lines[align_start]
    match = lines[align_start + 1]
    seq2 = lines[align_start + 2]
    return {"rmsd": rmsd, "seq1": seq1, "match": match, "seq2": seq2}


def alignment_correspondence(seq1, seq2):
    pairs = []
    idx1 = idx2 = 0
    for c1, c2 in zip(seq1, seq2):
        if c1 != "-" and c2 != "-":
            pairs.append((idx1, idx2))
        if c1 != "-":
            idx1 += 1
        if c2 != "-":
            idx2 += 1
    return pairs


def load_member(pdb_id, structure_cache, ca_residues_cache, chain_paths_cache):
    if pdb_id in structure_cache:
        return structure_cache[pdb_id], ca_residues_cache[pdb_id]
    fpath = os.path.join(COMPLEXES_DIR, f"{pdb_id}_mhc_complex.pdb")
    if not os.path.exists(fpath):
        return None, None
    try:
        structure_full = parser.get_structure(pdb_id, fpath)
    except Exception:
        return None, None
    model = structure_full[0]
    ca_residues = get_chain_A_ca_residues(model)
    if len(ca_residues) < 3:
        return None, None
    structure_cache[pdb_id] = structure_full
    ca_residues_cache[pdb_id] = ca_residues
    extract_chain_A_pdb(pdb_id, structure_full, ca_residues, chain_paths_cache, "_chainA.pdb")
    return structure_full, ca_residues


def get_generic_chainA_path(pdb_id, cache):
    """Chain A of any PDB (representative or member), trying COMPLEXES_DIR ->
    LIGANDS_DIR -> GROOVE_ONLY_DIR in this order. Used to compare a member to
    the representative of its gene, which may have no crystallized binder."""
    if pdb_id in cache:
        return cache[pdb_id]
    for base_dir, suffix in ((COMPLEXES_DIR, "_mhc_complex.pdb"),
                              (LIGANDS_DIR, "_mhc_ligands.pdb"),
                              (GROOVE_ONLY_DIR, "_mhc_groove.pdb")):
        fpath = os.path.join(base_dir, f"{pdb_id}{suffix}")
        if not os.path.exists(fpath):
            continue
        try:
            structure_full = parser.get_structure(pdb_id, fpath)
        except Exception:
            continue
        model = structure_full[0]
        ca_residues = get_chain_A_ca_residues(model)
        if len(ca_residues) < 3:
            continue
        out_path = os.path.join(TMP_CHAIN_DIR, f"{pdb_id}_generic_chainA.pdb")
        io = PDBIO()
        io.set_structure(structure_full)
        io.save(out_path, select=_ResidueListSelect(ca_residues))
        cache[pdb_id] = out_path
        return out_path
    cache[pdb_id] = None
    return None


def pick_fallback_target_pdb(members, member_gene, rep_lookup,
                              structure_cache, ca_residues_cache,
                              chain_paths_cache, generic_chainA_cache):
    """Criterion 2: the group member structurally most similar (TMalign, lowest
    RMSD) to the representative of its OWN gene (or of the parent gene, via
    REP_FALLBACK_GENE, for SC/chimeric variants)."""
    best_pdb, best_rmsd = None, None
    for member_pdb in members:
        gene = member_gene.get(member_pdb)
        own_rep_gene = REP_FALLBACK_GENE.get(gene, gene)
        own_rep_pdb = rep_lookup.get(own_rep_gene)
        if not own_rep_pdb:
            continue

        member_structure_full, _ = load_member(
            member_pdb, structure_cache, ca_residues_cache, chain_paths_cache
        )
        if member_structure_full is None:
            continue
        member_chain_path = chain_paths_cache[(member_pdb, "_chainA.pdb")]

        rep_chain_path = get_generic_chainA_path(own_rep_pdb, generic_chainA_cache)
        if rep_chain_path is None:
            continue

        align = run_tmalign(member_chain_path, rep_chain_path)
        if align is None:
            continue

        if best_rmsd is None or align["rmsd"] < best_rmsd:
            best_rmsd, best_pdb = align["rmsd"], member_pdb

    return best_pdb, best_rmsd


def load_target_structure(pdb_id, contacts):
    """Tries COMPLEXES_DIR, then LIGANDS_DIR, then GROOVE_ONLY_DIR."""
    for base_dir, suffix in ((COMPLEXES_DIR, "_mhc_complex.pdb"),
                              (LIGANDS_DIR, "_mhc_ligands.pdb"),
                              (GROOVE_ONLY_DIR, "_mhc_groove.pdb")):
        fpath = os.path.join(base_dir, f"{pdb_id}{suffix}")
        if not os.path.exists(fpath):
            continue
        try:
            structure_full = parser.get_structure(pdb_id, fpath)
        except Exception:
            continue
        model = structure_full[0]
        ca_residues = get_chain_A_ca_residues(model)
        if len(ca_residues) < 3:
            continue
        ligand_chain_ids = get_ligand_chain_ids(
            pdb_id, model, contacts, from_ligands_dir=(base_dir == LIGANDS_DIR)
        )
        ligand_residues = get_ligand_residues(model, ligand_chain_ids)
        chain_path = os.path.join(TMP_CHAIN_DIR, f"{pdb_id}_target_chainA.pdb")
        io = PDBIO()
        io.set_structure(structure_full)
        io.save(chain_path, select=_ResidueListSelect(ca_residues))
        return structure_full, ca_residues, ligand_residues, chain_path, base_dir
    return None, None, None, None, None


# ============================================================================
# 4) Loop principal
# ============================================================================
def main():
    os.makedirs(OUTPUT_BFACTOR_DIR, exist_ok=True)
    os.makedirs(TMP_CHAIN_DIR, exist_ok=True)
    df_cat, groups = get_supergroup_binder_class_groups()
    rep_lookup = load_representative_lookup()
    member_gene = dict(zip(df_cat["pdb_id"], df_cat["gene_name"]))

    contacts = pd.read_csv(CHAIN_INV_CSV)
    contacts["pdb_id"] = contacts["pdb_id"].astype(str).str.lower()

    print(f"(supergroup, binder_class) groups to process: {len(groups)}\n")

    structure_cache, ca_residues_cache, chain_paths_cache = {}, {}, {}
    generic_chainA_cache = {}

    for group in groups:
        supergroup = group["supergroup"]
        binder_class = group["binder_class"]
        members = group["members"]

        target_pdb, used_official_rep = pick_direct_target_pdb(
            members, member_gene, rep_lookup
        )
        fallback_rmsd = None
        if target_pdb is None:
            target_pdb, fallback_rmsd = pick_fallback_target_pdb(
                members, member_gene, rep_lookup,
                structure_cache, ca_residues_cache, chain_paths_cache,
                generic_chainA_cache,
            )

        tag = f"[{supergroup} / {binder_class}]"

        if target_pdb is None:
            print(f"{tag} members={len(members)} | WARNING: no target could be "
                  f"determined (no representative and no valid TMalign), skipping.\n")
            continue

        if used_official_rep:
            origin = f"representative of its gene: ({member_gene[target_pdb]})"
        else:
            origin = f"TMalign fallback (RMSD={fallback_rmsd:.2f} to the rep. of its gene)"
        print(f"{tag} members={len(members)} | B-factor target = {target_pdb} ({origin})")

        target_structure_full, target_ca_residues, target_ligand_residues, target_chain_path, target_source_dir = \
            load_target_structure(target_pdb, contacts)

        if target_structure_full is None:
            print(f"{tag} WARNING: target PDB {target_pdb} not found in "
                  f"{COMPLEXES_DIR}/, {LIGANDS_DIR}/ or {GROOVE_ONLY_DIR}/, skipping.\n")
            continue

        n_res_target = len(target_ca_residues)
        hit_counts = np.zeros(n_res_target, dtype=int)
        n_valid_members = 0

        for member_pdb in members:
            member_structure_full, member_ca_residues = load_member(
                member_pdb, structure_cache, ca_residues_cache, chain_paths_cache
            )
            if member_structure_full is None:
                continue
            member_chain_path = chain_paths_cache[(member_pdb, "_chainA.pdb")]

            row_match = df_cat[df_cat["pdb_id"] == member_pdb].iloc[0]
            binder_chains = get_binder_chains_for_pdb(member_pdb, row_match, contacts)
            if not binder_chains:
                continue

            member_flags = get_mhc_interface_flags(
                member_structure_full[0], binder_chains, member_ca_residues
            )

            align = run_tmalign(member_chain_path, target_chain_path)
            if align is None or align["seq1"] is None:
                continue

            correspondence = alignment_correspondence(align["seq1"], align["seq2"])
            if not correspondence:
                continue

            n_valid_members += 1
            matched_target_indices = set()
            for idx_member, idx_target in correspondence:
                if idx_member < len(member_flags) and member_flags[idx_member]:
                    if idx_target < n_res_target:
                        matched_target_indices.add(idx_target)
            for j in matched_target_indices:
                hit_counts[j] += 1

        if n_valid_members == 0:
            print(f"{tag} WARNING: no member could be aligned, skipping the B-factor.\n")
            continue

        pct_contact = (hit_counts / n_valid_members) * 100.0
        print(f"{tag} aligned members = {n_valid_members} | "
              f"residues with >0% contact = {(pct_contact > 0).sum()} / {n_res_target} | "
              f"max % = {pct_contact.max():.1f}")

        res_to_pct = {res: pct_contact[i] for i, res in enumerate(target_ca_residues)}
        for res in target_ca_residues:
            pct = res_to_pct[res]
            for atom in res.get_atoms():
                atom.set_bfactor(float(pct))

        io = PDBIO()
        io.set_structure(target_structure_full)
        out_name = f"{_norm(supergroup)}_{_norm(binder_class)}_{target_pdb}_bfactor.pdb"
        out_path = os.path.join(OUTPUT_BFACTOR_DIR, out_name)
        io.save(out_path, select=_ResidueListSelect(target_ca_residues + target_ligand_residues))
        print(f"{tag} saved -> {out_path}\n")

    print("Done.")


if __name__ == "__main__":
    main()
