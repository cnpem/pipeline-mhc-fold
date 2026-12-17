"""B-factor = contact frequency with the binder, on the representative of each MHC gene.

Representatives: analysis/redundancy/top1_representatives_tm_score.csv. The
members of each group are aligned to the representative with TMalign. Output:
  results/contact_bfactor/gene/bfactor_representatives/<group>_<pdb>_bfactor.pdb
  cache/chainA_representatives/  (<pdb>_chainA.pdb, <pdb>_rep_chainA.pdb; input of
                                  `run.py electrostatics` for groups without interface)"""
from Bio import PDB
from Bio.PDB import NeighborSearch  # noqa: F401

from analysis.common import paths
from analysis.binders.population import load_interface_population

OUT = paths.RESULTS / "contact_bfactor" / "gene"
COMPLEXES_DIR = str(paths.MHC_BINDER_DIR)
parser = PDB.PDBParser(QUIET=True)


def bfactor_by_gene_representative():
    global ANNOTATIONS_CSV, COMPLEXES_DIR, CONTACT_CUTOFF, GROOVE_ONLY_DIR, LIGANDS_DIR, LIGAND_TYPES, MIN_CONTACTS, NeighborSearch
    global OUTPUT_BFACTOR_DIR, PDB, PDBIO, REPRESENTATIVES_CSV, TMALIGN_BIN, TMP_CHAIN_DIR, _, _ResidueListSelect
    global _annotations, _norm, _normalize_gene, align, alignment_correspondence, analysis_group, atom, binder_chains
    global ca_residues_cache, chain_paths_cache, correspondence, df_iface, df_reps, extract_chain_A_pdb, gene_tag, get_binder_chains_for_pdb
    global get_chain_A_ca_residues, get_ligand_chain_ids, get_ligand_residues, get_mhc_interface_flags, hit_counts, idx_member, idx_rep, io
    global j, load_member, load_representative, mapped_not_in_iface, matched_rep_indices, member_ca_residues, member_chain_path, member_flags
    global member_pdb, member_pdbs_all, member_rows, member_structure_full, mhc_class, missing_gene, n_res_rep, n_valid_members
    global np, os, out_path, pct, pct_contact, pd, re, rep_ca_residues
    global rep_chain_path, rep_gene, rep_ligand_residues, rep_pdb, rep_row, rep_source_dir, rep_structure_full, res
    global res_to_pct, row_match, run_tmalign, structure_cache, subprocess
    # ============================================================
    # Within-group contact frequency at the interface, mapped as B-factor on
    # the representative of each group.
    #
    # Output: CHAIN A (MHC) with the B-factor, PLUS the groove ligand(s)
    # (peptide/lipid), kept as in the source structure as a visual reference.
    # The binder chains are not written.
    #
    # Member pool per GENE: each analysis_group of the representatives table
    # has its own gene_name when the mhc_class spans several genes ("HLA
    # Class Ia" = HLA-A/B/C, "HLA Class Ib" = HLA-E/F/G, "CD1" = CD1a/b/c/d,
    # "MIC" = MICA/MICB). The members used for pct_contact are filtered by
    # that gene, not only by mhc_class, so a gene without any binder of its
    # own (e.g. HLA-G, HLA-F) does not take the contacts of another gene of
    # its class. Construct variants ("_SC" = single-chain, "_chimera") are
    # normalized to the base gene (HLA-B_SC counts as HLA-B, CD1c_SC as CD1c,
    # CD1d_chimera as CD1d).
    # ============================================================

    import os
    import re
    import subprocess

    import numpy as np
    import pandas as pd
    from Bio import PDB
    from Bio.PDB import PDBIO, NeighborSearch

    # ---------------- FLAGS / PATHS ----------------
    COMPLEXES_DIR       = str(paths.MHC_BINDER_DIR)              # *_mhc_complex.pdb of each group member (MHC + binder [+ ligand])
    LIGANDS_DIR         = str(paths.MHC_LIGANDS_DIR)             # *_mhc_ligands.pdb: MHC + groove ligand, NO binder
    GROOVE_ONLY_DIR      = str(paths.MHC_ONLY_DIR)               # *_mhc_groove.pdb: MHC alone, no ligand and no binder
    OUTPUT_BFACTOR_DIR  = str(OUT / "bfactor_representatives")
    TMP_CHAIN_DIR       = str(paths.cache("chainA_representatives"))           # cache of extracted chain A, per pdb_id
    CONTACT_CUTOFF      = 5.0    # Å, binder-MHC contact criterion
    MIN_CONTACTS        = 2      # minimum number of contacting atoms for an "interface" residue
    TMALIGN_BIN         = "TMalign"
    REPRESENTATIVES_CSV = str(paths.REPRESENTATIVES_CSV)   # representatives (per analysis_group)
    ANNOTATIONS_CSV     = str(paths.STEP9_CSV)  # source of gene_name per pdb_id

    # chain_inventory types that count as groove ligand (antigenic peptide, CD1
    # lipid/glycolipid, or unidentified ligand), i.e. neither MHC nor binder.
    LIGAND_TYPES = {"peptide", "lipid_or_glycolipid", "unknown_ligand"}

    os.makedirs(OUTPUT_BFACTOR_DIR, exist_ok=True)
    os.makedirs(TMP_CHAIN_DIR, exist_ok=True)

    assert "mhc_class" in df_iface.columns, "df_iface must have the column 'mhc_class'"


    def _norm(c):
        return re.sub(r"[^A-Za-z0-9]+", "_", str(c)).strip("_")


    def _normalize_gene(gene):
        """Removes construct-variant suffixes (single-chain, chimera), so that the
        member counts for the pool of its base gene, e.g. 'HLA-B_SC' ->
        'HLA-B', 'CD1c_SC' -> 'CD1c', 'CD1d_chimera' -> 'CD1d'."""
        if pd.isna(gene):
            return gene
        gene = str(gene)
        for suffix in ("_chimera", "_SC"):
            if gene.endswith(suffix):
                return gene[: -len(suffix)]
        return gene


    # ---------------- gene_name per pdb_id (filters the pool by gene) -------
    if "gene_name" not in df_iface.columns:
        _annotations = pd.read_csv(ANNOTATIONS_CSV)[["pdb_id", "gene_name"]]
        _annotations["pdb_id"] = _annotations["pdb_id"].str.lower()
        df_iface = df_iface.merge(_annotations, on="pdb_id", how="left")
        # fallback for supplement structures without a gene in step9 (SUPP_GENE)
        df_iface["gene_name"] = df_iface["gene_name"].fillna(df_iface["pdb_id"].map(SUPP_GENE))
        missing_gene = df_iface["gene_name"].isna().sum()
        if missing_gene:
            print(f"WARNING: {missing_gene} row(s) of df_iface without gene_name in {ANNOTATIONS_CSV} "
                  f"(pdb_id not found in the annotations).")
    df_iface["gene_name_norm"] = df_iface["gene_name"].apply(_normalize_gene)


    def get_chain_A_ca_residues(model):
        """Chain A residues with a CA, in file order. Includes modified amino acids
        written as HETATM (e.g. CGU/CGL/MSE), which are part of the backbone."""
        if "A" not in model:
            return []
        return [r for r in model["A"].get_residues() if "CA" in r]


    def get_ligand_chain_ids(pdb_id, model, from_ligands_dir):
        """Chains of the groove ligand (peptide/lipid), kept in the output structure.

        In LIGANDS_DIR files there is only MHC (chain A) + ligand: every chain
        other than 'A' is a ligand. In the full complexes (COMPLEXES_DIR) the
        chain inventory ("contacts") tells ligand from binder.
        """
        if from_ligands_dir:
            return [c.id for c in model if c.id != "A"]
        rows = contacts[
            (contacts["pdb_id"] == pdb_id) &
            (contacts["probable_type"].isin(LIGAND_TYPES))
        ]
        return sorted(rows["raw_chain"].unique().tolist())


    def get_ligand_residues(model, ligand_chain_ids):
        """All residues (ATOM and HETATM) of the ligand chains, with their B-factors
        unchanged."""
        residues = []
        for chain_id in ligand_chain_ids:
            if chain_id in model:
                residues.extend(list(model[chain_id].get_residues()))
        return residues


    def get_binder_chains_for_pdb(pdb_id, row):
        # Binder chains: see get_binder_chains(). The groove peptide is excluded:
        # contact here is always binder<->MHC.
        return get_binder_chains(pdb_id, row)


    def get_mhc_interface_flags(model, binder_chains, ca_residues):
        """Boolean per residue (chain A): >= MIN_CONTACTS atoms in contact with the binder."""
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


    def extract_chain_A_pdb(pdb_id, structure_full, ca_residues, cache):
        """Writes only the chain A residues (the list used for the flags) to a
        temporary PDB for TMalign. Cached per pdb_id."""
        if pdb_id in cache:
            return cache[pdb_id]
        out_path = os.path.join(TMP_CHAIN_DIR, f"{pdb_id}_chainA.pdb")
        io = PDBIO()
        io.set_structure(structure_full)
        io.save(out_path, select=_ResidueListSelect(ca_residues))
        cache[pdb_id] = out_path
        return out_path


    def run_tmalign(pdb1_path, pdb2_path):
        """Runs TMalign(pdb1, pdb2) and returns a dict with the rmsd and the 3 alignment
        lines (seq1, match, seq2), or None on failure."""
        try:
            result = subprocess.run(
                [TMALIGN_BIN, pdb1_path, pdb2_path],
                capture_output=True, text=True, timeout=120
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

        seq1  = lines[align_start]
        match = lines[align_start + 1]
        seq2  = lines[align_start + 2]

        return {"rmsd": rmsd, "seq1": seq1, "match": match, "seq2": seq2}


    def alignment_correspondence(seq1, seq2):
        """From the two aligned sequences of TMalign ('-' = gap), returns a list of
        0-based pairs (idx_seq1, idx_seq2) in the order of each chain (gaps not
        counted)."""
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


    chain_paths_cache   = {}
    structure_cache     = {}
    ca_residues_cache   = {}

    def load_member(pdb_id):
        """Loads (once) the structure of a group MEMBER. Requires the complex with
        binder (COMPLEXES_DIR), the source of the contacts; a member without a
        binder has no contact to contribute and would dilute the mean."""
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
        structure_cache[pdb_id]   = structure_full
        ca_residues_cache[pdb_id] = ca_residues
        extract_chain_A_pdb(pdb_id, structure_full, ca_residues, chain_paths_cache)
        return structure_full, ca_residues


    def load_representative(pdb_id):
        """Loads the REPRESENTATIVE structure, trying in order:
          1) the full complex (COMPLEXES_DIR, with binder [+ ligand]);
          2) the MHC + groove ligand (LIGANDS_DIR);
          3) the MHC alone (GROOVE_ONLY_DIR).
        The representative is only the canvas for the contact frequency computed
        from the MEMBERS, so it does not need a binder. Its ligand, if any, is
        kept as a visual reference of the groove.

        It does not share the cache of load_member: a representative loaded
        without a binder must not be reused as a group member.
        """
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
                pdb_id, model, from_ligands_dir=(base_dir == LIGANDS_DIR)
            )
            ligand_residues = get_ligand_residues(model, ligand_chain_ids)
            chain_path = os.path.join(TMP_CHAIN_DIR, f"{pdb_id}_rep_chainA.pdb")
            io = PDBIO()
            io.set_structure(structure_full)
            io.save(chain_path, select=_ResidueListSelect(ca_residues))
            return structure_full, ca_residues, ligand_residues, chain_path, base_dir
        return None, None, None, None, None


    # ---------------- loads the representatives ----------------
    # One representative per analysis_group ("HLA Class Ia / HLA-A" and
    # "HLA Class Ia / HLA-B" have DIFFERENT ones); each takes the member pool of
    # its own gene within the mhc_class.
    df_reps = pd.read_csv(REPRESENTATIVES_CSV)
    df_reps["pdb"] = df_reps["pdb"].astype(str).str.lower()

    mapped_not_in_iface = sorted(set(df_reps["mapped_class"]) - set(df_iface["mhc_class"].dropna().unique()))
    if mapped_not_in_iface:
        print(f"WARNING: mapped_class of the representatives CSV without a match in df_iface['mhc_class']: {mapped_not_in_iface}\n")

    print(f"Representatives loaded: {len(df_reps)} groups "
          f"(covering {df_reps['mapped_class'].nunique()} distinct mhc_class values)\n")

    for _, rep_row in df_reps.iterrows():
        analysis_group = rep_row["analysis_group"]
        mhc_class      = rep_row["mapped_class"]
        rep_gene       = rep_row["gene_name"] if pd.notna(rep_row.get("gene_name")) else None
        rep_pdb        = rep_row["pdb"]
        gene_tag       = rep_gene if rep_gene is not None else "(no split by gene)"

        # Member pool: restricted to the mhc_class and, when the analysis_group
        # has its own gene, to that gene.
        member_rows = df_iface[df_iface["mhc_class"] == mhc_class]
        if rep_gene is not None:
            member_rows = member_rows[member_rows["gene_name_norm"] == rep_gene]
        member_pdbs_all = member_rows["pdb_id"].unique().tolist()

        print(f"[{analysis_group}] representative = {rep_pdb} | gene={gene_tag} | "
              f"members in df_iface (mhc_class={mhc_class}, gene={gene_tag}) = {len(member_pdbs_all)}")

        if not member_pdbs_all:
            print(f"[{analysis_group}] WARNING: no member of gene {gene_tag!r} has a 'full' interface "
                  f"(with binder) in df_iface -- no contact to map for this gene, "
                  f"skipping.\n")
            continue

        rep_structure_full, rep_ca_residues, rep_ligand_residues, rep_chain_path, rep_source_dir = load_representative(rep_pdb)
        if rep_structure_full is None:
            print(f"[{analysis_group}] WARNING: representative {rep_pdb} not found in "
                  f"{COMPLEXES_DIR}/, {LIGANDS_DIR}/ or {GROOVE_ONLY_DIR}/ (or invalid structure), skipping.\n")
            continue
        if rep_source_dir == LIGANDS_DIR:
            print(f"[{analysis_group}] representative {rep_pdb} has no crystallized binder -- "
                  f"using the MHC + ligand of {LIGANDS_DIR}/ as the template for the B-factor "
                  f"({len(rep_ligand_residues)} ligand residues kept).")
        elif rep_source_dir == GROOVE_ONLY_DIR:
            print(f"[{analysis_group}] representative {rep_pdb} has no crystallized binder or ligand -- "
                  f"using the MHC alone of {GROOVE_ONLY_DIR}/ as the template for the B-factor.")
        elif rep_ligand_residues:
            print(f"[{analysis_group}] ligand kept from {COMPLEXES_DIR}/ "
                  f"({len(rep_ligand_residues)} residues).")
        n_res_rep = len(rep_ca_residues)

        # ---------------- aligns each member (TMalign) to the representative ----------------
        hit_counts      = np.zeros(n_res_rep, dtype=int)
        n_valid_members = 0

        for member_pdb in member_pdbs_all:

            member_structure_full, member_ca_residues = load_member(member_pdb)
            if member_structure_full is None:
                continue
            member_chain_path = chain_paths_cache[member_pdb]

            row_match = member_rows[member_rows["pdb_id"] == member_pdb].iloc[0]
            binder_chains = get_binder_chains_for_pdb(member_pdb, row_match)
            if not binder_chains:
                continue

            member_flags = get_mhc_interface_flags(
                member_structure_full[0], binder_chains, member_ca_residues
            )

            # order: pdb1=member, pdb2=rep -> idx1 refers to the member, idx2 to the representative
            align = run_tmalign(member_chain_path, rep_chain_path)
            if align is None or align["seq1"] is None:
                continue

            correspondence = alignment_correspondence(align["seq1"], align["seq2"])
            if not correspondence:
                continue

            n_valid_members += 1

            matched_rep_indices = set()
            for idx_member, idx_rep in correspondence:
                if idx_member < len(member_flags) and member_flags[idx_member]:
                    if idx_rep < n_res_rep:
                        matched_rep_indices.add(idx_rep)

            for j in matched_rep_indices:
                hit_counts[j] += 1

        if n_valid_members == 0:
            print(f"[{analysis_group}] WARNING: no member could be aligned, skipping the B-factor.\n")
            continue

        pct_contact = (hit_counts / n_valid_members) * 100.0
        print(f"[{analysis_group}] aligned members = {n_valid_members} | "
              f"residues with >0% contact = {(pct_contact > 0).sum()} / {n_res_rep} | "
              f"max % = {pct_contact.max():.1f}")

        # ---------------- writes the B-factor and saves chain A + ligand of the representative ----------------
        res_to_pct = {res: pct_contact[i] for i, res in enumerate(rep_ca_residues)}

        for res in rep_ca_residues:
            pct = res_to_pct[res]
            for atom in res.get_atoms():
                atom.set_bfactor(float(pct))
        # The ligand (rep_ligand_residues) keeps the B-factor of the source file.
        io = PDBIO()
        io.set_structure(rep_structure_full)
        out_path = os.path.join(OUTPUT_BFACTOR_DIR, f"{_norm(analysis_group)}_{rep_pdb}_bfactor.pdb")
        io.save(out_path, select=_ResidueListSelect(rep_ca_residues + rep_ligand_residues))
        print(f"[{analysis_group}] saved → {out_path}\n")

    print("Done.")


def run():
    OUT.mkdir(parents=True, exist_ok=True)
    globals().update(load_interface_population())
    bfactor_by_gene_representative()
