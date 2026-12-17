"""Atom-type chord diagrams: binder x (MHC | ligand) contacts per (supergroup x binder_class).

Groups: those of `run.py contact-bfactor --grouping supergroup`. Complexes are protonated
with pdb2pqr/propka (pH 7.4) and cached in cache/protonated_complexes/.

  python analysis/run.py chord-atoms                      # every group
  python analysis/run.py chord-atoms --group HLA-I TCR    # a single group

Output: results/chord_atoms/chord_atoms_<supergroup>_<binder_class>.{png,pdf,svg}"""
import os
import sys

from analysis.common import paths

OUT = paths.RESULTS / "chord_atoms"


# Contact map of the binder with the MHC and the ligand, by atom class.
#
# For a (supergroup, binder_class) group, counts the atom-atom contacts of the
# binder with the MHC (chain A) and with the groove ligand (peptide, lipid or
# small molecule, if any) and draws a chord diagram:
#
# - left half  = binder: the TOP_X_BINDER atom types with most contacts (e.g.
#   O · acidic, H · basic, C · aromatic), inside a black bracket;
# - right half = binder targets: atom types of the MHC and of the ligand, with the
#   same classification (peptide) or a chemical one (lipid / small molecule);
# - curved outer bar on the right = % of the contacts made with the MHC and % with
#   the ligand.
#
# Protonation: the structures have almost no hydrogens, so each complex is
# protonated with PDB2PQR + PROPKA (pH 7.4, PARSE) before the atoms are
# classified. "Acidic/basic residue" thus reflects the actual protonation state
# (neutral Asp/Glu/Lys/His do not count as charged).
#
# Contacts: a residue is at the interface if >= MIN_CONTACTS of its heavy atoms
# are within CONTACT_CUTOFF Å of the partner; the contacts are the atom pairs
# (heavy + polar H) of these residues within CONTACT_CUTOFF Å. Groups with several
# members use the mean number of contacts per structure.


def imports():
    global Counter, FontProperties, LineCollection, LinearSegmentedColormap, Normalize, PDB, ScalarMappable, ThreadPoolExecutor
    global cKDTree, get_supergroup_binder_class_groups, matplotlib, mpatches, np, nx, os, pd
    global plt, re, shutil, subprocess, sys
    import os
    import re
    import shutil
    import subprocess
    import sys
    from collections import Counter
    from concurrent.futures import ThreadPoolExecutor

    import matplotlib
    import matplotlib.pyplot as plt
    import matplotlib.patches as mpatches
    import networkx as nx
    import numpy as np
    import pandas as pd
    from Bio import PDB
    from matplotlib.cm import ScalarMappable
    from matplotlib.collections import LineCollection
    from matplotlib.colors import LinearSegmentedColormap, Normalize
    from matplotlib.font_manager import FontProperties
    from scipy.spatial import cKDTree

    # Group definition shared with binders/contact_bfactor/supergroup.py.
    from analysis.binders.contact_bfactor.supergroup import get_supergroup_binder_class_groups

    matplotlib.rcParams.update({
        "font.family": "sans-serif", "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",
    })


# ---------------- Configuration ----------------


def config():
    global BASE_FONT_SIZE, BINDER_CLASS, CHAIN_INV_CSV, CMAP_CHORDS, COLOR_BINDER, COLOR_FALLBACK, COLOR_LIGAND, COLOR_MHC
    global COLOR_RING, COLOR_TITLE, COMPLEXES_DIR, CONTACT_CUTOFF, CSV_DIR, FONT_BRACKET, FONT_CBAR, FONT_LABEL
    global FONT_PCT, FONT_SUBTITLE, FONT_TITLE, FORCE_FIELD, FORCE_REPROTONATE, GROUP_INDEX, INCLUDE_NONPOLAR_H, LIGAND_ROLE_COLORS
    global LIGAND_TYPES, LIPID_MIN_CHAIN_C, MHC_CHAIN_ID, MIN_CHORD_FRACTION, MIN_CONTACTS, N_WORKERS, OUTPUT_DIR, PDB2PQR_BIN
    global PH, PROTONATED_DIR, RESIDUE_CLASS_COLORS, SUPERGROUP, TARGET_NODES_BY_SHARE, TITRATION_METHOD, TOP_X_BINDER, TOP_X_LIGAND
    global TOP_X_MHC, TOP_X_TARGETS, parser
    # ---------------- Group ----------------
    # GROUP_INDEX = 0 -> first group of get_supergroup_binder_class_groups().
    # SUPERGROUP and BINDER_CLASS, when set, have priority over GROUP_INDEX.
    GROUP_INDEX  = 0
    SUPERGROUP   = 'HLA-I'      # e.g. "CD1"
    BINDER_CLASS = 'TCR'      # e.g. "TCR"

    # ---------------- Paths ----------------
    COMPLEXES_DIR  = str(paths.MHC_BINDER_DIR)
    CSV_DIR        = str(paths.BINDER_DATA)
    CHAIN_INV_CSV  = f"{CSV_DIR}/chain_inventory.csv"
    PROTONATED_DIR = str(paths.CACHE / "protonated_complexes")   # cache: <pdb>_H.pdb (with H) + pqr/ + logs/
    OUTPUT_DIR     = str(OUT)
    MHC_CHAIN_ID   = "A"

    # ---------------- Protonation ----------------
    PDB2PQR_BIN       = shutil.which("pdb2pqr30") or os.path.join(os.path.dirname(sys.executable), "pdb2pqr30")
    FORCE_FIELD       = "PARSE"
    PH                = 7.4
    TITRATION_METHOD  = "propka"
    N_WORKERS         = 3        # each pdb2pqr/propka process uses ~1 GB of RAM
    FORCE_REPROTONATE = False    # True = ignore the cache and run pdb2pqr again

    # ---------------- Contacts ----------------
    CONTACT_CUTOFF     = 4.0     # Å
    MIN_CONTACTS       = 2       # minimum number of contacting heavy atoms for an "interface" residue
    INCLUDE_NONPOLAR_H = False   # False = only H bound to N/O/S (H-bond donors); H on C is redundant with the C
    LIGAND_TYPES       = {"peptide", "lipid_or_glycolipid", "unknown_ligand"}   # probable_type of chain_inventory
    LIPID_MIN_CHAIN_C  = 8       # acyclic chain of >= 8 "pure" C (only C neighbors) => lipid (see classify_ligand_residue)

    # ---------------- Figure ----------------
    TOP_X_BINDER = 10             # number of binder atom types (left half)
    TOP_X_MHC    = 6             # number of MHC atom types (right half, MHC sector)
    TOP_X_LIGAND = 4             # number of ligand atom types (right half, ligand sector)
    # True: the nodes of the right half are split between MHC and ligand in proportion to their contacts
    #       (e.g. 10 nodes and 37.6% of the contacts on the ligand -> 4 ligand + 6 MHC); TOP_X_MHC/TOP_X_LIGAND are ignored.
    # False: uses the fixed TOP_X_MHC and TOP_X_LIGAND.
    TARGET_NODES_BY_SHARE = True
    TOP_X_TARGETS = None         # total nodes of the right half if TARGET_NODES_BY_SHARE (None = same as TOP_X_BINDER)
    MIN_CHORD_FRACTION = 0.10    # chords below 10% of the strongest one are not drawn (0 = draw all)

    BASE_FONT_SIZE = 12
    FONT_LABEL     = BASE_FONT_SIZE + 1
    FONT_BRACKET   = BASE_FONT_SIZE + 5
    FONT_TITLE     = BASE_FONT_SIZE + 8
    FONT_SUBTITLE  = BASE_FONT_SIZE
    FONT_PCT       = BASE_FONT_SIZE + 3
    FONT_CBAR      = BASE_FONT_SIZE

    COLOR_BINDER  = "#111111"
    COLOR_MHC     = "#4F6D8F"
    COLOR_LIGAND  = "#E0902A"
    COLOR_RING    = "#DDDDDD"
    COLOR_TITLE   = "#23408E"    # panel title blue

    # Color of the NAME of each atom type, per class. The 5 residue classes use the AA_GROUP_COLORS of
    # binders/interface_composition.py (Hydrophobic/Aromatic/Neutral/Acidic/Basic).
    RESIDUE_CLASS_COLORS = {
        "aliphatic": "#2F2F2F",   # Hydrophobic
        "aromatic":  "#8C6D1F",   # Aromatic
        "polar":     "#1B5E20",   # Neutral
        "acidic":    "#8B1E3F",   # Acidic
        "basic":     "#005F73",   # Basic
        "backbone":  "#7A7F87",   # medium gray
        "Cys/Met":   "#6A4C93",   # purple (S of Cys/Met)
    }
    LIGAND_ROLE_COLORS = {        # lipid and small molecule (non-peptide ligand)
        ("lipid", "tail"):            "#B5541C",   # rust
        ("lipid", "head"):            "#C2185B",   # magenta
        ("small molecule", "ring"):   "#3D5A80",   # steel blue
        ("small molecule", "chain"):  "#7C8B2A",   # olive
        ("small molecule", "polar"):  "#D1495B",   # coral
        ("small molecule", "other"):  "#6A4C93",   # purple
    }
    COLOR_FALLBACK = "#444444"
    CMAP_CHORDS   = LinearSegmentedColormap.from_list(
        "YlGnBu_trunc", plt.get_cmap("YlGnBu")(np.linspace(0.22, 1.0, 256)))

    os.makedirs(PROTONATED_DIR, exist_ok=True)
    os.makedirs(os.path.join(PROTONATED_DIR, "pqr"), exist_ok=True)
    os.makedirs(os.path.join(PROTONATED_DIR, "logs"), exist_ok=True)
    os.makedirs(OUTPUT_DIR, exist_ok=True)

    parser = PDB.PDBParser(QUIET=True)


# ---------------- 1. Selected group ----------------


def groups():
    global GROUPS, chain_inv, df_cat, group, select_group
    df_cat, GROUPS = get_supergroup_binder_class_groups()

    chain_inv = pd.read_csv(CHAIN_INV_CSV)
    chain_inv["pdb_id"] = chain_inv["pdb_id"].astype(str).str.lower()


    def select_group(supergroup=None, binder_class=None, index=0):
        if supergroup is not None and binder_class is not None:
            for g in GROUPS:
                if g["supergroup"] == supergroup and g["binder_class"] == binder_class:
                    return g
            raise ValueError(f"Group ({supergroup!r}, {binder_class!r}) does not exist. "
                             f"Options: {[(g['supergroup'], g['binder_class']) for g in GROUPS]}")
        return GROUPS[index]


    group = select_group(SUPERGROUP, BINDER_CLASS, GROUP_INDEX)
    print(f"{len(GROUPS)} groups in total. Selected group: {group['supergroup']} / {group['binder_class']} "
          f"({len(group['members'])} structure(s)): {group['members']}")


# ---------------- 2. Protonation (PDB2PQR + PROPKA, pH 7.4) ----------------
# Runs on the WHOLE complex (MHC + binder + ligand), so that the PDB2PQR H-bond
# optimizer sees the real interface environment. The output PDB keeps standard
# residue names, so the protonation state is read from the HYDROGENS present (e.g.
# Glu with HE2 = neutral; His with HD1 and HE2 = His+). Ligands that PDB2PQR does
# not parameterize (lipids, metabolites) pass through unchanged; their
# classification only uses the heavy-atom chemistry (section 3).


def protonation():
    global protonate_complex, protonate_members
    def protonate_complex(pdb_id):
        """Returns (pdb_id, protonated_PDB_path | None, error_message | None)."""
        src = os.path.join(COMPLEXES_DIR, f"{pdb_id}_mhc_complex.pdb")
        out = os.path.join(PROTONATED_DIR, f"{pdb_id}_H.pdb")
        if os.path.exists(out) and not FORCE_REPROTONATE:
            return pdb_id, out, None
        if not os.path.exists(src):
            return pdb_id, None, f"{src} does not exist"

        pqr = os.path.join(PROTONATED_DIR, "pqr", f"{pdb_id}.pqr")
        cmd = [PDB2PQR_BIN, f"--ff={FORCE_FIELD}", f"--with-ph={PH}",
               f"--titration-state-method={TITRATION_METHOD}", "--pdb-output", out, src, pqr]
        try:
            res = subprocess.run(cmd, capture_output=True, text=True, timeout=1800)
        except Exception as exc:
            return pdb_id, None, repr(exc)
        with open(os.path.join(PROTONATED_DIR, "logs", f"{pdb_id}.log"), "w") as fh:
            fh.write("$ " + " ".join(cmd) + "\n" + (res.stdout or "") + (res.stderr or ""))
        if res.returncode != 0 or not os.path.exists(out):
            return pdb_id, None, (res.stderr or "")[-400:]
        return pdb_id, out, None


    def protonate_members(members):
        with ThreadPoolExecutor(max_workers=N_WORKERS) as ex:
            results = list(ex.map(protonate_complex, members))
        paths = {}
        for pdb_id, path, err in results:
            if path is None:
                print(f"  WARNING: protonation failed for {pdb_id}: {err}")
            else:
                paths[pdb_id] = path
        return paths




# ---------------- 3. Atom classification ----------------
# Protein (binder, MHC and peptide ligand): each atom gets "element · class", the
# class coming from the protonation state at pH 7.4:
#
#   backbone   N, CA, C, O, OXT and their H
#   acidic     side chain of DEPROTONATED Asp/Glu (carboxylate)
#   basic      Lys (NH3+), Arg and PROTONATED His (His+)
#   polar      Ser, Thr, Asn, Gln, Cys and the NEUTRAL forms of Asp/Glu/Lys/His
#   aromatic   Phe, Tyr, Trp
#   aliphatic  Ala, Val, Leu, Ile, Met, Pro
#   Cys/Met    the S atom of Cys/Met
#
# Non-peptide ligand: `lipid_or_glycolipid` of chain_inventory also covers MR1
# metabolites (5-OP-RU/6-FP), so each residue is classified by the chemistry of
# its heavy atoms: the bond graph is built from distances and the longest acyclic
# chain of carbons with only carbon neighbors (acyl/sphingoid tail) is measured.
# The lipids of the dataset have chains of 15-25 C; small molecules, <= 4 C.
#
#   lipid / glycolipid -> tail (tail C) and head (glycerol, sugar, phosphate, amide...)
#   small molecule     -> ring C / chain C, polar N and O, others (P, S, halogens)


def atom_classification():
    global AtomTable, BACKBONE_ATOMS, BOND_TOLERANCE, CATEGORY_CODE, CATEGORY_KEYS, COVALENT_RADII, MODIFIED_AA_CLASS, POLAR_HEAVY
    global STD_AA, _KIND_NAME, _KIND_SUFFIX, _SIDECHAIN_CLASS, _longest_path_len, atom_element, category_code, category_color
    global category_label, classify_ligand_residue, element_blocks, is_amino_acid, ligand_graph, ligand_tables, order_by_element, protein_residue_atoms
    global protein_table, sidechain_class
    STD_AA = {"ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
              "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL"}

    # Modified residues found within protein chains of this dataset.
    MODIFIED_AA_CLASS = {
        "CGU": "acidic",     # gamma-carboxyglutamate
        "PCA": "polar",      # pyroglutamate
        "PFF": "aromatic",   # 4-fluoro-Phe
        "F2F": "aromatic",   # 2-fluoro-Phe
        "ABA": "aliphatic",  # 2-aminobutyric acid
        "MSE": "aliphatic",  # selenomethionine
    }

    _SIDECHAIN_CLASS = {
        "ASP": "acidic", "GLU": "acidic", "LYS": "basic", "ARG": "basic", "HIS": "basic",
        "SER": "polar", "THR": "polar", "ASN": "polar", "GLN": "polar", "CYS": "polar",
        "PHE": "aromatic", "TYR": "aromatic", "TRP": "aromatic",
        "ALA": "aliphatic", "VAL": "aliphatic", "LEU": "aliphatic", "ILE": "aliphatic",
        "MET": "aliphatic", "PRO": "aliphatic", "GLY": "aliphatic",
    }
    BACKBONE_ATOMS = {"N", "CA", "C", "O", "OXT"}
    POLAR_HEAVY    = {"N", "O", "S"}
    COVALENT_RADII = {"C": 0.76, "N": 0.71, "O": 0.66, "S": 1.05, "P": 1.07, "F": 0.57,
                      "CL": 1.02, "BR": 1.20, "I": 1.39, "SE": 1.20}
    BOND_TOLERANCE = 0.35


    def atom_element(atom):
        el = (atom.element or "").strip().upper()
        if not el:
            el = re.sub(r"[^A-Za-z]", "", atom.get_id())[:1].upper()
        return el


    def is_amino_acid(resname):
        return resname in STD_AA or resname in MODIFIED_AA_CLASS


    def sidechain_class(resname, atom_names):
        """Side-chain class considering the protonation state (read from the H atoms present)."""
        if resname in MODIFIED_AA_CLASS:
            return MODIFIED_AA_CLASS[resname]
        if resname == "ASP":
            return "polar" if atom_names & {"HD1", "HD2"} else "acidic"
        if resname == "GLU":
            return "polar" if atom_names & {"HE1", "HE2"} else "acidic"
        if resname == "LYS":
            return "basic" if "HZ3" in atom_names else "polar"
        if resname == "HIS":
            return "basic" if {"HD1", "HE2"} <= atom_names else "polar"
        return _SIDECHAIN_CLASS.get(resname)


    def protein_residue_atoms(res):
        """[(atom, element, role)] of a protein residue. H bound to C is omitted (INCLUDE_NONPOLAR_H)."""
        resname = res.get_resname()
        atoms = list(res.get_atoms())
        names = {a.get_id() for a in atoms}
        sc_class = sidechain_class(resname, names)
        heavy = [a for a in atoms if atom_element(a) != "H"]
        heavy_xyz = np.array([a.coord for a in heavy]) if heavy else np.zeros((0, 3))

        out = []
        for a in atoms:
            el = atom_element(a)
            if el == "H":
                if not len(heavy):
                    continue
                d = np.linalg.norm(heavy_xyz - a.coord, axis=1)
                j = int(np.argmin(d))
                if d[j] > 1.3:
                    continue
                parent = heavy[j]
                if atom_element(parent) not in POLAR_HEAVY and not INCLUDE_NONPOLAR_H:
                    continue
                parent_name, parent_el = parent.get_id(), atom_element(parent)
            else:
                parent_name, parent_el = a.get_id(), el

            if parent_name in BACKBONE_ATOMS:
                role = "backbone"
            elif el == "S":
                role = "Cys/Met"
            else:
                role = sc_class
            if role is None:
                continue
            out.append((a, el, role))
        return out


    def _longest_path_len(sub):
        """Number of atoms of the longest path in a forest (double BFS per component)."""
        best = 0
        for comp in nx.connected_components(sub):
            s = sub.subgraph(comp)
            if len(s) == 1:
                best = max(best, 1)
                continue
            start = next(iter(comp))
            d1 = nx.single_source_shortest_path_length(s, start)
            far = max(d1, key=d1.get)
            d2 = nx.single_source_shortest_path_length(s, far)
            best = max(best, max(d2.values()) + 1)
        return best


    def ligand_graph(heavy_atoms):
        G = nx.Graph()
        for i, a in enumerate(heavy_atoms):
            G.add_node(i, el=atom_element(a))
        xyz = np.array([a.coord for a in heavy_atoms])
        tree = cKDTree(xyz)
        for i, j in tree.query_pairs(2.3):
            limit = (COVALENT_RADII.get(G.nodes[i]["el"], 0.9) + COVALENT_RADII.get(G.nodes[j]["el"], 0.9)
                     + BOND_TOLERANCE)
            if np.linalg.norm(xyz[i] - xyz[j]) <= limit:
                G.add_edge(i, j)
        return G


    def classify_ligand_residue(res):
        """Non-amino-acid residue -> (kind, [(atom, element, role)]); kind is 'lipid' | 'small molecule'."""
        heavy = [a for a in res.get_atoms() if atom_element(a) != "H"]
        if not heavy:
            return None, []
        G = ligand_graph(heavy)
        ring_atoms = set()
        for cyc in nx.cycle_basis(G):
            ring_atoms |= set(cyc)
        pure_c = [n for n in G if G.nodes[n]["el"] == "C" and n not in ring_atoms
                  and all(G.nodes[m]["el"] == "C" for m in G[n])]
        kind = "lipid" if _longest_path_len(G.subgraph(pure_c)) >= LIPID_MIN_CHAIN_C else "small molecule"
        pure_c = set(pure_c)

        atoms = []
        for i, a in enumerate(heavy):
            el = G.nodes[i]["el"]
            if kind == "lipid":
                role = "tail" if i in pure_c else "head"
            elif el == "C":
                role = "ring" if i in ring_atoms else "chain"
            elif el in ("N", "O"):
                role = "polar"
            else:
                role = "other"
            atoms.append((a, el, role))
        return kind, atoms


    # Category = (molecule_type, element, role). Readable labels for the figure.
    _KIND_SUFFIX = {"protein": "", "peptide": " (Peptide)", "lipid": " (Lipid)", "small molecule": " (Small mol.)"}


    def category_label(key, with_kind=True, symbol_first=True, math=True):
        """Node label. The atom symbol (H, O, C...) is bold (mathtext) and sits on the circle side:
        `symbol_first=True` (right half: 'H · Basic') or `False` (left half, text ends at the node: 'Basic · H')."""
        kind, el, role = key
        sym = el.title()
        sym_txt = rf"$\mathbf{{{sym}}}$" if math else sym
        suffix = _KIND_SUFFIX[kind] if with_kind else ""
        if role == "other":
            return f"{sym_txt}{suffix}"
        role_txt = role[0].upper() + role[1:]
        return f"{sym_txt} · {role_txt}{suffix}" if symbol_first else f"{role_txt} · {sym_txt}"


    _KIND_NAME = {"peptide": "Peptide", "lipid": "Lipid", "small molecule": "Small molecule"}


    def category_color(key):
        kind, el, role = key
        if kind in ("protein", "peptide"):
            return RESIDUE_CLASS_COLORS.get(role, COLOR_FALLBACK)
        return LIGAND_ROLE_COLORS.get((kind, role), COLOR_FALLBACK)


    def order_by_element(keys, totals):
        """Groups the atom types by element (all H together, all C together...) within each molecule
        type. Blocks and atom types are in decreasing order of contacts."""
        kind_tot, block_tot = {}, {}
        for k in keys:
            kind_tot[k[0]] = kind_tot.get(k[0], 0) + totals[k]
            block_tot[(k[0], k[1])] = block_tot.get((k[0], k[1]), 0) + totals[k]
        return sorted(keys, key=lambda k: (-kind_tot[k[0]], -block_tot[(k[0], k[1])], k[1], -totals[k]))


    def element_blocks(keys):
        """Sizes of the consecutive blocks with the same (molecule type, element) in a grouped list."""
        sizes, prev = [], None
        for k in keys:
            if (k[0], k[1]) == prev:
                sizes[-1] += 1
            else:
                sizes.append(1)
            prev = (k[0], k[1])
        return sizes


    CATEGORY_KEYS, CATEGORY_CODE = [], {}


    def category_code(key):
        if key not in CATEGORY_CODE:
            CATEGORY_CODE[key] = len(CATEGORY_KEYS)
            CATEGORY_KEYS.append(key)
        return CATEGORY_CODE[key]


    class AtomTable:
        """Atoms of a set of residues: coordinates, category, parent residue and whether it is H."""

        def __init__(self):
            self.xyz, self.cat, self.res, self.is_h = [], [], [], []
            self._n_res = 0

        def add_residue(self, records, kind):
            if not records:
                return
            for atom, el, role in records:
                self.xyz.append(atom.coord)
                self.cat.append(category_code((kind, el, role)))
                self.res.append(self._n_res)
                self.is_h.append(el == "H")
            self._n_res += 1

        def finalize(self):
            self.xyz = np.asarray(self.xyz, dtype=float).reshape(-1, 3)
            self.cat = np.asarray(self.cat, dtype=int)
            self.res = np.asarray(self.res, dtype=int)
            self.is_h = np.asarray(self.is_h, dtype=bool)
            return self

        def __len__(self):
            return len(self.cat)


    def protein_table(model, chain_ids, kind="protein"):
        tab, skipped = AtomTable(), Counter()
        for ch in chain_ids:
            if ch not in model:
                continue
            for res in model[ch].get_residues():
                if not is_amino_acid(res.get_resname()):
                    skipped[res.get_resname()] += 1
                    continue
                tab.add_residue(protein_residue_atoms(res), kind)
        return tab.finalize(), skipped


    def ligand_tables(model, chain_ids):
        """One AtomTable per kind ('peptide', 'lipid', 'small molecule') present in the ligand chains."""
        tabs = {"peptide": AtomTable(), "lipid": AtomTable(), "small molecule": AtomTable()}
        n_res = Counter()
        for ch in chain_ids:
            if ch not in model:
                continue
            for res in model[ch].get_residues():
                if is_amino_acid(res.get_resname()):
                    tabs["peptide"].add_residue(protein_residue_atoms(res), "peptide")
                    n_res["peptide"] += 1
                else:
                    kind, recs = classify_ligand_residue(res)
                    if kind is not None:
                        tabs[kind].add_residue(recs, kind)
                        n_res[kind] += 1
        return {k: t.finalize() for k, t in tabs.items() if len(t)}, n_res


# ---------------- 4. Contacts: binder x (MHC, ligand) ----------------
# Per structure and target (MHC, ligand):
# 1. interface residues on both sides (>= MIN_CONTACTS heavy atoms within
#    CONTACT_CUTOFF Å of the partner);
# 2. all atom pairs (binder x target) within CONTACT_CUTOFF Å between these
#    residues, counted by (binder category, target category).


def contacts():
    global _interface_residues, chains_of, group_contacts, interface_pair_counts, structure_contacts
    def _interface_residues(A, B):
        """Boolean per residue of A: >= MIN_CONTACTS heavy atoms of A within CUTOFF of a heavy atom of B."""
        hb = np.where(~B.is_h)[0]
        ha = np.where(~A.is_h)[0]
        if not len(hb) or not len(ha):
            return np.zeros(A.res.max() + 1 if len(A) else 0, dtype=bool)
        near = cKDTree(B.xyz[hb]).query_ball_point(A.xyz[ha], CONTACT_CUTOFF)
        hit = np.fromiter((len(x) > 0 for x in near), dtype=float, count=len(ha))
        per_res = np.bincount(A.res[ha], weights=hit, minlength=A.res.max() + 1)
        return per_res >= MIN_CONTACTS


    def interface_pair_counts(binder, target):
        """Counter {(binder_category_code, target_category_code): n_pairs}."""
        if not len(binder) or not len(target):
            return Counter()
        keep_b = _interface_residues(binder, target)[binder.res]
        keep_t = _interface_residues(target, binder)[target.res]
        if not keep_b.any() or not keep_t.any():
            return Counter()
        ib, it = np.where(keep_b)[0], np.where(keep_t)[0]
        dm = cKDTree(binder.xyz[ib]).sparse_distance_matrix(
            cKDTree(target.xyz[it]), CONTACT_CUTOFF, output_type="ndarray")
        if not len(dm):
            return Counter()
        codes = np.stack([binder.cat[ib][dm["i"]], target.cat[it][dm["j"]]], axis=1)
        uniq, counts = np.unique(codes, axis=0, return_counts=True)
        return Counter({(int(b), int(t)): int(n) for (b, t), n in zip(uniq, counts)})


    def chains_of(pdb_id, types):
        sub = chain_inv[(chain_inv["pdb_id"] == pdb_id) & (chain_inv["probable_type"].isin(types))]
        return sorted(sub["raw_chain"].unique().tolist())


    def structure_contacts(pdb_id, protonated_path):
        """Rows (pdb_id, target, cat_binder, cat_target, n_pairs) + summary of the ligand classification."""
        model = parser.get_structure(pdb_id, protonated_path)[0]
        binder, _ = protein_table(model, chains_of(pdb_id, {"binder"}))
        mhc, _ = protein_table(model, [MHC_CHAIN_ID])
        lig_tabs, lig_res = ligand_tables(model, chains_of(pdb_id, LIGAND_TYPES))

        rows = []
        for c, n in interface_pair_counts(binder, mhc).items():
            rows.append((pdb_id, "MHC", c[0], c[1], n))
        for tab in lig_tabs.values():
            for c, n in interface_pair_counts(binder, tab).items():
                rows.append((pdb_id, "Ligand", c[0], c[1], n))
        return rows, dict(lig_res)


    def group_contacts(members, paths):
        rows, ligand_summary, valid = [], {}, []
        for pdb_id in members:
            if pdb_id not in paths:
                continue
            r, lig = structure_contacts(pdb_id, paths[pdb_id])
            rows.extend(r)
            ligand_summary[pdb_id] = lig
            valid.append(pdb_id)
        df = pd.DataFrame(rows, columns=["pdb_id", "target", "b_code", "t_code", "n_pairs"])
        return df, ligand_summary, valid




# ---------------- 5. Group aggregation and choice of the top-X atom types ----------------


def aggregation():
    global aggregate_group, build_plot_data, pick_top, split_target_nodes
    def aggregate_group(df_pairs, n_structures):
        """Mean number of pairs per structure, per (target, binder_category, target_category)."""
        agg = (df_pairs.groupby(["target", "b_code", "t_code"])["n_pairs"].sum() / n_structures).rename("mean_pairs")
        agg = agg.reset_index()
        agg["b_key"] = agg["b_code"].map(CATEGORY_KEYS.__getitem__)
        agg["t_key"] = agg["t_code"].map(CATEGORY_KEYS.__getitem__)
        return agg


    def pick_top(agg, target, column, top_x):
        """(top_x best categories, series of totals); top_x=None returns all."""
        tot = agg[agg["target"] == target].groupby(column)["mean_pairs"].sum().sort_values(ascending=False)
        return list(tot.index[:top_x]), tot


    def split_target_nodes(total, pct_ligand, n_mhc_avail, n_lig_avail):
        """Splits `total` nodes between MHC and ligand in proportion to the % of contacts with the ligand; each
        target with contacts gets at least 1 node. Returns (n_mhc, n_ligand)."""
        if n_lig_avail == 0:
            return min(total, n_mhc_avail), 0
        if n_mhc_avail == 0:
            return 0, min(total, n_lig_avail)
        n_lig = min(max(1, int(total * pct_ligand / 100 + 0.5)), total - 1, n_lig_avail)
        return min(total - n_lig, n_mhc_avail), n_lig


    def build_plot_data(agg, top_binder=None, top_mhc=None, top_ligand=None):
        top_binder = TOP_X_BINDER if top_binder is None else top_binder
        binder_tot = agg.groupby("b_key")["mean_pairs"].sum().sort_values(ascending=False)
        total = agg["mean_pairs"].sum()
        pct_mhc = 100 * agg.loc[agg["target"] == "MHC", "mean_pairs"].sum() / total if total else 0.0
        pct_ligand = 100 * agg.loc[agg["target"] == "Ligand", "mean_pairs"].sum() / total if total else 0.0

        _, mhc_all = pick_top(agg, "MHC", "t_key", None)
        _, lig_all = pick_top(agg, "Ligand", "t_key", None)
        if TARGET_NODES_BY_SHARE:
            top_mhc, top_ligand = split_target_nodes(TOP_X_TARGETS or top_binder, pct_ligand, len(mhc_all), len(lig_all))
        else:
            top_mhc = TOP_X_MHC if top_mhc is None else top_mhc
            top_ligand = TOP_X_LIGAND if top_ligand is None else top_ligand

        binder_nodes = order_by_element(list(binder_tot.index[:top_binder]), binder_tot.to_dict())
        mhc_nodes = order_by_element(list(mhc_all.index[:top_mhc]), mhc_all.to_dict())
        lig_nodes = order_by_element(list(lig_all.index[:top_ligand]), lig_all.to_dict())

        chords = agg[agg["b_key"].isin(binder_nodes)
                     & (((agg["target"] == "MHC") & agg["t_key"].isin(mhc_nodes))
                        | ((agg["target"] == "Ligand") & agg["t_key"].isin(lig_nodes)))]
        return dict(
            binder_nodes=binder_nodes, mhc_nodes=mhc_nodes, ligand_nodes=lig_nodes,
            chords=chords[["target", "b_key", "t_key", "mean_pairs"]].reset_index(drop=True),
            pct_mhc=pct_mhc, pct_ligand=pct_ligand,
            coverage_binder=100 * binder_tot.iloc[:top_binder].sum() / total if total else 0.0,
            total_pairs=total,
        )




# ---------------- 6. Figure ----------------


def plotting():
    global _arc_pts, _rot_ha, draw_curved_text, figure_stem, geodesic_arc, group_subtitle, group_title, node_angles
    global plot_chord, radial_text, run_group, text_width_inches
    def _arc_pts(a0, a1, r, n=200):
        t = np.radians(np.linspace(a0, a1, n))
        return np.c_[r * np.cos(t), r * np.sin(t)]


    def geodesic_arc(a1_deg, a2_deg, n=160):
        """Circle arc orthogonal to the unit circle between two points of its edge (Poincaré geodesic);
        a straight line when the points are opposite."""
        a1, a2 = np.radians(a1_deg), np.radians(a2_deg)
        p1, p2 = np.array([np.cos(a1), np.sin(a1)]), np.array([np.cos(a2), np.sin(a2)])
        d = (a2 - a1 + np.pi) % (2 * np.pi) - np.pi
        if abs(abs(d) - np.pi) < 1e-3:
            return np.linspace(p1, p2, n)
        half = abs(d) / 2
        mid = a1 + d / 2
        center = np.array([np.cos(mid), np.sin(mid)]) / np.cos(half)
        r = np.tan(half)
        t1 = np.arctan2(*(p1 - center)[::-1])
        t2 = np.arctan2(*(p2 - center)[::-1])
        dt = (t2 - t1 + np.pi) % (2 * np.pi) - np.pi
        ts = np.linspace(t1, t1 + dt, n)
        return center + r * np.c_[np.cos(ts), np.sin(ts)]


    def _rot_ha(angle_deg):
        a = angle_deg % 360
        if 90 < a < 270:
            return angle_deg + 180, "right"
        return angle_deg, "left"


    def radial_text(ax, angle_deg, radius, text, fontsize, color="#222222", bold=False, zorder=7):
        rot, ha = _rot_ha(angle_deg)
        rad = np.radians(angle_deg)
        ax.text(radius * np.cos(rad), radius * np.sin(rad), text, rotation=rot, ha=ha, va="center",
                fontsize=fontsize, color=color, fontweight="bold" if bold else "normal",
                rotation_mode="anchor", zorder=zorder)


    def draw_curved_text(ax, renderer, center_deg, radius, text, fontsize, color="#222222", bold=False, zorder=8):
        """Text drawn letter by letter along an arc; flipped automatically when it would be upside down."""
        weight = "bold" if bold else "normal"
        prop = FontProperties(weight=weight, size=fontsize)
        widths_px = [renderer.get_text_width_height_descent(ch, prop, False)[0] for ch in text]
        p0, p1 = ax.transData.transform((0, 0)), ax.transData.transform((1, 0))
        px_per_data = np.hypot(*(p1 - p0))
        widths_deg = [np.degrees((w / px_per_data) / radius) for w in widths_px]
        total = sum(widths_deg)
        flip = 90 < (center_deg - 90) % 360 < 270
        cur = center_deg - total / 2 if flip else center_deg + total / 2
        for ch, w in zip(text, widths_deg):
            if flip:
                ang, rot = cur + w / 2, cur + w / 2 + 90
                cur += w
            else:
                ang, rot = cur - w / 2, cur - w / 2 - 90
                cur -= w
            rad = np.radians(ang)
            ax.text(radius * np.cos(rad), radius * np.sin(rad), ch, fontsize=fontsize, fontweight=weight,
                    color=color, ha="center", va="center", rotation=rot, rotation_mode="anchor", zorder=zorder)


    def text_width_inches(texts, fontsize):
        fig = plt.figure(figsize=(2, 2), dpi=100)
        renderer = fig.canvas.get_renderer()
        prop = FontProperties(size=fontsize)
        w = max((renderer.get_text_width_height_descent(t, prop, False)[0] for t in texts), default=0) / fig.dpi
        plt.close(fig)
        return w


    def node_angles(blocks_left, blocks_mhc, blocks_lig, edge=13.0, element_gap=0.45, sector_gap=0.9):
        """Angles (degrees, counterclockwise from +x). Left: top -> bottom. Right: MHC sector from top to bottom,
        then the ligand sector. Each `blocks_*` list gives the sizes of the same-element blocks; the spacing
        grows by `element_gap` between blocks and by `sector_gap` between MHC and ligand (in steps)."""
        def layout(sequence, start, stop):
            """sequence: list of blocks (sizes); returns the angle of each node, from `start` to `stop`."""
            steps = []
            for bi, size in enumerate(sequence):
                for ni in range(size):
                    if not steps:
                        steps.append(0.0)
                    else:
                        steps.append(1.0 + (element_gap if ni == 0 else 0.0) + (extra_gap.get(bi, 0.0) if ni == 0 else 0.0))
            if len(steps) == 1:
                return [(start + stop) / 2]
            cum = np.cumsum(steps)
            return list(start + (stop - start) * cum / cum[-1])

        extra_gap = {}
        left = layout(blocks_left, 90 + edge, 270 - edge)
        extra_gap = {len(blocks_mhc): sector_gap} if (blocks_mhc and blocks_lig) else {}
        right = layout(list(blocks_mhc) + list(blocks_lig), 90 - edge, -90 + edge)
        n_mhc = sum(blocks_mhc)
        return left, right[:n_mhc], right[n_mhc:]


    def plot_chord(plot_data, title, subtitle, out_stem=None):
        L, M, G = plot_data["binder_nodes"], plot_data["mhc_nodes"], plot_data["ligand_nodes"]
        ang_L, ang_M, ang_G = node_angles(element_blocks(L), element_blocks(M), element_blocks(G))
        edge = 13.0
        span_top, span_bot = 90 - edge, -90 + edge          # angular ends of the right half
        lig_kinds = {k[0] for k in G}
        mixed_ligand = len(lig_kinds) > 1          # the type is only written in the node label if there is more than one ligand type
        lig_name = _KIND_NAME[next(iter(lig_kinds))] if len(lig_kinds) == 1 else "Ligand"
        lab_L = [category_label(k, math=False) for k in L]
        lab_M = [category_label(k, math=False) for k in M]
        lab_G = [category_label(k, with_kind=mixed_ligand, math=False) for k in G]

        FIG_W = 11.0
        w_in = text_width_inches(lab_L + lab_M + lab_G, FONT_LABEL)
        r_label, gap_bracket, ring_lw = 1.045, 0.10, 2.2
        tick, band = 0.035, 0.055

        # Fixed point: label width in inches -> data units depends on the zoom (axis limit).
        half_x = 2.6
        for _ in range(12):
            w_data = w_in * (2 * half_x) / FIG_W
            r_bracket = r_label + w_data + gap_bracket
            half_x_new = r_bracket + 0.62
            if abs(half_x_new - half_x) < 1e-4:
                break
            half_x = half_x_new
        r_bar = r_bracket
        y_ext = max(r_bracket * np.cos(np.radians(edge)), 1.0) + 0.12
        top_y = y_ext + 0.45
        bot_y = -y_ext
        ax_w_in = FIG_W
        ax_h_in = ax_w_in * (top_y - bot_y) / (2 * half_x)
        cbar_in = 0.95
        fig = plt.figure(figsize=(FIG_W, ax_h_in + cbar_in))
        ax = fig.add_axes([0, cbar_in / (ax_h_in + cbar_in), 1, ax_h_in / (ax_h_in + cbar_in)])
        ax.set_xlim(-half_x, half_x)
        ax.set_ylim(bot_y, top_y)
        ax.set_aspect("equal", adjustable="box")
        ax.axis("off")
        fig.patch.set_facecolor("white")

        # ring + nodes ---------------------------------------------------------
        t = np.linspace(0, 2 * np.pi, 720)
        ax.plot(np.cos(t), np.sin(t), color=COLOR_RING, lw=ring_lw, zorder=1, solid_capstyle="round")

        pos = {}
        for k, a in zip(L, ang_L):
            pos[("L", k)] = a
        for k, a in zip(M, ang_M):
            pos[("MHC", k)] = a
        for k, a in zip(G, ang_G):
            pos[("Ligand", k)] = a

        # chords ---------------------------------------------------------------
        ch = plot_data["chords"].sort_values("mean_pairs")
        ch = ch[ch["mean_pairs"] >= MIN_CHORD_FRACTION * ch["mean_pairs"].max()] if len(ch) else ch
        if len(ch):
            vmax = ch["mean_pairs"].max()
            norm = Normalize(vmin=0, vmax=vmax)
            segs, cols, lws = [], [], []
            for _, r in ch.iterrows():
                a1, a2 = pos[("L", r["b_key"])], pos[(r["target"], r["t_key"])]
                frac = r["mean_pairs"] / vmax
                rgba = list(CMAP_CHORDS(norm(r["mean_pairs"])))
                rgba[3] = 0.55 + 0.40 * frac
                segs.append(geodesic_arc(a1, a2))
                cols.append(rgba)
                lws.append(1.3 + 4.2 * frac)
            ax.add_collection(LineCollection(segs, colors=cols, linewidths=lws, capstyle="round", zorder=2))
        else:
            vmax, norm = 1.0, Normalize(vmin=0, vmax=1.0)

        for (grp, k), a in pos.items():
            col = {"L": COLOR_BINDER, "MHC": COLOR_MHC, "Ligand": COLOR_LIGAND}[grp]
            ax.scatter([np.cos(np.radians(a))], [np.sin(np.radians(a))], s=120, color=col,
                       edgecolor="white", linewidth=1.6, zorder=5)
            lab = category_label(k, with_kind=(mixed_ligand if grp == "Ligand" else False),
                                 symbol_first=(_rot_ha(a)[1] == "left"))
            radial_text(ax, a, r_label, lab, FONT_LABEL, color=category_color(k))

        # black bracket of the binder (left) -----------------------------------
        a_s, a_e = 90 + edge, 270 - edge
        arc = _arc_pts(a_s, a_e, r_bracket, 300)
        ax.plot(arc[:, 0], arc[:, 1], color="black", lw=1.8, solid_capstyle="butt", zorder=7)
        for deg in (a_s, a_e):
            rad = np.radians(deg)
            ax.plot([(r_bracket - tick) * np.cos(rad), (r_bracket + tick) * np.cos(rad)],
                    [(r_bracket - tick) * np.sin(rad), (r_bracket + tick) * np.sin(rad)],
                    color="black", lw=1.8, solid_capstyle="butt", zorder=7)
        curved = [(180.0, r_bracket + 0.10, f"Binder · {plot_data['coverage_binder']:.0f}% of contacts",
                   FONT_BRACKET, "black", True)]

        # curved % bar (right) -------------------------------------------------
        pm, pl = plot_data["pct_mhc"], plot_data["pct_ligand"]
        span = span_top - span_bot
        r_in_bar, r_out_bar = r_bar - band / 2, r_bar + band / 2
        seg_specs = [("MHC", pm, COLOR_MHC), (lig_name, pl, COLOR_LIGAND)]
        cur = span_top
        for name, pct, col in seg_specs:
            if pct <= 0:
                continue
            dth = span * pct / 100
            ax.add_patch(mpatches.Wedge((0, 0), r_out_bar, cur - dth, cur, width=band, facecolor=col,
                                        edgecolor="white", linewidth=1.4, zorder=6))
            mid = np.radians(cur - dth / 2)
            cx, cy = np.cos(mid), np.sin(mid)
            ha = "left" if cx > 0.35 else ("right" if cx < -0.35 else "center")
            va = "bottom" if cy > 0.6 else ("top" if cy < -0.6 else "center")
            pct_txt = f"{pct:.0f}%" if pct >= 99.5 else f"{pct:.1f}%"
            ax.text((r_out_bar + 0.07) * cx, (r_out_bar + 0.07) * cy, f"{name}\n{pct_txt}", fontsize=FONT_PCT,
                    fontweight="bold", color=col, ha=ha, va=va, linespacing=1.15, zorder=8)
            cur -= dth
        if pl <= 0:
            rad = np.radians(span_bot)
            ax.text((r_out_bar + 0.07) * np.cos(rad) - 0.20, (r_out_bar + 0.07) * np.sin(rad) - 0.10,
                    "no ligand in this group", fontsize=FONT_LABEL - 1, color="#777777", ha="center", va="top",
                    style="italic")

        # colorbar horizontal --------------------------------------------------
        cax = fig.add_axes([0.32, 0.30 * cbar_in / (ax_h_in + cbar_in), 0.36, 0.14 * cbar_in / (ax_h_in + cbar_in)])
        cb = fig.colorbar(ScalarMappable(norm=norm, cmap=CMAP_CHORDS), cax=cax, orientation="horizontal")
        cb.outline.set_visible(False)
        cb.ax.tick_params(labelsize=FONT_CBAR - 1, length=3, color="#888888")
        cb.set_label(f"Atom–atom contacts per structure (≤ {CONTACT_CUTOFF:g} Å)", fontsize=FONT_CBAR, labelpad=6)

        # title ----------------------------------------------------------------
        ax.text(0, top_y - 0.00, title, fontsize=FONT_TITLE, fontweight="bold", color=COLOR_TITLE, ha="center", va="top")
        ax.text(0, top_y - 0.27, subtitle, fontsize=FONT_SUBTITLE, color="#555555", ha="center", va="top")

        fig.canvas.draw()
        renderer = fig.canvas.get_renderer()
        for center, radius, text, fs, color, bold in curved:
            draw_curved_text(ax, renderer, center, radius, text, fs, color=color, bold=bold)

        if out_stem:
            for ext in ("png", "pdf", "svg"):
                fig.savefig(f"{out_stem}.{ext}", dpi=300, bbox_inches="tight", facecolor="white")
        return fig


    def group_title(g):
        return f"{g['supergroup']} · {g['binder_class']}"


    def group_subtitle(g, n_valid, plot_data):
        return f"{n_valid} structure{'s' if n_valid != 1 else ''}"


    def figure_stem(g):
        safe = lambda x: re.sub(r"[^0-9A-Za-z]+", "_", str(x))
        return os.path.join(OUTPUT_DIR, f"chord_atoms_{safe(g['supergroup'])}_{safe(g['binder_class'])}")


    def run_group(g, save=True):
        """Full pipeline (protonation -> contacts -> figure) for one group; returns (fig, plot_data, agg)."""
        paths = protonate_members(g["members"])
        df_p, _, valid = group_contacts(g["members"], paths)
        a = aggregate_group(df_p, len(valid))
        pdata = build_plot_data(a)
        fig = plot_chord(pdata, group_title(g), group_subtitle(g, len(valid), pdata), figure_stem(g) if save else None)
        return fig, pdata, a


# How to read the figure. Each ring point is an ATOM TYPE (element · residue class, see section 3). Left half:
# the TOP_X_BINDER binder atom types with most contacts, inside the black bracket. Atom types are grouped by
# element (blocks and types in decreasing order of contacts) and the NAME of each one has the color of its class.
# Right half: atom types of the MHC (blue-gray, from the top) and of the ligand (orange, at the bottom). Each chord
# links a binder atom type to a target atom type; color and width = mean number of atom pairs within
# CONTACT_CUTOFF Å per structure (chords below MIN_CHORD_FRACTION of the strongest are not drawn). The curved outer
# bar shows the share of the contacts made with the MHC and with the ligand (computed over ALL contacts, not only
# the atom types shown). "Binder · N% of contacts", above the bracket, is the coverage: fraction of the binder
# contacts represented by the atom types shown. With TARGET_NODES_BY_SHARE = True, the nodes of the right half
# (TOP_X_TARGETS) are split between MHC and ligand in proportion to the % bar.


SETUP = [imports, config, groups, protonation, atom_classification, contacts, aggregation, plotting]


def add_arguments(p):
    p.add_argument("--group", nargs=2, metavar=("SUPERGROUP", "BINDER_CLASS"), default=None,
                   help="a single group (e.g. HLA-I TCR); default: all")
    p.add_argument("--reprotonate", action="store_true", help="ignore the protonation cache")


def main(args):
    global FORCE_REPROTONATE
    # pdb2pqr30 lives in the bin/ of the python environment
    os.environ["PATH"] = os.path.dirname(sys.executable) + os.pathsep + os.environ.get("PATH", "")
    for step in SETUP:
        step()
    if args.reprotonate:
        FORCE_REPROTONATE = True
    # Atom category codes (CATEGORY_CODE) are assigned in order of appearance and set the drawing order
    # of the chords. Registering the categories of one fixed group (SUPERGROUP/BINDER_CLASS) first
    # keeps the figures the same with or without --group.
    run_group(select_group(SUPERGROUP, BINDER_CLASS, GROUP_INDEX), save=False)
    plt.close("all")
    selected = [select_group(*args.group)] if args.group else GROUPS
    for g in selected:
        print(f"[{g['supergroup']} / {g['binder_class']}] {len(g['members'])} structure(s)")
        fig_g, _, _ = run_group(g)
        plt.close(fig_g)
