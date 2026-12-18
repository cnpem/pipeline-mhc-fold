#!/usr/bin/env python3
"""Ligand x MHC violins per (binder_class x mhc_class) + export of the structures with the most/least buried ligand.

Each row/column of the figure shows, per binder_class (and per mhc_class):

  * contact ratio: (binder-LIGAND) / (binder-MHC)
  * % of the LIGAND heavy atoms that are solvent-accessible

The aggregate (all MHC classes of a binder) is a thicker violin; each MHC class
is a thinner half violin. Only structures with a ligand (peptide / lipid / small
molecule in the groove) are included; combinations without one are listed on
screen.

Extreme structures: the N structures with the HIGHEST and the N with the LOWEST
% of buried ligand atoms (100 - % accessible) are written to
<out-dir>/ligand_burial_extremes/ with B-factor = 0 (buried) or 1
(solvent-accessible) per atom, to be colored by B-factor in PyMOL/ChimeraX.

Inputs:  the interface population (see binders/population.py) + the complexes in
         data/structures/mhc_binder/
Output:  results/ligand_violins/

Definitions (all per structure):

  Population: interface_analysis_curated.csv, interface_type == "full", dG_total
  in [-200, 0], normalized binder_class (sorted tokens + Greek letters in the
  TCRs), 1 row per pdb_id, with a binder_class.

  Chains: MHC = chain A; binder = chain_inventory.probable_type == "binder";
  ligand = probable_type in {peptide, lipid_or_glycolipid, unknown_ligand}.

  Contacts: pairs of HEAVY atoms within CONTACT_CUTOFF Å between the binder
  chains and the target. ratio = pairs(binder-ligand) / pairs(binder-MHC). A
  ratio of 0 (ligand present but not touched by the binder) is kept.

  SASA: Shrake-Rupley (1.4 Å probe, Bondi radii = Bio.PDB.SASA table, 3000
  points/atom). By default (--sasa-context pmhc) it is computed WITHOUT THE
  BINDER (MHC + ligand, heavy atoms, coordinates of the complex): the intrinsic
  exposure of the ligand in the groove. With --sasa-context complex the binder is
  kept. The per-atom calculation is vectorized, with the golden-spiral sphere and
  occlusion criterion of Bio.PDB.SASA.ShrakeRupley. With 3000 points the ligand
  SASA is converged (1 point = 0.04 Å^2). An atom is "accessible" if SASA >=
  SASA_ATOM_THRESHOLD Å^2 (--sasa-threshold). The % covers all heavy atoms of all
  ligand chains of the structure.

  The complexes contain the alpha1-alpha2 platform of the MHC, so the contact
  ratio refers to the platform.

A violin (Gaussian KDE, width normalized per violin, cut at the data extremes) is
only drawn with n >= VIOLIN_MIN_N and variance > 0; otherwise the individual
observations are plotted as points.

Layout (--layout, default "vertical"):
  * vertical: 2 SIDE-BY-SIDE panels (contact ratio | % accessible), categories on
    the X axis with labels rotated 90°, VERTICAL violins.
  * split: 1 axes, categories on the Y axis, upper/lower half of each row (2
    overlaid X axes).
  * panels: 2 side-by-side panels, categories on the Y axis (horizontal violins).

Usage:
    python analysis/run.py ligand-violins [--all-variants]
    python analysis/run.py ligand-violins -- --extremes-n 15 --cutoff 4.0 --layout split

Metric cache: cache/ligand_mhc_metrics_cache.csv. Output: results/ligand_violins/"""

import argparse
import io
import re
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.lines import Line2D
from matplotlib.offsetbox import DrawingArea, TextArea, HPacker, VPacker, AnchoredOffsetbox
from scipy.spatial import cKDTree

# ============================================================================
# CONFIG
# ============================================================================
from analysis.common import paths
COMPLEXES_DIR = paths.MHC_BINDER_DIR
CSV_DIR = paths.BINDER_DATA
CATEGORY_CSV = "interface_analysis_curated.csv"
CHAIN_INV_CSV = "chain_inventory.csv"
CACHE_CSV = "ligand_mhc_metrics_cache.csv"
OUT_DIR = paths.RESULTS / "ligand_violins"
EXTREMES_SUBDIR = "ligand_burial_extremes"

INTERFACE_TYPE_MAIN = "full"
DG_RANGE = (-200, 0)
EXCLUDE_PDB_IDS = []                 # e.g. ["1ao7"] -- case-insensitive
MHC_CHAIN_ID = "A"
LIGAND_TYPES = {"peptide", "lipid_or_glycolipid", "unknown_ligand"}
MHC_COL = "mhc_class"
MIN_N_PER_GROUP = 1                  # minimum group size
MULTI_MHC_MIN_CLASSES = 2            # binders with >= 2 MHC classes get an aggregate row + sub-rows

CONTACT_CUTOFF = 4                 # Å, heavy atoms
SASA_PROBE_RADIUS = 1.4              # Å
SASA_N_POINTS = 3000                 # points per atomic sphere (3000 = 0.04 Å²/point)
SASA_ATOM_THRESHOLD = 1.0            # Å^2: an atom is "accessible" if SASA >= this
SASA_METRIC = "pct"                  # "pct" = % of accessible ligand atoms; "count" = absolute number
SASA_CONTEXT = "pmhc"                # "pmhc" = MHC + ligand (binder REMOVED); "complex" = MHC + binder + ligand
VIOLIN_MIN_N = 1                     # minimum n to draw the violin body (otherwise, points)
EXTREMES_N = 10                      # number of most and least buried structures exported (each side)
EXTREMES_MIN_LIGAND_ATOMS = 0        # ignores ligands with fewer atoms in the selection (0 = all)
N_WORKERS = 4

TCR_GREEK_LETTER_MAP = {"TCRa": "TCRα", "TCRb": "TCRβ", "TCRg": "TCRγ", "TCRd": "TCRδ"}

# Atomic radii (Å) of Bio.PDB.SASA.ATOMIC_RADII (Bondi); unknown element -> 2.0.
ATOMIC_RADII = {"H": 1.20, "C": 1.70, "N": 1.55, "O": 1.52, "F": 1.47, "P": 1.80, "S": 1.80, "CL": 1.75,
                "BR": 1.85, "I": 1.98, "SE": 1.90, "NA": 2.27, "MG": 1.73, "K": 2.75, "CA": 2.31,
                "ZN": 1.39, "CU": 1.40, "NI": 1.63, "CD": 1.58, "HG": 1.55}
DEFAULT_RADIUS = 2.0

# ---- Order and grouping (as in binders/fig_ss_metrics.py) ------------------------------------------------------
BINDER_CLASS_ORDER = [               # top -> bottom
    "TCRα|TCRβ", "TCRδ|TCRγ", "TCRβ|TCRδ", "TCRα|VHH", "KIR2", "KIR3", "NKG2D", "CD94|NKG2A",
    "AbH|AbL", "ALB|AbH", "ALB", "TRACeR-I", "TAPBP", "F7", "TFR", "E3", "US2", "Echo 11", "Echo 18",
    "Echo 30", "VP90", "UL16", "TNF", "PfEMP1", "Synthetic PfEMP1", "scFv", "miBd", "DARPin", "VHH",
]
BINDER_FAMILY_RULES = [
    ("TCR", r"TCR"), ("NK receptor", r"KIR|NKG|CD94"), ("Antibody", r"\bAb[HL]\b|scFv"),
    ("Viral", r"Capsid|\bUS\d+\b|\bUL\d+\b|\bE\d\b|Echo"),
]
BINDER_FAMILY_ORDER = ["TCR", "NK receptor", "Antibody", "Viral", "Malaria", "Other"]
MHC_CLASS_ORDER_RAW = ["HLA Ia", "HLA Ib", "CD1", "MR1", "EPCR", "ZAG", "HFE", "FCRN",
                       "MIC", "ULBP", "UL18", "OMPC", "2L", "Synthetic PfEMP1", "PfEMP1"]
CATEGORY_PRIORITY = {"KIR2": 0, "KIR3": 1}
BINDER_GROUP_GAP = 0.35
MHC_SUBCLASS_GAP = 0.9

# ---- Style (as in binders/fig_ss_metrics.py) ---------------------------------------------------------------------
BASE_FONT_SIZE = 14  # NOVO: increased from 9 -> 12 -> 14 to match project convention
DPI_PNG = 300
COLOR_CLASS = {
    "HLA Class Ia": "#2878C8", "HLA Class Ib": "#6BAEE0", "HLA Class Ia SC": "#AAD0F0",
    "CD1": "#C84820", "CD SC": "#E07860", "OMCP": "#F0A890", "EPCR": "#158060", "MR1": "#60C0A0",
    "MR1 SC": "#30A080", "ZAG": "#A06010", "FcRn": "#808078", "MIC": "#6058C8", "ULBP": "#9090D8",
    "HFE": "#C04070", "CPXV018": "#A0A098", "UL18": "#508010", "2L": "#383836",
}
VIOLIN_EDGE_LINEWIDTH = 0.5          # body edge (aggregate row)
VIOLIN_SUB_EDGE_LINEWIDTH = 0.6      # body edge (mhc_class sub-row)
AGG_WIDTH = 0.85                     # total thickness (both halves) of the aggregate row
SUB_WIDTH = 0.55                     # total thickness of the sub-row (thinner)
PANEL_HEIGHT_PER_ITEM = 0.42         # in per row (2 metrics per row)
SPLIT_FIG_WIDTH = 9.2
PANELS_FIG_WIDTH = 10.5
VERTICAL_PANEL_WIDTH_PER_ITEM = 0.32  # in per category on the X axis
VERTICAL_FIG_HEIGHT = 8.6            # fixed height (violins + labels rotated 90°)


def apply_nature_style(base_font_size=BASE_FONT_SIZE):
    plt.rcParams.update({
        "figure.dpi": 120, "savefig.dpi": DPI_PNG, "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"], "font.size": base_font_size,
        "axes.titlesize": base_font_size + 1, "axes.titleweight": "bold", "axes.labelsize": base_font_size,
        "xtick.labelsize": base_font_size - 1, "ytick.labelsize": base_font_size - 1,
        "legend.fontsize": base_font_size - 1, "axes.spines.top": False, "axes.spines.right": False,
        "axes.linewidth": 0.8, "xtick.major.width": 0.8, "ytick.major.width": 0.8,
        "xtick.direction": "out", "ytick.direction": "out", "axes.grid": True, "grid.alpha": 0.25,
        "grid.linewidth": 0.5, "grid.color": "#b0b0b0", "axes.axisbelow": True, "savefig.bbox": "tight",
        "pdf.fonttype": 42, "ps.fonttype": 42, "mathtext.fontset": "custom", "mathtext.cal": "sans",
    })


_WARNED = set()


def get_mhc_color(mhc_class_value):
    if mhc_class_value in COLOR_CLASS:
        return COLOR_CLASS[mhc_class_value]
    if mhc_class_value not in _WARNED:
        print(f"  WARNING: mhc_class '{mhc_class_value}' is not in COLOR_CLASS -- using gray.")
        _WARNED.add(mhc_class_value)
    return "#999999"


def get_mhc_fill_edge(mhc_class_value):
    """Fill = exact opaque palette color; edge always black."""
    return get_mhc_color(mhc_class_value), "black"


def classes_in_palette_order(values_present, palette=COLOR_CLASS):
    values_present = set(values_present)
    return [c for c in palette if c in values_present] + sorted(values_present - set(palette))


# ============================================================================
# 1) Canonical population
# ============================================================================
def load_population():
    df = pd.read_csv(CSV_DIR / CATEGORY_CSV)
    df["pdb_id"] = df["pdb_id"].astype(str).str.lower()
    df["binder_class"] = df["binder_class"].apply(
        lambda x: "|".join(sorted(str(x).split("|"))) if pd.notna(x) else x)
    df["binder_class"] = df["binder_class"].apply(
        lambda x: "|".join(TCR_GREEK_LETTER_MAP.get(t, t) for t in str(x).split("|")) if pd.notna(x) else x)
    df = df[df["dG_total"].between(*DG_RANGE)]
    df = df[df["interface_type"] == INTERFACE_TYPE_MAIN].copy()
    df = df.drop_duplicates("pdb_id", keep="first")
    if EXCLUDE_PDB_IDS:
        df = df[~df["pdb_id"].isin({p.strip().lower() for p in EXCLUDE_PDB_IDS})]
    n_no_binder = int(df["binder_class"].isna().sum())
    if n_no_binder:
        print(f"  {n_no_binder} structure(s) without binder_class left out: "
              f"{sorted(df.loc[df['binder_class'].isna(), 'pdb_id'])}")
    df = df.dropna(subset=["binder_class", MHC_COL])
    return df[["pdb_id", "binder_class", MHC_COL]].reset_index(drop=True)


def load_chain_sets():
    ci = pd.read_csv(CSV_DIR / CHAIN_INV_CSV)
    ci["pdb_id"] = ci["pdb_id"].astype(str).str.lower()
    binder = ci[ci["probable_type"] == "binder"].groupby("pdb_id")["raw_chain"].apply(lambda s: sorted(set(s)))
    ligand = ci[ci["probable_type"].isin(LIGAND_TYPES)].groupby("pdb_id")["raw_chain"].apply(lambda s: sorted(set(s)))
    return binder.to_dict(), ligand.to_dict()


# ============================================================================
# 2) Metrics per structure: contacts (heavy atoms) + ligand SASA (vectorized Shrake-Rupley)
# ============================================================================
def sphere_points(n):
    """Golden-spiral unit sphere, as in Bio.PDB.SASA.ShrakeRupley._compute_sphere."""
    dl = np.pi * (3 - 5 ** 0.5)
    k = np.arange(n)
    z = 1 - (2.0 * k + 1) / n
    r = np.sqrt(1 - z * z)
    lon = dl * k
    return np.c_[np.cos(lon) * r, np.sin(lon) * r, z]


def atom_sasa(target_idx, xyz, radii, probe, sphere):
    """SASA (Å^2) of the `target_idx` atoms in the `xyz` cloud. A point of the sphere of radius
    (r_i + probe) is accessible if it is not within (r_j + probe) of any other atom j."""
    rp = radii + probe
    tree = cKDTree(xyz)
    rmax = rp.max()
    out = np.zeros(len(target_idx))
    for n, i in enumerate(target_idx):
        idx = np.asarray(tree.query_ball_point(xyz[i], rp[i] + rmax), dtype=int)
        idx = idx[idx != i]
        if len(idx):
            idx = idx[np.linalg.norm(xyz[idx] - xyz[i], axis=1) < rp[i] + rp[idx]]
        pts = sphere * rp[i] + xyz[i]
        if len(idx):
            d2 = ((pts[:, None, :] - xyz[idx][None, :, :]) ** 2).sum(axis=2)          # (n_pts, n_neighbours)
            free = ~(d2 < (rp[idx] ** 2)[None, :]).any(axis=1)
        else:
            free = np.ones(len(pts), dtype=bool)
        out[n] = free.sum() * rp[i] ** 2 * 4 * np.pi / len(sphere)
    return out


def _element(atom):
    el = (atom.element or "").strip().upper()
    return el if el else re.sub(r"[^A-Za-z]", "", atom.get_id())[:1].upper()


def structure_metrics(job):
    """job = (pdb_id, path, binder_chains, ligand_chains, params) -> dict of metrics."""
    from Bio import PDB
    pdb_id, path, binder_chains, ligand_chains, prm = job
    row = dict(pdb_id=pdb_id, status="ok", n_binder_atoms=0, n_mhc_atoms=0, n_ligand_atoms=0,
               pairs_mhc=np.nan, pairs_ligand=np.nan, contact_ratio=np.nan,
               n_ligand_accessible=np.nan, pct_ligand_accessible=np.nan, ligand_sasa_A2=np.nan,
               cutoff=prm["cutoff"], sasa_probe=prm["probe"], sasa_points=prm["points"],
               sasa_threshold=prm["threshold"], sasa_context=prm["context"])
    if not ligand_chains:
        row["status"] = "no_ligand"
        return row
    try:
        model = PDB.PDBParser(QUIET=True).get_structure(pdb_id, path)[0]
    except Exception as exc:                                               # unreadable file
        row["status"] = f"parse_error:{exc}"
        return row

    atoms = {"binder": [], "mhc": [], "ligand": [], "other": []}
    role_of = {c: "binder" for c in binder_chains}
    role_of.update({c: "ligand" for c in ligand_chains})
    role_of[prm["mhc_chain"]] = "mhc"
    for chain in model:
        role = role_of.get(chain.id, "other")
        for res in chain:
            if res.id[0] == "W":                                           # water is never included
                continue
            atoms[role].extend(a for a in res if _element(a) != "H")       # heavy atoms only
    row["n_binder_atoms"], row["n_mhc_atoms"], row["n_ligand_atoms"] = (
        len(atoms["binder"]), len(atoms["mhc"]), len(atoms["ligand"]))
    if not (atoms["binder"] and atoms["mhc"] and atoms["ligand"]):
        row["status"] = "missing_chain"
        return row

    xyz_of = {k: np.array([a.coord for a in v]) for k, v in atoms.items() if v}
    binder_tree = cKDTree(xyz_of["binder"])
    row["pairs_mhc"] = int(binder_tree.count_neighbors(cKDTree(xyz_of["mhc"]), prm["cutoff"]))
    row["pairs_ligand"] = int(binder_tree.count_neighbors(cKDTree(xyz_of["ligand"]), prm["cutoff"]))
    row["contact_ratio"] = row["pairs_ligand"] / row["pairs_mhc"] if row["pairs_mhc"] > 0 else np.nan

    # Ligand SASA in the requested context: "pmhc" removes the binder from the cloud (intrinsic exposure of the ligand
    # in the groove); "complex" keeps it (exposure with the binder docked).
    order = ["mhc"] + (["binder"] if prm["context"] == "complex" else []) + ["ligand"] \
        + (["other"] if atoms["other"] else [])
    all_atoms = [a for k in order for a in atoms[k]]
    xyz = np.array([a.coord for a in all_atoms])
    radii = np.array([ATOMIC_RADII.get(_element(a), DEFAULT_RADIUS) for a in all_atoms])
    start = sum(len(atoms[k]) for k in order[:order.index("ligand")])
    target = np.arange(start, start + len(atoms["ligand"]))
    sasa = atom_sasa(target, xyz, radii, prm["probe"], sphere_points(prm["points"]))
    row["n_ligand_accessible"] = int((sasa >= prm["threshold"]).sum())
    row["pct_ligand_accessible"] = 100.0 * row["n_ligand_accessible"] / len(sasa)
    row["ligand_sasa_A2"] = float(sasa.sum())
    return row


CACHE_KEY = ["pdb_id", "cutoff", "sasa_probe", "sasa_points", "sasa_threshold", "sasa_context"]


def compute_metrics(pop, binder_chains, ligand_chains, prm, workers, recompute):
    """Metrics per structure, cached as CSV. The cache keeps ALL parameter combinations used (one row per
    pdb_id x parameters); only those of the current parameter set are reused."""
    cache_path = paths.CACHE / CACHE_CSV
    cache_path.parent.mkdir(parents=True, exist_ok=True)
    full = pd.read_csv(cache_path) if cache_path.exists() else pd.DataFrame()
    if len(full) and "sasa_context" not in full.columns:                    # rows without a context column refer to the whole complex
        full["sasa_context"] = "complex"
    cached = pd.DataFrame()
    if len(full) and not recompute:
        same = ((full["cutoff"] == prm["cutoff"]) & (full["sasa_probe"] == prm["probe"])
                & (full["sasa_points"] == prm["points"]) & (full["sasa_threshold"] == prm["threshold"])
                & (full["sasa_context"] == prm["context"]))
        cached = full[same]
    done = set(cached["pdb_id"]) if len(cached) else set()
    jobs = [(p, str(COMPLEXES_DIR / f"{p}_mhc_complex.pdb"), binder_chains.get(p, []),
             ligand_chains.get(p, []), prm) for p in pop["pdb_id"] if p not in done]
    print(f"Metrics: {len(done)} cached, {len(jobs)} to compute (workers={workers})")
    rows = []
    if jobs:
        with Pool(workers) as pool:
            for i, r in enumerate(pool.imap_unordered(structure_metrics, jobs, chunksize=4), 1):
                rows.append(r)
                if i % 100 == 0 or i == len(jobs):
                    print(f"  {i}/{len(jobs)}")
    new_df = pd.DataFrame(rows)
    pd.concat([full, new_df], ignore_index=True).drop_duplicates(CACHE_KEY, keep="last").to_csv(cache_path, index=False)
    return pd.concat([cached, new_df], ignore_index=True)


# ============================================================================
# 3) Extreme structures with B-factor 0 (buried) / 1 (accessible)
# ============================================================================
def select_extremes(df, n, min_ligand_atoms):
    """(most buried, least buried): the n structures with the highest and the n with the lowest % of buried ligand atoms."""
    d = df[df["n_ligand_atoms"] >= min_ligand_atoms].copy()
    d["pct_buried"] = 100.0 - d["pct_ligand_accessible"]
    most = d.sort_values(["pct_buried", "pdb_id"], ascending=[False, True]).head(n)
    least = d.sort_values(["pct_buried", "pdb_id"], ascending=[True, True]).head(n)
    return most, least


def write_burial_structure(job):
    """Writes the complex with B-factor = 1.0 (accessible) / 0.0 (buried) on EACH heavy atom, with the criterion of
    the figure (same SASA context, probe/points/threshold). In "pmhc" the binder chains are REMOVED: the file is
    exactly the analyzed structure (MHC + ligand). H and water are dropped.
    Returns (pdb_id, n_atoms, n_accessible_ligand_atoms, matches_the_metric)."""
    from Bio import PDB
    pdb_id, src, out_path, prm, ligand_chains, binder_chains, expected_lig_acc, header = job
    st = PDB.PDBParser(QUIET=True).get_structure(pdb_id, src)
    model = st[0]
    if prm["context"] == "pmhc":
        for cid in set(binder_chains):
            if cid in model:
                model.detach_child(cid)
    for chain in model:
        for res in list(chain):
            if res.id[0] == "W":
                chain.detach_child(res.id)
                continue
            for a in list(res):
                if _element(a) == "H":
                    res.detach_child(a.id)
    atoms = list(model.get_atoms())
    xyz = np.array([a.coord for a in atoms])
    radii = np.array([ATOMIC_RADII.get(_element(a), DEFAULT_RADIUS) for a in atoms])
    sasa = atom_sasa(np.arange(len(atoms)), xyz, radii, prm["probe"], sphere_points(prm["points"]))
    accessible = sasa >= prm["threshold"]
    lig_set = set(ligand_chains)
    lig = np.array([a.get_parent().get_parent().id in lig_set for a in atoms])
    for a, acc in zip(atoms, accessible):
        for child in (a.disordered_get_list() if a.is_disordered() else [a]):
            child.set_bfactor(1.0 if acc else 0.0)

    buf = io.StringIO()
    writer = PDB.PDBIO()
    writer.set_structure(st)
    writer.save(buf)
    Path(out_path).write_text(header + buf.getvalue())
    return pdb_id, len(atoms), int(accessible[lig].sum()), int(accessible[lig].sum()) == int(expected_lig_acc)


def export_extremes(df, binder_chains, ligand_chains, prm, out_dir, n, min_lig_atoms, workers):
    most, least = select_extremes(df, n, min_lig_atoms)
    folder = Path(out_dir) / EXTREMES_SUBDIR
    folder.mkdir(parents=True, exist_ok=True)
    for old in folder.glob("*.pdb"):                                        # the folder only holds the current selection
        old.unlink()
    jobs, meta = [], []
    for label, sub in (("most_buried", most), ("least_buried", least)):
        for rank, r in enumerate(sub.itertuples(index=False), 1):
            pct_tag = f"{r.pct_buried:.1f}".replace(".", "p")
            fname = f"{label}_{rank:02d}_{r.pdb_id}_{pct_tag}pct_buried.pdb"
            header = (f"REMARK 999 B-FACTOR = SOLVENT ACCESSIBILITY FLAG: 0 = BURIED, 1 = ACCESSIBLE (ALL HEAVY ATOMS)\n"
                      f"REMARK 999 ACCESSIBLE = SASA >= {prm['threshold']:g} A^2; PROBE {prm['probe']:g} A; "
                      f"{prm['points']} POINTS/ATOM; "
                      f"{'MHC + LIGAND, BINDER REMOVED' if prm['context'] == 'pmhc' else 'WHOLE COMPLEX'}; "
                      f"HYDROGENS/WATERS REMOVED\n"
                      f"REMARK 999 {r.pdb_id.upper()} {r.binder_class} / {getattr(r, MHC_COL)} | LIGAND CHAIN(S) "
                      f"{','.join(ligand_chains[r.pdb_id])} | {r.pct_buried:.1f}% OF {int(r.n_ligand_atoms)} LIGAND "
                      f"ATOMS BURIED\n")
            jobs.append((r.pdb_id, str(COMPLEXES_DIR / f"{r.pdb_id}_mhc_complex.pdb"), str(folder / fname),
                         prm, ligand_chains[r.pdb_id], binder_chains[r.pdb_id], r.n_ligand_accessible, header))
            meta.append(dict(group=label, rank=rank, pdb_id=r.pdb_id, binder_class=r.binder_class,
                             mhc_class=getattr(r, MHC_COL), ligand_chains=",".join(ligand_chains[r.pdb_id]),
                             binder_chains=",".join(binder_chains[r.pdb_id]), n_ligand_atoms=int(r.n_ligand_atoms),
                             n_ligand_buried=int(r.n_ligand_atoms - r.n_ligand_accessible),
                             pct_buried=round(r.pct_buried, 2), file=fname))
    with Pool(min(workers, len(jobs))) as pool:
        results = pool.map(write_burial_structure, jobs)
    summary = pd.DataFrame(meta)
    summary["n_atoms_written"] = [r[1] for r in results]
    summary["matches_metric"] = [r[3] for r in results]
    summary.to_csv(folder / "extremes_summary.csv", index=False)
    bad = summary[~summary["matches_metric"]]
    if len(bad):
        print("  WARNING -- the number of accessible ligand atoms differs from the metric in:", bad["pdb_id"].tolist())
    print(f"Extreme structures: {len(summary)} PDBs (B-factor 0 = buried, 1 = accessible) in {folder}")
    print(summary[["group", "rank", "pdb_id", "binder_class", "mhc_class", "ligand_chains", "n_ligand_atoms",
                   "pct_buried"]].to_string(index=False))
    return summary


# ============================================================================
# 4) Y-axis rows, labels and legend
# ============================================================================
def normalize_mhc_label(s):
    s = str(s).upper().replace("CLASS", "")
    s = re.sub(r"[^A-Z0-9]", "", s)
    return "OMCP" if s == "OMPC" else s


MHC_CLASS_RANK = {normalize_mhc_label(x): i for i, x in enumerate(MHC_CLASS_ORDER_RAW)}
BINDER_CLASS_RANK = {bc: i for i, bc in enumerate(BINDER_CLASS_ORDER)}


def _mhc_sort_key(v):
    return MHC_CLASS_RANK.get(normalize_mhc_label(v), len(MHC_CLASS_RANK))


def get_binder_family(binder_class):
    for family, pattern in BINDER_FAMILY_RULES:
        if re.search(pattern, str(binder_class), flags=re.IGNORECASE):
            return family
    return "Other"


def dominant_mhc_class(df, bc):
    vals = df.loc[df["binder_class"] == bc, MHC_COL].dropna()
    return vals.mode().iloc[0] if not vals.empty else None


def build_items(df, min_n=MIN_N_PER_GROUP):
    """Y-axis rows: per binder, one aggregate row and, if the binder has >= MULTI_MHC_MIN_CLASSES MHC classes,
    one sub-row per class; binders with a single class get one row."""
    sub = df.dropna(subset=["binder_class"]).copy()
    counts_all = sub["binder_class"].value_counts()
    valid_bc = counts_all[counts_all >= min_n].index.tolist()
    sub = sub[sub["binder_class"].isin(valid_bc)]
    multi = sub.groupby("binder_class")[MHC_COL].nunique()
    qualifying = set(multi[multi >= MULTI_MHC_MIN_CLASSES].index) & set(valid_bc)

    family_rank = {fam: i for i, fam in enumerate(BINDER_FAMILY_ORDER)}
    counts_bc = sub.groupby("binder_class").size()

    def group_sort_key(bc):
        if bc in BINDER_CLASS_RANK:
            return (0, BINDER_CLASS_RANK[bc])
        within = (0, CATEGORY_PRIORITY[bc]) if bc in CATEGORY_PRIORITY else (1, -counts_bc[bc])
        return (1, family_rank.get(get_binder_family(bc), len(BINDER_FAMILY_ORDER)), within)

    group_order = sorted(valid_bc, key=group_sort_key)[::-1]                 # larger positions = higher
    items, pos = [], 0.0
    for bc in group_order:
        single_mhc = None
        if bc in qualifying:
            for mhc_cls in sorted(sub.loc[sub["binder_class"] == bc, MHC_COL].dropna().unique(), key=_mhc_sort_key):
                items.append({"kind": "sub", "binder_class": bc, "mhc_class": mhc_cls, "position": pos})
                pos += MHC_SUBCLASS_GAP
        else:
            mhc_here = sub.loc[sub["binder_class"] == bc, MHC_COL].dropna().unique()
            if len(mhc_here) == 1:
                single_mhc = mhc_here[0]
        items.append({"kind": "aggregate", "binder_class": bc, "mhc_class": None,
                      "single_mhc_class": single_mhc, "position": pos})
        pos += MHC_SUBCLASS_GAP + BINDER_GROUP_GAP
    return items


def _mathbf_escape(s):
    return "".join("\\ " if ch == " " else ("\\" + ch if ch in "_{}$%#&" else ch) for ch in s)


def bold_name_mathtext(name):
    """Bold name (mathtext) within a label of normal weight; the hyphen stays outside math mode."""
    return "-".join(f"$\\mathbf{{{_mathbf_escape(p)}}}$" if p else "" for p in str(name).split("-"))


def format_row_label(it, n_agg, n_sub):
    bc = it["binder_class"]
    if it["kind"] == "sub":
        return f"    {it['mhc_class']}  (n={n_sub[(bc, it['mhc_class'])]})"
    single_mhc = it.get("single_mhc_class")
    if single_mhc:
        return f"{bold_name_mathtext(bc)}-{single_mhc}  (n={n_agg[bc]})"
    return f"{bc}  (n={n_agg[bc]})"


def _apply_bold_labels(ax, items, bold_kinds):
    for text_obj, item in zip(ax.get_yticklabels(), items):
        if item["kind"] in bold_kinds and not item.get("single_mhc_class"):
            text_obj.set_fontweight("bold")


def build_manual_legend(ax, sections, swatch_size=11, font_size=None, item_sep=5, section_sep=6,
                        loc="upper left", bbox_to_anchor=(1.02, 1.0)):
    """Manual legend via offsetbox: one column, each section title aligned with the color squares."""
    fontsize = font_size or plt.rcParams["font.size"]
    rows = []
    for title, entries in sections:
        rows.append(HPacker(children=[TextArea(title, textprops=dict(fontsize=fontsize, fontweight="bold"))],
                            align="left", pad=0, sep=0))
        for entry in entries:
            da = DrawingArea(swatch_size, swatch_size, 0, 0)
            if entry["kind"] == "color":
                da.add_artist(mpatches.Rectangle((0, 0), swatch_size, swatch_size, facecolor=entry["fill"],
                                                 edgecolor=entry["edge"], linewidth=1.2))
            elif entry["kind"] == "vline":
                da.add_artist(Line2D([swatch_size / 2] * 2, [0, swatch_size], color="black", linewidth=1.4))
            elif entry["kind"] == "hline":
                da.add_artist(Line2D([0, swatch_size], [swatch_size / 2] * 2, color="black", linewidth=1.4))
            elif entry["kind"] == "marker":
                da.add_artist(Line2D([swatch_size / 2], [swatch_size / 2], marker=entry["marker"],
                                     markerfacecolor=entry.get("facecolor", "none"),
                                     markeredgecolor=entry.get("edgecolor", "black"),
                                     markersize=swatch_size * 0.55, linestyle="None"))
            rows.append(HPacker(children=[da, TextArea(entry["label"], textprops=dict(fontsize=fontsize))],
                                align="center", pad=0, sep=item_sep))
    ax.add_artist(AnchoredOffsetbox(loc=loc, child=VPacker(children=rows, align="left", pad=0, sep=4), pad=0,
                                    frameon=False, bbox_to_anchor=bbox_to_anchor, bbox_transform=ax.transAxes,
                                    borderpad=0))


# ============================================================================
# 5) Drawing (upper / lower half of each row)
# ============================================================================
def draw_half_violin(ax, values, pos, fill, side, kind):
    """side 'upper'|'lower'|'full'; kind 'aggregate' (thicker) or 'sub' (thinner). Body = KDE cut on the requested
    side, with the median line; n < VIOLIN_MIN_N or no variance -> individual observations as points."""
    v = np.asarray(values, dtype=float)
    v = v[np.isfinite(v)]
    if len(v) == 0:
        return
    sign = {"upper": 1, "lower": -1, "full": 0}[side]
    agg = kind == "aggregate"
    width = AGG_WIDTH if agg else SUB_WIDTH
    edge_lw = VIOLIN_EDGE_LINEWIDTH if agg else VIOLIN_SUB_EDGE_LINEWIDTH
    span = (lambda a, b: [pos + sign * a, pos + sign * b]) if sign else (lambda a, b: [pos - b, pos + b])

    body_ok = False
    if len(v) >= VIOLIN_MIN_N and np.ptp(v) > 0:
        try:
            parts = ax.violinplot(v, positions=[pos], vert=False, widths=width, showmedians=False,
                                  showextrema=False)
            for body in parts["bodies"]:
                verts = body.get_paths()[0].vertices
                if side == "upper":
                    verts[:, 1] = np.maximum(verts[:, 1], pos)
                elif side == "lower":
                    verts[:, 1] = np.minimum(verts[:, 1], pos)
                body.set_facecolor(fill)
                body.set_edgecolor("black")
                body.set_linewidth(edge_lw)
                body.set_alpha(1.0)
            body_ok = True
        except (np.linalg.LinAlgError, ValueError):
            body_ok = False

    if body_ok:                                                            # only the median (black line)
        ax.plot([np.median(v)] * 2, span(0, width / 2), color="black", linewidth=1.0, zorder=4)
    else:
        ax.plot(v, np.full(len(v), pos + sign * 0.16), linestyle="none", marker="o", markersize=3.6,
                markerfacecolor=fill, markeredgecolor="black", markeredgewidth=0.7, zorder=4)
        if len(v) >= 2:
            ax.plot([np.median(v)] * 2, span(0, 0.25), color="black", linewidth=1.0, zorder=4)


def draw_half_violin_vertical(ax, values, pos, fill, side, kind):
    """Transposed version (vert=True) of draw_half_violin (categories on the X axis): side
    'right'|'left'|'full' cuts the violin along X; 'aggregate' = full, thicker violin; 'sub' = thinner half violin."""
    v = np.asarray(values, dtype=float)
    v = v[np.isfinite(v)]
    if len(v) == 0:
        return
    sign = {"right": 1, "left": -1, "full": 0}[side]
    agg = kind == "aggregate"
    width = AGG_WIDTH if agg else SUB_WIDTH
    edge_lw = VIOLIN_EDGE_LINEWIDTH if agg else VIOLIN_SUB_EDGE_LINEWIDTH
    span = (lambda a, b: [pos + sign * a, pos + sign * b]) if sign else (lambda a, b: [pos - b, pos + b])

    body_ok = False
    if len(v) >= VIOLIN_MIN_N and np.ptp(v) > 0:
        try:
            parts = ax.violinplot(v, positions=[pos], vert=True, widths=width, showmedians=False,
                                  showextrema=False)
            for body in parts["bodies"]:
                verts = body.get_paths()[0].vertices
                if side == "right":
                    verts[:, 0] = np.maximum(verts[:, 0], pos)
                elif side == "left":
                    verts[:, 0] = np.minimum(verts[:, 0], pos)
                body.set_facecolor(fill)
                body.set_edgecolor("black")
                body.set_linewidth(edge_lw)
                body.set_alpha(1.0)
            body_ok = True
        except (np.linalg.LinAlgError, ValueError):
            body_ok = False

    if body_ok:                                                            # only the median (black line)
        ax.plot(span(0, width / 2), [np.median(v)] * 2, color="black", linewidth=1.0, zorder=4)
    else:
        ax.plot(np.full(len(v), pos + sign * 0.16), v, linestyle="none", marker="o", markersize=3.6,
                markerfacecolor=fill, markeredgecolor="black", markeredgewidth=0.7, zorder=4)
        if len(v) >= 2:
            ax.plot(span(0, 0.25), [np.median(v)] * 2, color="black", linewidth=1.0, zorder=4)


def _apply_bold_labels_x(ax, items, bold_kinds):
    """Transposed version of _apply_bold_labels: category labels on the X axis (get_xticklabels)."""
    for text_obj, item in zip(ax.get_xticklabels(), items):
        if item["kind"] in bold_kinds and not item.get("single_mhc_class"):
            text_obj.set_fontweight("bold")


def plot_figure_vertical(df, items, out_stem, title=None):
    """Two side-by-side panels (contact ratio | % accessible), categories (binder_class / mhc_class) on the X axis
    with labels rotated 90°, VERTICAL violins: aggregate = full, thicker violin; mhc_class sub-row = thinner half
    violin (right side); manual "MHC class" legend outside the data area."""
    n_agg = df.groupby("binder_class").size()
    n_sub = df.groupby(["binder_class", MHC_COL]).size()

    # Mirrored positions: the group at the TOP of the Y axis of the horizontal figure (larger position) is the FIRST
    # (leftmost) on the X axis here.
    max_pos = max(it["position"] for it in items)
    items_v = [{**it, "position": max_pos - it["position"]} for it in items]
    positions = [it["position"] for it in items_v]

    panel_w = max(9.0, VERTICAL_PANEL_WIDTH_PER_ITEM * len(items_v) + 2.5)
    fig, (ax_r, ax_s) = plt.subplots(1, 2, figsize=(panel_w * 2, VERTICAL_FIG_HEIGHT))

    for it in items_v:
        bc = it["binder_class"]
        if it["kind"] == "aggregate":
            sub = df[df["binder_class"] == bc]
            mhc_cls = dominant_mhc_class(df, bc)
            side = "full"
        else:
            mhc_cls = it["mhc_class"]
            sub = df[(df["binder_class"] == bc) & (df[MHC_COL] == mhc_cls)]
            side = "right"
        fill, _edge = get_mhc_fill_edge(mhc_cls)
        draw_half_violin_vertical(ax_r, sub["contact_ratio"].values, it["position"], fill, side, it["kind"])
        draw_half_violin_vertical(ax_s, sub[sasa_col()].values, it["position"], fill, side, it["kind"])

    labels = [format_row_label(it, n_agg, n_sub) for it in items_v]
    for a in (ax_r, ax_s):
        a.set_xlim(min(positions) - 0.6, max(positions) + 0.6)
        a.set_xticks(positions)
        a.set_xticklabels(labels, rotation=90, ha="center", va="top")
        _apply_bold_labels_x(a, items_v, bold_kinds={"aggregate"})
        a.set_xlabel("")

    rmax = np.nanmax(df["contact_ratio"].values)
    ax_r.set_ylim(-0.02 * rmax, 1.05 * rmax)
    ax_s.set_ylim(*sasa_lim(df))
    ax_r.set_ylabel(f"Contact ratio\n(binder–ligand ÷ binder–MHC)")
    ctx = "pMHC without binder" if SASA_CONTEXT == "pmhc" else "in the complex, with binder"
    ax_s.set_ylabel(sasa_label())

    used = {it["mhc_class"] for it in items_v if it["kind"] == "sub"} | {
        dominant_mhc_class(df, it["binder_class"]) for it in items_v if it["kind"] == "aggregate"}
    legend_sections = [("MHC class", [
        {"label": m, "kind": "color", "fill": get_mhc_fill_edge(m)[0], "edge": "black"}
        for m in classes_in_palette_order(used)])]
    legend_sections.append(("Statistic", [{"label": "Median", "kind": "hline"}]))
    if (n_sub < VIOLIN_MIN_N).any() or (n_agg < VIOLIN_MIN_N).any():
        legend_sections.append(("Individual structures", [
            {"label": f"n < {VIOLIN_MIN_N}", "kind": "marker", "marker": "o", "facecolor": "#dddddd",
             "edgecolor": "black"}]))
    build_manual_legend(ax_s, legend_sections)

    fig.suptitle(title or "Ligand contacts & solvent exposure by binder_class / mhc_class (vertical)", y=1.0)
    fig.tight_layout()
    fig.savefig(f"{out_stem}.pdf")
    fig.savefig(f"{out_stem}.png", dpi=DPI_PNG)
    plt.close(fig)
    print(f"Saved: {out_stem}.png/.pdf")


def plot_figure(df, items, out_stem, layout="split", title=None):
    n_agg = df.groupby("binder_class").size()
    n_sub = df.groupby(["binder_class", MHC_COL]).size()
    positions = [it["position"] for it in items]
    fig_h = max(4.5, PANEL_HEIGHT_PER_ITEM * len(items) + 1.6)

    if layout == "split":
        fig, ax = plt.subplots(figsize=(SPLIT_FIG_WIDTH, fig_h))
        ax_s = ax                                                           # bottom: % accessible
        ax_r = ax.twiny()                                                   # top: contact ratio (shared y)
        ax_r.spines["top"].set_visible(True)
        ax_r.spines["bottom"].set_visible(False)
        ax_r.grid(False)
        sides = ("upper", "lower")
        lab_ax = ax_s
    else:
        fig, (ax_r, ax_s) = plt.subplots(1, 2, figsize=(PANELS_FIG_WIDTH, fig_h), sharey=True)
        sides = ("full", "full")
        lab_ax = ax_r

    for it in items:
        bc = it["binder_class"]
        if it["kind"] == "aggregate":
            sub = df[df["binder_class"] == bc]
            mhc_cls = dominant_mhc_class(df, bc)
        else:
            mhc_cls = it["mhc_class"]
            sub = df[(df["binder_class"] == bc) & (df[MHC_COL] == mhc_cls)]
        fill, _edge = get_mhc_fill_edge(mhc_cls)
        draw_half_violin(ax_r, sub["contact_ratio"].values, it["position"], fill, sides[0], it["kind"])
        draw_half_violin(ax_s, sub[sasa_col()].values, it["position"], fill, sides[1], it["kind"])

    for a in (ax_r, ax_s):
        a.set_ylim(min(positions) - 0.6, max(positions) + 0.6)
    rmax = np.nanmax(df["contact_ratio"].values)
    ax_r.set_xlim(-0.02 * rmax, 1.05 * rmax)
    ax_s.set_xlim(*sasa_lim(df))

    lab_ax.set_yticks(positions)
    lab_ax.set_yticklabels([format_row_label(it, n_agg, n_sub) for it in items])
    _apply_bold_labels(lab_ax, items, bold_kinds={"aggregate"})
    for a in (ax_r, ax_s):
        a.set_ylabel("")

    ratio_lbl = f"Contact ratio\n(binder–ligand ÷ binder–MHC)"
    ctx = "pMHC without binder" if SASA_CONTEXT == "pmhc" else "in the complex, with binder"
    sasa_lbl = sasa_label()
    if layout == "split":
        ax_r.set_xlabel("▲  " + ratio_lbl, labelpad=8)
        ax_s.set_xlabel("▼  " + sasa_lbl)
    else:
        ax_r.set_xlabel(ratio_lbl)
        ax_s.set_xlabel(sasa_lbl)

    used = {it["mhc_class"] for it in items if it["kind"] == "sub"} | {
        dominant_mhc_class(df, it["binder_class"]) for it in items if it["kind"] == "aggregate"}
    legend_sections = [("MHC class", [
        {"label": m, "kind": "color", "fill": get_mhc_fill_edge(m)[0], "edge": "black"}
        for m in classes_in_palette_order(used)])]
    legend_sections.append(("Statistic", [{"label": "Median", "kind": "vline"}]))
    if (n_sub < VIOLIN_MIN_N).any() or (n_agg < VIOLIN_MIN_N).any():
        legend_sections.append(("Individual structures", [
            {"label": f"n < {VIOLIN_MIN_N}", "kind": "marker", "marker": "o", "facecolor": "#dddddd",
             "edgecolor": "black"}]))
    build_manual_legend(ax_s, legend_sections)

    fig.suptitle(title or "Ligand contacts & solvent exposure by binder_class / mhc_class", y=1.02)
    fig.tight_layout()
    fig.savefig(f"{out_stem}.pdf")
    fig.savefig(f"{out_stem}.png", dpi=DPI_PNG)
    plt.close(fig)
    print(f"Saved: {out_stem}.png/.pdf")


def sasa_col():
    return "pct_ligand_accessible" if SASA_METRIC == "pct" else "n_ligand_accessible"


def sasa_label():
    if SASA_METRIC == "pct":
        return f"Ligand atoms solvent-accessible (%)\n(SASA ≥ {SASA_ATOM_THRESHOLD:g} Å²)"
    return f"Solvent-accessible ligand heavy atoms (n)\n(SASA ≥ {SASA_ATOM_THRESHOLD:g} Å²)"


def sasa_lim(df):
    if SASA_METRIC == "pct":
        return (-2, 102)
    m = np.nanmax(df[sasa_col()].values)
    return (-0.02 * m, 1.05 * m)


# ============================================================================
# 6) Main
# ============================================================================
def main(argv=None):
    global VIOLIN_MIN_N, CONTACT_CUTOFF, SASA_ATOM_THRESHOLD, SASA_CONTEXT, SASA_METRIC
    ap = argparse.ArgumentParser(description="Binder x MHC violins (contact ratio with the ligand and % of accessible "
                                             "ligand atoms) + extreme structures with B-factor 0/1.")
    ap.add_argument("--out-dir", default=str(OUT_DIR), help="output folder")
    ap.add_argument("--cutoff", type=float, default=CONTACT_CUTOFF, help="Å, contact between heavy atoms")
    ap.add_argument("--sasa-threshold", type=float, default=SASA_ATOM_THRESHOLD, help="Å² for an 'accessible' atom")
    ap.add_argument("--sasa-points", type=int, default=SASA_N_POINTS,
                    help="points per atom in the Shrake-Rupley SASA")
    ap.add_argument("--sasa-context", choices=("pmhc", "complex"), default=SASA_CONTEXT,
                    help="pmhc: ligand SASA in MHC + ligand (no binder); complex: with the binder docked")
    ap.add_argument("--sasa-metric", choices=("pct", "count"), default=SASA_METRIC,
                    help="pct: %% of accessible ligand heavy atoms; count: absolute number of accessible atoms")
    ap.add_argument("--min-violin-n", type=int, default=VIOLIN_MIN_N,
                    help="minimum number of structures for a violin to be drawn")
    ap.add_argument("--layout", choices=("vertical", "split", "panels"), default="horizontal",
                    help="vertical (default): 2 side-by-side panels, categories on the X axis, vertical violins; "
                         "split: upper/lower half of "
                         "each row (2 x axes, categories on the Y axis); panels: 2 side-by-side panels, categories "
                         "on the Y axis, horizontal violins")
    ap.add_argument("--extremes-n", type=int, default=EXTREMES_N,
                    help="number of most/least buried structures written with B-factor 0/1 (0 = none)")
    ap.add_argument("--extremes-min-ligand-atoms", type=int, default=EXTREMES_MIN_LIGAND_ATOMS,
                    help="ignores ligands with fewer atoms when choosing the extremes (avoids quantized %%)")
    ap.add_argument("--workers", type=int, default=N_WORKERS,
                    help="parallel processes used to measure the structures")
    ap.add_argument("--recompute", action="store_true", help="ignore the metric cache")
    ap.add_argument("--title", default=None, help="figure title (default: none)")
    args = ap.parse_args(argv)

    VIOLIN_MIN_N, CONTACT_CUTOFF, SASA_ATOM_THRESHOLD = args.min_violin_n, args.cutoff, args.sasa_threshold
    SASA_CONTEXT = args.sasa_context
    SASA_METRIC = args.sasa_metric
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    apply_nature_style()

    pop = load_population()
    binder_chains, ligand_chains = load_chain_sets()
    print(f"Canonical population: {len(pop)} structures | {pop.groupby(['binder_class', MHC_COL]).ngroups} combinations")

    prm = dict(cutoff=args.cutoff, probe=SASA_PROBE_RADIUS, points=args.sasa_points,
               threshold=args.sasa_threshold, mhc_chain=MHC_CHAIN_ID, context=args.sasa_context)
    metrics = compute_metrics(pop, binder_chains, ligand_chains, prm, args.workers, args.recompute)
    df = pop.merge(metrics.drop(columns=["cutoff", "sasa_probe", "sasa_points", "sasa_threshold", "sasa_context"]),
                   on="pdb_id", how="left")

    print("\nStatus per structure:\n" + df["status"].value_counts().to_string())
    bad = df[~df["status"].isin(["ok", "no_ligand"])]
    if len(bad):
        print("  WARNING -- dropped because of an error:", bad[["pdb_id", "status"]].values.tolist())
    df = df[df["status"] == "ok"].dropna(subset=["contact_ratio", "pct_ligand_accessible"])

    all_combos = set(map(tuple, pop[["binder_class", MHC_COL]].drop_duplicates().values))
    with_lig = set(map(tuple, df[["binder_class", MHC_COL]].drop_duplicates().values))
    print(f"\nCombinations: {len(all_combos)} in total | {len(with_lig)} with a ligand (plotted)")
    for b, m in sorted(all_combos - with_lig):
        print(f"  no ligand, not in the figure: {b} · {m}")

    summary = (df.groupby(["binder_class", MHC_COL])
                 .agg(n=("pdb_id", "size"),
                      ratio_median=("contact_ratio", "median"), ratio_q1=("contact_ratio", lambda s: s.quantile(.25)),
                      ratio_q3=("contact_ratio", lambda s: s.quantile(.75)),
                      pct_acc_median=("pct_ligand_accessible", "median"),
                      pct_acc_q1=("pct_ligand_accessible", lambda s: s.quantile(.25)),
                      pct_acc_q3=("pct_ligand_accessible", lambda s: s.quantile(.75)),
                      n_acc_median=("n_ligand_accessible", "median"),
                      n_acc_q1=("n_ligand_accessible", lambda s: s.quantile(.25)),
                      n_acc_q3=("n_ligand_accessible", lambda s: s.quantile(.75))).reset_index())
    df.to_csv(out_dir / "ligand_mhc_per_structure.csv", index=False)
    summary.to_csv(out_dir / "ligand_mhc_per_combination.csv", index=False)

    items = build_items(df, MIN_N_PER_GROUP)
    print(f"{len(items)} rows on the Y axis ({sum(i['kind'] == 'aggregate' for i in items)} binders, "
          f"{sum(i['kind'] == 'sub' for i in items)} mhc_class sub-rows)")
    suffix = "_count" if SASA_METRIC == "count" else ""
    out_stem = str(out_dir / f"violin_ligand_mhc_{args.layout}{suffix}")
    if args.layout == "vertical":
        plot_figure_vertical(df, items, out_stem, title=args.title)
    else:
        plot_figure(df, items, out_stem, layout=args.layout, title=args.title)

    if args.extremes_n > 0:
        export_extremes(df, binder_chains, ligand_chains, prm, out_dir, args.extremes_n,
                        args.extremes_min_ligand_atoms, args.workers)


# figure variants (arguments of main())
VARIANTS = [[], ["--sasa-metric", "count"], ["--layout", "split"], ["--layout", "split", "--sasa-metric", "count"],
            ["--layout", "panels"], ["--layout", "vertical"]]


def add_arguments(p):
    p.add_argument("--all-variants", action="store_true",
                   help="create the 6 variants (horizontal/split/panels/vertical, pct/count)")
    p.add_argument("--recompute", action="store_true", help="ignore the metric cache (cache/ligand_mhc_metrics_cache.csv)")
    p.add_argument("extra", nargs="*", help="detailed options, after --  (e.g. -- --layout split)")


def cli(args):
    from analysis.common.style import reset_rc
    base = (["--recompute"] if args.recompute else []) + list(args.extra)
    # main() stores these parameters as module globals; reset them between variants
    keys = ("VIOLIN_MIN_N", "CONTACT_CUTOFF", "SASA_ATOM_THRESHOLD", "SASA_CONTEXT", "SASA_METRIC")
    defaults = {k: globals()[k] for k in keys}
    for i, v in enumerate(VARIANTS if args.all_variants else [[]]):
        globals().update(defaults)
        reset_rc()
        main(base + v if i == 0 else [a for a in base if a != "--recompute"] + v)


if __name__ == "__main__":
    main()
