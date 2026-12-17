"""Composition of the MHC-binder interface: secondary structure and amino acids per class.

Output in results/interface_composition/:
  ss_distribution_by_class.{png,svg}
  heatmap_aa_binder_interface.{png,svg}, heatmap_aa_composition_stacked_binder.{png,svg}
  heatmap_aa_mhc_interface_by_mhcclass.{png,svg}, heatmap_aa_composition_stacked_mhc.{png,svg}"""
from analysis.common import paths
from analysis.binders.population import load_interface_population

OUT = paths.RESULTS / "interface_composition"


def setup_and_binder_residues():
    global BASE_FONT_SIZE, COMPLEXES_DIR, CUTOFF, NeighborSearch, OUTPUT_DIR, PDB, _, binder_chains
    global chain, df_res, get_binder_chains, get_binder_interface_residues, np, os, parser, pd
    global pdb_id, plt, records, residues, resname, resnum, row, sns
    import os
    import pandas as pd
    import numpy as np
    import matplotlib.pyplot as plt
    import seaborn as sns
    from Bio import PDB
    from Bio.PDB import NeighborSearch

    COMPLEXES_DIR = str(paths.MHC_BINDER_DIR)
    OUTPUT_DIR    = str(OUT)

    # ---------------- Figure font size --------------------------------------------
    # Base size of all figures: titles, labels, ticks, legends and annotations are
    # offsets from this single value.
    BASE_FONT_SIZE = 12

    # Shared population (see binders/population.py): puts df_iface, contacts, ann,
    # SUPP_GENE, DAYHOFF, get_binder_chains ... in the module namespace.
    globals().update(load_interface_population())

    parser = PDB.PDBParser(QUIET=True)
    CUTOFF = 4


    def get_binder_chains(pdb_id, row):
        """Binder chains of a pdb_id: binders_annotations_filtered (UniProt/GO
        annotation of each binder chain), or interface_string when the pdb_id
        has no annotation there."""
        chs = ann[ann["pdb_id"] == pdb_id]["new_chain"].unique().tolist()
        if not chs and pd.notna(row.get("interface_string", np.nan)):
            chs = list(row["interface_string"].split("_")[1])
        return chs


    def get_binder_interface_residues(pdb_id, binder_chains):
        fpath = os.path.join(COMPLEXES_DIR, f"{pdb_id}_mhc_complex.pdb")
        if not os.path.exists(fpath):
            return []
        try:
            structure = parser.get_structure(pdb_id, fpath)[0]
            if "A" not in structure:
                return []
            mhc_atoms = list(structure["A"].get_atoms())
            ns = NeighborSearch(mhc_atoms)
            residues = []  # tuples (resname, chain_id, resnum)
            for chain_id in binder_chains:
                if chain_id not in structure:
                    continue
                for res in structure[chain_id].get_residues():
                    resname = res.get_resname()
                    n_contacts = sum(
                        1 for atom in res.get_atoms()
                        if ns.search(atom.get_vector().get_array(), CUTOFF)
                    )
                    if n_contacts >= 2:
                        resnum = res.id[1]
                        residues.append((resname, chain_id, resnum))
            return residues
        except Exception:
            return []

    print("Extracting interface residues of the binders...")
    records = []
    for _, row in df_iface.iterrows():
        pdb_id = row["pdb_id"]
        # Binder chains: see get_binder_chains(). The groove peptide is excluded:
        # contact here is always binder<->MHC.
        binder_chains = get_binder_chains(pdb_id, row)

        residues = get_binder_interface_residues(pdb_id, binder_chains)
        # Per-structure report
        print(f"{pdb_id}: {residues}")
        for resname, chain, resnum in residues:
            records.append({
                "pdb_id":       pdb_id,
                "resname":      resname,
                "residue_num":  resnum,
                "binder_class": row["binder_class"],
                "dayhoff":      DAYHOFF.get(resname, "Other"),
            })

    df_res = pd.DataFrame(records)
    print(f"Residues extracted: {len(df_res)}")
    print(df_res["binder_class"].value_counts())


def secondary_structure():
    global SS3_CHAR_MAP, SS3_MAP, SS_COLORS, SS_ORDER, _, binder_chains, chain, chain_id
    global coords, df_ss, e, errors, fpath, i, interface_indices, interface_residues
    global mhc_atoms, model, n_contacts, np, ns, pdb_id, pydssp, res
    global residues, residues_valid, row, ss3, ss_raw, ss_records, ss_val
    # ── SS distribution with pydssp (no external binary) ─────────────────────────
    import pydssp
    import numpy as np

    SS3_MAP = {0: "Coil", 1: "Helix", 2: "Sheet",   # integer output of pydssp
               3: "Coil", 4: "Coil",  5: "Coil",
               6: "Coil", 7: "Coil"}

    # pydssp versions differ in the mapping; recent ones return chars
    SS3_CHAR_MAP = {
        "H": "Helix", "G": "Helix", "I": "Helix",
        "E": "Sheet", "B": "Sheet",
        "T": "Coil",  "S": "Coil",  "-": "Coil", "C": "Coil",
    }

    SS_ORDER  = ["Helix", "Sheet", "Coil"]
    SS_COLORS = {"Helix": "#E07B54", "Sheet": "#4F8FC0", "Coil": "#82BB6E"}

    print("Computing SS with pydssp...")
    ss_records = []
    errors = []

    for _, row in df_iface.iterrows():
        pdb_id        = row["pdb_id"]
        # Binder chains: see get_binder_chains(). Contact is always
        # binder<->MHC, never peptide<->MHC.
        binder_chains = get_binder_chains(pdb_id, row)
        fpath         = os.path.join(COMPLEXES_DIR, f"{pdb_id}_mhc_complex.pdb")
        if not os.path.exists(fpath):
            continue
        try:
            model = parser.get_structure(pdb_id, fpath)[0]
            # neighbor search for contacts with the MHC
            if "A" not in model:
                continue
            mhc_atoms = list(model["A"].get_atoms())
            ns = NeighborSearch(mhc_atoms)

            for chain_id in binder_chains:
                if chain_id not in model:
                    continue
                chain = model[chain_id]
                # Residues with a CA (includes modified amino acids such as CGU/MSE,
                # written as HETATM but part of the backbone: dropping them would
                # break the chain passed to pydssp). Water/ligands are left out by
                # the complete-backbone test below.
                residues = [r for r in chain.get_residues() if "CA" in r]
                if len(residues) < 4:   # pydssp needs at least 4 residues
                    continue

                # --- keep only the interface residues ---
                interface_residues = []
                for res in residues:
                    # Number of atoms of the residue in contact (<= CUTOFF)
                    n_contacts = sum(
                        1 for atom in res.get_atoms()
                        if ns.search(atom.get_vector().get_array(), CUTOFF)
                    )
                    if n_contacts >= 2:
                        interface_residues.append(res)
                # No interface residue: skip this chain
                if not interface_residues:
                    continue

                # pydssp needs a contiguous chain, so SS is computed for the whole
                # chain and only the interface residues are recorded.
                coords = np.array([
                    [atom.get_vector().get_array()
                     for atom in [r["N"], r["CA"], r["C"], r["O"]]
                     if atom.get_name() in ("N", "CA", "C", "O")]
                    for r in residues
                    if all(a in r for a in ("N", "CA", "C", "O"))
                ], dtype=np.float32)

                residues_valid = [r for r in residues
                                  if all(a in r for a in ("N", "CA", "C", "O"))]
                if len(residues_valid) < 4:
                    continue

                coords = np.stack([
                    np.array([r[a].get_vector().get_array()
                              for a in ("N", "CA", "C", "O")])
                    for r in residues_valid
                ])   # shape (L, 4, 3)

                ss_raw = pydssp.assign(coords)   # array of chars or ints, shape (L,)

                # Record only the residues of the interface list (compared by index)
                interface_indices = {i for i, r in enumerate(residues_valid)
                                     if r in interface_residues}

                for i, ss_val in enumerate(ss_raw):
                    if i not in interface_indices:
                        continue   # not an interface residue
                    # Normalize: may be a char ('H','E',...) or an int
                    if isinstance(ss_val, (int, np.integer)):
                        ss3 = SS3_MAP.get(int(ss_val), "Coil")
                    else:
                        ss3 = SS3_CHAR_MAP.get(str(ss_val), "Coil")
                    ss_records.append({
                        "pdb_id":       pdb_id,
                        "binder_class": row["binder_class"],
                        "ss3":          ss3,
                    })
        except Exception as e:
            errors.append((pdb_id, str(e)))

    print(f"Residues with assigned SS : {len(ss_records):,}")
    print(f"Structures with errors    : {len(errors)}"
          + (f"  — ex: {errors[0]}" if errors else ""))

    df_ss = pd.DataFrame(ss_records)


def plot_ss_distribution():
    global SS_COLORS, ax_bar, b, bottom, custom_order, fig, fmt, i
    global mpl, mticker, n_groups, ss, ss_counts, ss_frac, v, vals
    global x
    # ── Secondary structure distribution by binder class ─────────────────────────
    import matplotlib.ticker as mticker
    import matplotlib as mpl

    # Publication style
    mpl.rcParams.update({
        "font.family":      "sans-serif",
        "font.sans-serif":  ["Arial", "Helvetica", "DejaVu Sans"],
        "font.size":        BASE_FONT_SIZE,
        "axes.linewidth":   0.8,
        "xtick.major.width": 0.8,
        "ytick.major.width": 0.8,
        "xtick.major.size":  3,
        "ytick.major.size":  3,
        "pdf.fonttype":     42,   # editable text in Illustrator/Inkscape
        "svg.fonttype":     "none",
    })

    ss_counts = (
        df_ss.groupby(["binder_class", "ss3"])
        .size()
        .unstack(fill_value=0)
        .reindex(columns=SS_ORDER, fill_value=0)
    )
    ss_frac = ss_counts.div(ss_counts.sum(axis=1), axis=0)

    # Define custom order (without counts)
    custom_order = [
        "TCRα|TCRβ",         # n=297  |  CD1, HLA Class Ia, HLA Class Ib, MR1
        "TCRδ|TCRγ",         # n=5  |  CD1, HLA Class Ia, MR1
        "TCRβ|TCRδ",         # n=3  |  CD1, HLA Class Ia
        "TCRα|VHH",          # n=1  |  CD1
        "KIR2",              # n=10  |  HLA Class Ia
        "KIR3",              # n=18  |  HLA Class Ia
        "NKG2D",             # n=10  |  MIC, OMCP, ULBP
        "CD94|NKG2A",        # n=1  |  HLA Class Ib
        "AbH|AbL",           # n=36  |  FcRn, HLA Class Ia, HLA Class Ib, ULBP, ZAG
        "ALB|AbH",           # n=1  |  FcRn
        "ALB",               # n=2  |  FcRn
        "TAPBP",             # n=3  |  HLA Class Ia
        "F7",                # n=1  |  EPCR
        "TFR",               # n=1  |  HFE
        "E3",                # n=2  |  HLA Class Ia
        "US2",               # n=1  |  HLA Class Ia
        "Echo 11",           # n=2  |  FcRn
        "Echo 18",           # n=1  |  FcRn
        "Echo 30",           # n=1  |  FcRn
        "Echo 6",            # n=1  |  FcRn  (see rosetta_missing_supplement.csv)
        "VP90",              # n=4  |  FcRn
        "UL16",              # n=1  |  MIC
        "TNF",               # n=1  |  2L
        "TRACeR-I",          # n=1  |  HLA Class Ia
        "PfEMP1",            # n=3  |  EPCR
        "Synthetic PfEMP1",  # n=1  |  EPCR
        "scFv",              # n=1  |  HLA Class Ia
        "miBd",              # n=3  |  HLA Class Ia
        "DARPin",            # n=1  |  HLA Class Ia
        "VHH",               # n=2  |  CD1, HLA Class Ia
    ]
    # Reindex to custom order, keeping only classes that exist
    ss_frac = ss_frac.reindex([c for c in custom_order if c in ss_frac.index])
    n_groups = len(ss_frac)

    # Colorblind-safe palette (Wong 2011)
    SS_COLORS = {"Helix": "#D55E00", "Sheet": "#0072B2", "Coil": "#009E73"}

    fig, ax_bar = plt.subplots(
        1, 1,
        figsize=(max(6, n_groups * 1.2), 4.5),  # adjusted height to remove lower panel
    )

    x      = np.arange(n_groups)
    bottom = np.zeros(n_groups)

    for ss in SS_ORDER:
        vals = ss_frac[ss].values
        ax_bar.bar(
            x, vals, bottom=bottom,
            color=SS_COLORS[ss], label=ss,
            edgecolor="white", linewidth=0.6, width=0.68,
        )
        for i, (v, b) in enumerate(zip(vals, bottom)):
            if v >= 0.09:
                ax_bar.text(
                    i, b + v / 2, f"{v:.0%}",
                    ha="center", va="center",
                    fontsize=BASE_FONT_SIZE - 1.5, fontweight="bold", color="white",
                )
        bottom += vals

    ax_bar.set_ylim(0, 1.06)
    ax_bar.yaxis.set_major_formatter(mticker.PercentFormatter(xmax=1, decimals=0))
    ax_bar.set_ylabel("Residue fraction", fontsize=BASE_FONT_SIZE)
    ax_bar.spines[["top", "right"]].set_visible(False)
    ax_bar.tick_params(axis="y", labelsize=BASE_FONT_SIZE - 1)
    ax_bar.legend(
        title="Secondary\nstructure",
        bbox_to_anchor=(1.01, 0.5), loc="center left",
        frameon=False, fontsize=BASE_FONT_SIZE - 0.5, title_fontsize=BASE_FONT_SIZE - 1,
        handlelength=1.2, handleheight=1.0,
    )

    # Panel title as a figure-level label (journal style: avoid bold titles inside axes)
    ax_bar.set_title(
        "Secondary structure composition by binder class",
        fontsize=BASE_FONT_SIZE + 1, pad=8, fontweight="bold", loc="left",
    )

    ax_bar.set_xticks(x)
    ax_bar.set_xticklabels(ss_frac.index, rotation=40, ha="right", fontsize=BASE_FONT_SIZE - 0.5)

    for fmt in ("png", "svg"):
        fig.savefig(
            f"{OUTPUT_DIR}/ss_distribution_by_class.{fmt}",
            dpi=300, bbox_inches="tight", transparent=(fmt == "svg"),
        )

    plt.close('all')
    print(f"Saved → {OUTPUT_DIR}/ss_distribution_by_class.{{png,svg}}")


def plot_aa_binder_heatmap():
    global AA_GROUP_COLORS, AA_LABEL_COLOR, AA_ORDER, AA_TO_GROUP, aa, ax, cbar, existing_custom
    global fig, fig_h, fig_w, fmt, n_cols, n_rows, pivot, pivot_norm
    global remaining, tick_label
    # ── Amino acid composition of binder interface residues ───────────────────────

    # Fixed amino-acid order on the X axis (left -> right)
    AA_ORDER = [
        "GLY", "ALA", "VAL", "LEU", "ILE", "PRO", "MET",
        "PHE", "TYR", "TRP",
        "SER", "THR", "CYS", "ASN", "GLN",
        "ASP", "GLU",
        "LYS", "ARG", "HIS",
    ]

    # Color of the residue NAME on the X axis, by physicochemical class
    AA_GROUP_COLORS = {
        "Hydrophobic":  "#2F2F2F",   # dark gray
        "Aromatic":          "#8C6D1F",   # gold
        "Neutral": "#1B5E20",   # green
        "Acidic":            "#8B1E3F",   # wine
        "Basic":             "#005F73",   # petrol blue
    }
    AA_TO_GROUP = {
        "GLY": "Hydrophobic", "ALA": "Hydrophobic", "VAL": "Hydrophobic",
        "LEU": "Hydrophobic", "ILE": "Hydrophobic", "PRO": "Hydrophobic",
        "MET": "Hydrophobic",
        "PHE": "Aromatic", "TYR": "Aromatic", "TRP": "Aromatic",
        "SER": "Neutral", "THR": "Neutral", "CYS": "Neutral",
        "ASN": "Neutral", "GLN": "Neutral",
        "ASP": "Acidic", "GLU": "Acidic",
        "LYS": "Basic", "ARG": "Basic", "HIS": "Basic",
    }
    AA_LABEL_COLOR = {aa: AA_GROUP_COLORS[grp] for aa, grp in AA_TO_GROUP.items()}

    pivot = (
        df_res[df_res["resname"].isin(AA_ORDER)]
        .groupby(["binder_class", "resname"])
        .size()
        .reset_index(name="n")
        .pivot(index="binder_class", columns="resname", values="n")
        .fillna(0)
        .reindex(columns=AA_ORDER, fill_value=0)
    )
    pivot_norm = pivot.div(pivot.sum(axis=1), axis=0)
    pivot_norm = pivot_norm.sort_values(
        by=[aa for aa in AA_ORDER if DAYHOFF[aa] == "Hydrophobic"],
        ascending=False,
    )

    existing_custom = [c for c in custom_order if c in pivot_norm.index]
    remaining = [c for c in pivot_norm.index if c not in custom_order]
    pivot_norm = pivot_norm.reindex(existing_custom + sorted(remaining))

    n_rows = len(pivot_norm)
    n_cols = len(AA_ORDER)
    fig_w  = max(12, n_cols * 0.62)
    fig_h  = max(3.5, n_rows * 0.45) + 0.6

    fig, ax = plt.subplots(figsize=(fig_w, fig_h))

    sns.heatmap(
        pivot_norm,
        ax=ax,
        cmap="viridis",
        vmin=0, vmax=pivot_norm.values.max(),
        linewidths=0.3,
        linecolor="#dddddd",
        annot=False,
        cbar_kws={"label": "Residue fraction", "shrink": 0.65, "aspect": 22},
    )

    cbar = ax.collections[0].colorbar
    cbar.ax.tick_params(labelsize=BASE_FONT_SIZE - 1)
    cbar.set_label("Residue fraction", fontsize=BASE_FONT_SIZE - 0.5)
    cbar.outline.set_linewidth(0.6)

    ax.set_title(
        "Amino acid composition of binder interface residues",
        fontsize=BASE_FONT_SIZE + 1, fontweight="bold", loc="left", pad=8,
    )
    ax.set_xlabel("Amino acid", fontsize=BASE_FONT_SIZE, labelpad=8)
    ax.set_ylabel("Binder class", fontsize=BASE_FONT_SIZE, labelpad=6)
    ax.tick_params(axis="x", labelsize=BASE_FONT_SIZE - 1, rotation=45)
    ax.tick_params(axis="y", labelsize=BASE_FONT_SIZE - 1, rotation=0)
    ax.set_ylim(n_rows + 0.02, -0.02)

    # Color each residue name on the X axis by physicochemical class
    for tick_label in ax.get_xticklabels():
        aa = tick_label.get_text()
        tick_label.set_color(AA_LABEL_COLOR.get(aa, "black"))
        tick_label.set_fontweight("bold")

    plt.tight_layout()

    for fmt in ("png", "svg"):
        fig.savefig(
            f"{OUTPUT_DIR}/heatmap_aa_binder_interface.{fmt}",
            dpi=300, bbox_inches="tight", transparent=(fmt == "svg"),
        )
    plt.close('all')
    print(f"Saved → {OUTPUT_DIR}/heatmap_aa_binder_interface.{{png,svg}}")


def plot_aa_binder_stacked():
    global STACKED_LABEL_FONTSIZE, STACKED_TICK_FONTSIZE, plot_aa_composition_stacked
    # ── Stacked heatmap: individual composition (20 AA) + grouped ────────────────
    # Heatmap of the individual amino-acid composition (20 residues) right above
    # the heatmap grouped by physicochemical class (5 groups, AA_TO_GROUP), same
    # columns (class), separated by a blank space. Values in percentage.

    STACKED_TICK_FONTSIZE = 20
    STACKED_LABEL_FONTSIZE = 22

    def plot_aa_composition_stacked(pivot_norm, out_stub):
        group_order = list(dict.fromkeys(AA_TO_GROUP.values()))
        group_df = pd.DataFrame({
            grp: pivot_norm[[aa for aa in pivot_norm.columns if AA_TO_GROUP.get(aa) == grp]].sum(axis=1)
            for grp in group_order
        })[group_order]

        aa_df_t = (pivot_norm * 100).T      # rows = amino acid, columns = class
        group_df_t = (group_df * 100).T      # rows = group, columns = class

        n_cols = aa_df_t.shape[1]
        fig_width = max(6, 0.35 * n_cols + 3)

        fig = plt.figure(figsize=(fig_width, 14))
        gs = fig.add_gridspec(
            nrows=2, ncols=1,
            height_ratios=[len(aa_df_t), len(group_df_t) * 1.6],
            hspace=0.15,
        )
        ax_top = fig.add_subplot(gs[0])
        ax_bottom = fig.add_subplot(gs[1])

        sns.heatmap(
            aa_df_t, cmap="viridis", linewidths=0.5, linecolor="white",
            vmin=0, vmax=aa_df_t.values.max(),
            cbar_kws={"label": "Composition (%)", "fraction": 0.04, "aspect": 40},
            ax=ax_top,
        )
        for tick_label in ax_top.get_yticklabels():
            aa = tick_label.get_text()
            tick_label.set_color(AA_LABEL_COLOR.get(aa, "black"))
        plt.setp(ax_top.get_yticklabels(), rotation=0, fontsize=STACKED_TICK_FONTSIZE)
        ax_top.tick_params(axis="x", labelbottom=False, bottom=False)
        ax_top.set_xlabel("")
        ax_top.set_ylabel("")
        cbar_top = ax_top.collections[0].colorbar
        cbar_top.ax.tick_params(labelsize=STACKED_TICK_FONTSIZE)
        cbar_top.set_label("Composition (%)", fontsize=STACKED_LABEL_FONTSIZE)

        sns.heatmap(
            group_df_t, cmap="viridis", linewidths=0.5, linecolor="white",
            vmin=0, vmax=group_df_t.values.max(),
            cbar_kws={"label": "Composition (%)", "fraction": 0.04, "aspect": 40},
            ax=ax_bottom,
        )
        for tick_label in ax_bottom.get_yticklabels():
            grp = tick_label.get_text()
            tick_label.set_color(AA_GROUP_COLORS.get(grp, "black"))
        plt.setp(ax_bottom.get_yticklabels(), rotation=0, fontsize=STACKED_TICK_FONTSIZE)
        plt.setp(ax_bottom.get_xticklabels(), rotation=45, ha="right", fontsize=STACKED_TICK_FONTSIZE)
        ax_bottom.set_xlabel("")
        ax_bottom.set_ylabel("")
        cbar_bottom = ax_bottom.collections[0].colorbar
        cbar_bottom.ax.tick_params(labelsize=STACKED_TICK_FONTSIZE)
        cbar_bottom.set_label("Composition (%)", fontsize=STACKED_LABEL_FONTSIZE)

        for fmt in ("png", "svg"):
            fig.savefig(f"{out_stub}.{fmt}", dpi=300, bbox_inches="tight", transparent=(fmt == "svg"))
        plt.close('all')
        print(f"Saved → {out_stub}.{{png,svg}}")


    plot_aa_composition_stacked(
        pivot_norm,
        f"{OUTPUT_DIR}/heatmap_aa_composition_stacked_binder",
    )


def check_custom_order():
    global cls, missing_in_custom, unique_classes
    # Classes present in the data but not in custom_order
    unique_classes = df_res["binder_class"].dropna().unique()
    missing_in_custom = [c for c in unique_classes if c not in custom_order]

    print(f"Classes in the data: {len(unique_classes)}")
    print(f"Classes in custom_order: {len(custom_order)}")
    print(f"\nClasses in the data but NOT in custom_order ({len(missing_in_custom)}):")
    for cls in sorted(missing_in_custom):
        print(f"  - {cls}")


def plot_aa_mhc_heatmap():
    global COLOR_CLASS, MHC_CLASS_ORDER, _, aa, ax, binder_chains_from_contacts, cbar, chain
    global df_res_mhc, existing, fig, fig_h, fig_w, fmt, get_mhc_interface_residues, n_cols
    global n_rows, pdb_id, pivot_mhc, pivot_norm_mhc, records_mhc, remaining, residues, resname
    global resnum, row, tick_label
    # ── Extraction and heatmap: MHC interface residues (per MHC class) ───────────

    def get_mhc_interface_residues(pdb_id, binder_chains):
        fpath = os.path.join(COMPLEXES_DIR, f"{pdb_id}_mhc_complex.pdb")
        if not os.path.exists(fpath):
            return []
        try:
            structure = parser.get_structure(pdb_id, fpath)[0]
            if "A" not in structure:
                return []
            binder_atoms = []
            for chain_id in binder_chains:
                if chain_id in structure:
                    binder_atoms.extend(list(structure[chain_id].get_atoms()))
            if not binder_atoms:
                return []
            ns = NeighborSearch(binder_atoms)
            residues = []
            for res in structure["A"].get_residues():
                # Any residue with a CA (includes modified HETATM amino acids).
                if "CA" not in res:
                    continue
                resname = res.get_resname()
                n_contacts = sum(
                    1 for atom in res.get_atoms()
                    if ns.search(atom.get_vector().get_array(), CUTOFF)
                )
                if n_contacts >= 2:
                    residues.append((resname, "A", res.id[1]))
            return residues
        except Exception:
            return []

    print("Extracting interface residues of the MHC (chain A)...")
    records_mhc = []
    for _, row in df_iface.iterrows():
        pdb_id = row["pdb_id"]
        # Binder chains: see get_binder_chains(). The groove peptide is excluded from
        # the contact count: contact here is always binder<->MHC.
        binder_chains_from_contacts = get_binder_chains(pdb_id, row)

        residues = get_mhc_interface_residues(pdb_id, binder_chains_from_contacts)
        for resname, chain, resnum in residues:
            records_mhc.append({
                "pdb_id":      pdb_id,
                "resname":     resname,
                "residue_num": resnum,
                "mhc_class":   row["mhc_class"],
                "dayhoff":     DAYHOFF.get(resname, "Other"),
            })

    df_res_mhc = pd.DataFrame(records_mhc)
    print(f"MHC residues extracted: {len(df_res_mhc)}")
    print(df_res_mhc["mhc_class"].value_counts())

    # ── Heatmap ───────────────────────────────────────────────────────────────────

    pivot_mhc = (
        df_res_mhc[df_res_mhc["resname"].isin(AA_ORDER)]
        .groupby(["mhc_class", "resname"])
        .size()
        .reset_index(name="n")
        .pivot(index="mhc_class", columns="resname", values="n")
        .fillna(0)
        .reindex(columns=AA_ORDER, fill_value=0)
    )
    pivot_norm_mhc = pivot_mhc.div(pivot_mhc.sum(axis=1), axis=0)

    COLOR_CLASS = {
        "HLA Class Ia":     "#2878C8",
        "HLA Class Ib":     "#6BAEE0",
        "HLA Class Ia SC":  "#AAD0F0",
        "CD1":              "#C84820",
        "CD SC":            "#E07860",
        "OMCP":       "#F0A890",
        "EPCR":             "#158060",
        "MR1":              "#60C0A0",
        "MR1 SC":           "#30A080",
        "ZAG":              "#A06010",
        "FcRn":             "#808078",
        "MIC":              "#6058C8",
        "ULBP":             "#9090D8",
        "HFE":              "#C04070",
        "CPXV018":          "#A0A098",
        "UL18":             "#508010",
        "2L":               "#383836",
    }

    MHC_CLASS_ORDER = list(COLOR_CLASS.keys())

    existing = [c for c in MHC_CLASS_ORDER if c in pivot_norm_mhc.index]
    remaining = [c for c in pivot_norm_mhc.index if c not in MHC_CLASS_ORDER]
    pivot_norm_mhc = pivot_norm_mhc.reindex(existing + sorted(remaining))

    n_rows = len(pivot_norm_mhc)
    n_cols = len(AA_ORDER)
    fig_w  = max(12, n_cols * 0.62)
    fig_h  = max(3.5, n_rows * 0.45) + 0.6

    fig, ax = plt.subplots(figsize=(fig_w, fig_h))

    sns.heatmap(
        pivot_norm_mhc,
        ax=ax,
        cmap="viridis",
        vmin=0, vmax=pivot_norm_mhc.values.max(),
        linewidths=0.3,
        linecolor="#dddddd",
        annot=False,
        cbar_kws={"label": "Residue fraction", "shrink": 0.65, "aspect": 22},
    )

    cbar = ax.collections[0].colorbar
    cbar.ax.tick_params(labelsize=BASE_FONT_SIZE - 1)
    cbar.set_label("Residue fraction", fontsize=BASE_FONT_SIZE - 0.5)
    cbar.outline.set_linewidth(0.6)

    ax.set_title(
        "Amino acid composition of MHC interface residues",
        fontsize=BASE_FONT_SIZE + 1, fontweight="bold", loc="left", pad=8,
    )
    ax.set_xlabel("Amino acid", fontsize=BASE_FONT_SIZE, labelpad=8)
    ax.set_ylabel("MHC class", fontsize=BASE_FONT_SIZE, labelpad=6)

    # Explicit x-axis labels with the residue names
    ax.set_xticks(np.arange(n_cols) + 0.5)
    ax.set_xticklabels(AA_ORDER, rotation=45, ha="right", fontsize=BASE_FONT_SIZE - 0.5)
    ax.tick_params(axis="x", labelsize=BASE_FONT_SIZE - 0.5, length=0)

    ax.tick_params(axis="y", labelsize=BASE_FONT_SIZE - 1, rotation=0)
    ax.set_ylim(n_rows + 0.02, -0.02)

    # Color each residue name on the X axis by physicochemical class
    for tick_label in ax.get_xticklabels():
        aa = tick_label.get_text()
        tick_label.set_color(AA_LABEL_COLOR.get(aa, "black"))
        tick_label.set_fontweight("bold")

    plt.tight_layout()

    for fmt in ("png", "svg"):
        fig.savefig(
            f"{OUTPUT_DIR}/heatmap_aa_mhc_interface_by_mhcclass.{fmt}",
            dpi=300, bbox_inches="tight", transparent=(fmt == "svg"),
        )
    plt.close('all')
    print(f"Saved → {OUTPUT_DIR}/heatmap_aa_mhc_interface_by_mhcclass.{{png,svg}}")


def plot_aa_mhc_stacked():
    # ── Stacked heatmap: individual composition (20 AA) + grouped (MHC) ──────────
    plot_aa_composition_stacked(
        pivot_norm_mhc,
        f"{OUTPUT_DIR}/heatmap_aa_composition_stacked_mhc",
    )


STEPS = [setup_and_binder_residues, secondary_structure, plot_ss_distribution, plot_aa_binder_heatmap, plot_aa_binder_stacked, check_custom_order, plot_aa_mhc_heatmap, plot_aa_mhc_stacked]


def add_arguments(p):
    pass


def main(args=None):
    OUT.mkdir(parents=True, exist_ok=True)
    for step in STEPS:
        print(f"== {step.__name__}")
        step()
