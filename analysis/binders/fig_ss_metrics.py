"""Combined figure: interface secondary structure + Rosetta metrics per binder_class / mhc_class.

Creates 4 figures (horizontal/vertical x raw/area-normalized H-bonds) in
results/fig_ss_metrics/. The SS (pydssp) is cached in cache/ss_distribution_cache.csv
(--recompute-ss recomputes it).

Inputs:  the interface population (see binders/population.py) + the complexes in
         data/structures/mhc_binder/
Output:  results/fig_ss_metrics/fig_ss_metrics_{horizontal,vertical}{,_norm}.{png,pdf,svg}"""
from analysis.common import paths

OUT = paths.RESULTS / "fig_ss_metrics"
SS_CACHE = paths.CACHE / "ss_distribution_cache.csv"
FORCE_RECOMPUTE_SS = False


def step_binder_order():
    global BINDER_CLASS_ORDER
    # ============================================================================
    # BINDER ORDER IN THE FIGURE
    #
    # binder_class values from TOP to BOTTOM of the Y axis of the horizontal figures
    # (from LEFT to RIGHT in the vertical ones). Move the lines to reorder. The
    # comments (n and mhc_class of each binder) are informative.
    #
    # A binder_class that is NOT listed is placed automatically after the listed ones
    # (biological family + priority + count); listed names absent from the data are
    # ignored.
    # ============================================================================
    BINDER_CLASS_ORDER = [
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


# Combined publication figure (PDF + PNG). Panels:
#
#   1  Secondary-structure distribution (Helix/Sheet/Coil), from pydssp
#   2  Interface area (ΔSASA, Å²), from Rosetta
#   3  Shape Complementarity, from Rosetta
#   4  Satisfied H-bonds (n), from Rosetta
#
# The 4 panels share the same category axis: a thick bar/violin (full color) for
# the whole binder_class and thinner bars/half-violins, one per mhc_class, for the
# subgroups.


# 1. Paths, configuration and dependencies


def step_config():
    global AnchoredOffsetbox, BASE_FONT_SIZE, CATEGORY_CSV, CHAIN_INV_CSV, COMPLEXES_DIR, CSV_DIR, DPI_PNG, DrawingArea
    global EXCLUDE_PDB_IDS, HPacker, INTERFACE_TYPE_MAIN, Line2D, METRICS_CSV, MIN_N_PER_GROUP, MULTI_MHC_MIN_CLASSES, NeighborSearch
    global OUT_DIR, PDB, SAVE_PDF, SAVE_PNG, SS_CACHE_CSV, TextArea, VPacker, colorsys
    global itertools, json, mark, mpatches, mpl, mticker, name, np
    global os, path, pd, plt, re
    import os
    import re
    import json
    import colorsys
    import itertools

    import numpy as np
    import pandas as pd
    import matplotlib.pyplot as plt
    import matplotlib as mpl
    import matplotlib.ticker as mticker
    import matplotlib.patches as mpatches
    from matplotlib.offsetbox import DrawingArea, TextArea, HPacker, VPacker, AnchoredOffsetbox
    from matplotlib.lines import Line2D

    from Bio import PDB
    from Bio.PDB import NeighborSearch

    # --- Input paths ---

    COMPLEXES_DIR = str(paths.MHC_BINDER_DIR)
    CSV_DIR       = str(paths.BINDER_DATA)

    CATEGORY_CSV  = os.path.join(CSV_DIR, "interface_analysis_curated.csv")   # categories (binder_class / mhc_class)
    CHAIN_INV_CSV = os.path.join(CSV_DIR, "chain_inventory.csv")
    METRICS_CSV   = os.path.join(CSV_DIR, "interface_analysis_curated.csv")                  # metrics (violins)
    SS_CACHE_CSV  = str(SS_CACHE)       # cache of the SS calculation (pydssp)

    OUT_DIR = str(OUT)
    os.makedirs(OUT_DIR, exist_ok=True)

    SAVE_PDF = True     # vector version (.pdf)
    SAVE_PNG = True     # high-resolution raster version (.png)
    DPI_PNG  = 300

    INTERFACE_TYPE_MAIN = "full"   # interface type of the analyses

    # pdb_ids to EXCLUDE from the whole analysis. Applied to the canonical population
    # (df_cat), so it propagates to the metrics, the SS and every panel.
    # Case-insensitive 4-character codes.
    EXCLUDE_PDB_IDS = [
        # "1ao7",
        # "2x4p",
    ]

    # Categories with fewer samples are left out of the plots
    MIN_N_PER_GROUP = 1

    # Minimum number of distinct mhc_class values for a binder_class to be split into sub-violins/sub-bars
    MULTI_MHC_MIN_CLASSES = 2

    # Order of the binder_class groups: BINDER_CLASS_ORDER.

    BASE_FONT_SIZE = 12

    print("Configuration:")
    for name, path in [("Categories (SS)", CATEGORY_CSV),
                        ("Chain inventory", CHAIN_INV_CSV),
                        ("Metrics (violins)", METRICS_CSV)]:
        mark = "✓" if os.path.isfile(path) else "✗ NOT FOUND"
        print(f"  [{mark}] {name}: {path}")
    print(f"\nFigure output: {OUT_DIR}")
    print(f"SS cache: {SS_CACHE_CSV}")


# 2. Canonical categories (binder_class / mhc_class / n)


def step_population():
    global TCR_GREEK_LETTER_MAP, contacts, df_cat, exclude_set, fix_tcr_greek_letters, n_dup, not_found, removed
    # ============================================================================
    # Canonical categories (binder_class / mhc_class / n)
    # ============================================================================
    # Population: interface type INTERFACE_TYPE_MAIN, dG_total range, normalized
    # binder_class, 1 row per pdb_id.
    df_cat = pd.read_csv(CATEGORY_CSV)
    df_cat["pdb_id"] = df_cat["pdb_id"].astype(str).str.lower()
    df_cat["binder_class"] = df_cat["binder_class"].apply(
        lambda x: "|".join(sorted(str(x).split("|"))) if pd.notna(x) else x
    )

    # Greek letters in the TCR chains: the CSVs use TCRa/TCRb/TCRg/TCRd; the labels use
    # TCRα/TCRβ/TCRγ/TCRδ. Applied token by token (split on "|").
    TCR_GREEK_LETTER_MAP = {
        "TCRa": "TCRα",   # alpha
        "TCRb": "TCRβ",   # beta
        "TCRg": "TCRγ",   # gamma
        "TCRd": "TCRδ",   # delta
    }


    def fix_tcr_greek_letters(binder_class):
        if pd.isna(binder_class):
            return binder_class
        tokens = str(binder_class).split("|")
        tokens = [TCR_GREEK_LETTER_MAP.get(t, t) for t in tokens]
        return "|".join(tokens)


    df_cat["binder_class"] = df_cat["binder_class"].apply(fix_tcr_greek_letters)

    df_cat = df_cat[df_cat["dG_total"].between(-200, 0)]
    df_cat = df_cat[df_cat["interface_type"] == INTERFACE_TYPE_MAIN].copy()

    assert "mhc_class" in df_cat.columns, "CATEGORY_CSV must have the column 'mhc_class'"
    assert "interface_string" in df_cat.columns, "CATEGORY_CSV must have the column 'interface_string'"

    n_dup = df_cat["pdb_id"].duplicated().sum()
    if n_dup:
        print(f"WARNING: {n_dup} duplicated pdb_id(s) in CATEGORY_CSV after the filters -- "
              f"keeping the first occurrence of each.")
        df_cat = df_cat.drop_duplicates("pdb_id", keep="first")

    if EXCLUDE_PDB_IDS:
        exclude_set = {str(p).strip().lower() for p in EXCLUDE_PDB_IDS}
        removed = exclude_set & set(df_cat["pdb_id"])
        not_found = exclude_set - removed
        df_cat = df_cat[~df_cat["pdb_id"].isin(exclude_set)].copy()
        print(f"EXCLUDE_PDB_IDS: {len(removed)} pdb_id(s) removed from the canonical population: {sorted(removed)}")
        if not_found:
            print(f"  (not found in the canonical population, ignored: {sorted(not_found)})")

    contacts = pd.read_csv(CHAIN_INV_CSV)
    contacts["pdb_id"] = contacts["pdb_id"].astype(str).str.lower()

    print(f"Canonical population: {len(df_cat)} pdb_ids | "
          f"{df_cat['binder_class'].nunique()} binder_class | "
          f"{df_cat['mhc_class'].nunique()} mhc_class")
    print("\nbinder_class distribution (top 10):")
    print(df_cat["binder_class"].value_counts().head(100))


# 3. Violin metrics


def step_metrics():
    global METRIC_COLS, df_cat_for_merge, df_combined, df_metrics, df_metrics_raw, missing_cols, missing_ids, n_matched
    global n_total
    # ============================================================================
    # Violin metrics (dSASA_total, sc_value, interface_hbonds), merged into the
    # canonical categories (df_cat) by pdb_id. Labels and grouping always come from
    # df_cat.
    # ============================================================================
    METRIC_COLS = ["dSASA_total", "sc_value", "interface_hbonds"]

    df_metrics_raw = pd.read_csv(METRICS_CSV)
    df_metrics_raw["pdb_id"] = df_metrics_raw["pdb_id"].astype(str).str.lower()
    df_metrics_raw = df_metrics_raw[df_metrics_raw["interface_type"] == INTERFACE_TYPE_MAIN]

    missing_cols = [c for c in METRIC_COLS if c not in df_metrics_raw.columns]
    if missing_cols:
        raise ValueError(
            f"the metrics CSV lacks column(s) {missing_cols} -- check the column names "
            f"and adjust METRIC_COLS/METRIC_LABELS."
        )

    df_metrics = (
        df_metrics_raw[["pdb_id"] + METRIC_COLS]
        .drop_duplicates("pdb_id", keep="first")
    )

    # Left merge: the whole canonical population is kept; pdb_ids without metrics get
    # NaN (ignored by draw_violin). Columns of df_cat named as METRIC_COLS are
    # dropped first, to avoid _x/_y suffixes.
    df_cat_for_merge = df_cat.drop(columns=[c for c in METRIC_COLS if c in df_cat.columns])
    df_combined = df_cat_for_merge.merge(df_metrics, on="pdb_id", how="left")

    n_matched = df_combined[METRIC_COLS].notna().any(axis=1).sum()
    n_total = len(df_combined)
    print(f"Metric coverage: {n_matched}/{n_total} pdb_ids of the canonical population "
          f"have at least 1 metric "
          f"({n_matched / n_total:.0%})")
    if n_matched < n_total:
        missing_ids = df_combined.loc[df_combined[METRIC_COLS].isna().all(axis=1), "pdb_id"].tolist()
        print(f"  pdb_ids without metrics (absent from the violins): {missing_ids[:15]}"
              + (" ..." if len(missing_ids) > 15 else ""))


# 4. SS distribution via pydssp (cached)


def step_ss_distribution():
    global SS3_CHAR_MAP, SS3_INT_MAP, SS_CUTOFF, SS_ORDER, _get_binder_chains, compute_ss_records, df_ss, load_or_compute_ss
    global n_bc_covered, pydssp
    # ============================================================================
    # SS distribution per interface residue (pydssp; only residues with >=2 atoms in
    # contact with chain A, the MHC), labeled with the binder_class/mhc_class of
    # df_cat. The result is cached as CSV and recomputed only if the set of canonical
    # pdb_ids changes.
    # ============================================================================
    import pydssp

    SS_ORDER = ["Helix", "Sheet", "Coil"]

    SS3_CHAR_MAP = {
        "H": "Helix", "G": "Helix", "I": "Helix",
        "E": "Sheet", "B": "Sheet",
        "T": "Coil",  "S": "Coil",  "-": "Coil", "C": "Coil",
    }
    SS3_INT_MAP = {0: "Coil", 1: "Helix", 2: "Sheet",
                   3: "Coil", 4: "Coil",  5: "Coil", 6: "Coil", 7: "Coil"}

    SS_CUTOFF = 5.0   # Angstrom


    def _get_binder_chains(pdb_id, row, contacts_df):
        # Only chains typed as "binder". "peptide" is the epitope presented in the MHC
        # groove, a different molecule from the binder being classified, so it does
        # not enter the SS of a binder_class.
        chs = contacts_df[
            (contacts_df["pdb_id"] == pdb_id) &
            (contacts_df["probable_type"] == "binder")
        ]["raw_chain"].unique().tolist()
        if not chs and pd.notna(row.get("interface_string", np.nan)):
            chs = list(row["interface_string"].split("_")[1])
        return chs


    def compute_ss_records(df_categories, contacts_df, complexes_dir, cutoff=SS_CUTOFF):
        parser_local = PDB.PDBParser(QUIET=True)
        records, errors = [], []

        for _, row in df_categories.iterrows():
            pdb_id = row["pdb_id"]
            binder_chains = _get_binder_chains(pdb_id, row, contacts_df)
            if not binder_chains:
                errors.append((pdb_id, "no_binder_chains"))
                continue

            fpath = os.path.join(complexes_dir, f"{pdb_id}_mhc_complex.pdb")
            if not os.path.exists(fpath):
                errors.append((pdb_id, "pdb_not_found"))
                continue

            try:
                model = parser_local.get_structure(pdb_id, fpath)[0]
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
                    # break the chain passed to pydssp and lose real contact residues,
                    # e.g. the CGUs of the F7 Gla domain). Water/ligands are left out
                    # by the complete-backbone test (N/CA/C/O) below.
                    residues = [r for r in chain.get_residues() if "CA" in r]
                    if len(residues) < 4:
                        continue

                    interface_residues = []
                    for res in residues:
                        n_contacts = sum(
                            1 for atom in res.get_atoms()
                            if ns.search(atom.get_vector().get_array(), cutoff)
                        )
                        if n_contacts >= 2:
                            interface_residues.append(res)
                    if not interface_residues:
                        continue

                    residues_valid = [r for r in residues
                                       if all(a in r for a in ("N", "CA", "C", "O"))]
                    if len(residues_valid) < 4:
                        continue

                    coords = np.stack([
                        np.array([r[a].get_vector().get_array() for a in ("N", "CA", "C", "O")])
                        for r in residues_valid
                    ])   # (L, 4, 3)

                    ss_raw = pydssp.assign(coords)
                    interface_idx = {i for i, r in enumerate(residues_valid) if r in interface_residues}

                    for i, ss_val in enumerate(ss_raw):
                        if i not in interface_idx:
                            continue
                        if isinstance(ss_val, (int, np.integer)):
                            ss3 = SS3_INT_MAP.get(int(ss_val), "Coil")
                        else:
                            ss3 = SS3_CHAR_MAP.get(str(ss_val), "Coil")
                        records.append({
                            "pdb_id":       pdb_id,
                            "binder_class": row["binder_class"],
                            "mhc_class":    row["mhc_class"],
                            "ss3":          ss3,
                        })
            except Exception as e:
                errors.append((pdb_id, str(e)))

        return pd.DataFrame(records), errors


    def load_or_compute_ss(df_categories, contacts_df, complexes_dir,
                            cache_path=SS_CACHE_CSV, force_recompute=False):
        canonical_ids = set(df_categories["pdb_id"])

        if not force_recompute and os.path.exists(cache_path):
            cached = pd.read_csv(cache_path)
            if set(cached["pdb_id"].unique()) == canonical_ids:
                print(f"Using the existing SS cache: {cache_path} "
                      f"({len(cached):,} residues, {cached['pdb_id'].nunique()} structures)")
                df_ss_local = cached
            else:
                print("The SS cache does not match the canonical population "
                      "(different pdb_ids) -- recomputing.")
                df_ss_local = None
        else:
            df_ss_local = None

        if df_ss_local is None:
            print("Computing the SS distribution via pydssp (reads the structures in "
                  f"{complexes_dir} -- this may take a few minutes)...")
            df_ss_local, errors = compute_ss_records(df_categories, contacts_df, complexes_dir)
            print(f"  Residues with assigned SS   : {len(df_ss_local):,}")
            print(f"  Structures with error/skip  : {len(errors)}"
                  + (f"  -- ex: {errors[0]}" if errors else ""))

            df_ss_local.to_csv(cache_path, index=False)
            print(f"Cache saved to: {cache_path}")

        # The binder_class/mhc_class labels always come from df_categories, never from
        # the cache, which only stores the expensive pydssp result (per pdb_id).
        df_ss_local = df_ss_local.drop(columns=["binder_class", "mhc_class"], errors="ignore").merge(
            df_categories[["pdb_id", "binder_class", "mhc_class"]], on="pdb_id", how="left"
        )
        return df_ss_local


    df_ss = load_or_compute_ss(df_cat, contacts, COMPLEXES_DIR, force_recompute=FORCE_RECOMPUTE_SS)

    n_bc_covered = df_ss["binder_class"].nunique() if len(df_ss) else 0
    print(f"\nSS computed for {n_bc_covered} distinct binder_class values "
          f"(of {df_cat['binder_class'].nunique()} in the canonical population).")


# 5. Visual style (Nature-like)


def step_style():
    global SEQUENTIAL_CMAP, apply_nature_style, qualitative_palette
    # ============================================================================
    # Visual style
    # ============================================================================
    def apply_nature_style(base_font_size=BASE_FONT_SIZE):
        plt.rcParams.update({
            "figure.dpi": 120,
            "savefig.dpi": DPI_PNG,
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
            "font.size": base_font_size,
            "axes.titlesize": base_font_size + 1,
            "axes.titleweight": "bold",
            "axes.labelsize": base_font_size,
            "xtick.labelsize": base_font_size - 1,
            "ytick.labelsize": base_font_size - 1,
            "legend.fontsize": base_font_size - 1,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.linewidth": 0.8,
            "xtick.major.width": 0.8,
            "ytick.major.width": 0.8,
            "xtick.direction": "out",
            "ytick.direction": "out",
            "axes.grid": True,
            "grid.alpha": 0.25,
            "grid.linewidth": 0.5,
            "grid.color": "#b0b0b0",
            "axes.axisbelow": True,
            "savefig.bbox": "tight",
            "pdf.fonttype": 42,   # editable fonts in the PDF
            "ps.fonttype": 42,
            # Axis labels with only the binder name in bold use $\mathbf{..}$ (see
            # format_row_label): mathtext "custom" uses the sans family of the other
            # texts. cal="sans" avoids the missing "cursive" font warning.
            "mathtext.fontset": "custom",
            "mathtext.cal": "sans",
        })


    def qualitative_palette(n, pastel_lightness=0.84, pastel_saturation=0.55,
                             accent_lightness=0.45, accent_saturation=0.60,
                             hue_start=20, hue_end=380):
        """N qualitative colors evenly spaced in hue (HSL). Returns 'fill' (body,
        pastel) and 'edge' (outline/median, more saturated)."""
        hues = np.linspace(hue_start, hue_end, n, endpoint=False) % 360
        fill, edge = [], []
        for h in hues:
            r, g, b = colorsys.hls_to_rgb(h / 360, pastel_lightness, pastel_saturation)
            fill.append((r, g, b))
            r2, g2, b2 = colorsys.hls_to_rgb(h / 360, accent_lightness, accent_saturation)
            edge.append((r2, g2, b2))
        return {"fill": fill, "edge": edge}


    SEQUENTIAL_CMAP = "viridis"

    apply_nature_style()


# 6. COLOR_CLASS palette + manual legend


def step_mhc_palette():
    global COLOR_CLASS, build_manual_legend, classes_in_palette_order, get_mhc_color, get_mhc_fill_edge, median_legend_section, mhc_color_legend_section
    # ============================================================================
    # Fixed palette per MHC class
    # ============================================================================
    COLOR_CLASS = {
        "HLA Class Ia":     "#2878C8",
        "HLA Class Ib":     "#6BAEE0",
        "HLA Class Ia SC":  "#AAD0F0",
        "CD1":              "#C84820",
        "CD SC":            "#E07860",
        "OMCP":              "#F0A890",
        "EPCR":              "#158060",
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


    def get_mhc_color(mhc_class_value, _warned=set()):
        """Fixed EDGE color per MHC class (COLOR_CLASS), with a gray fallback +
        warning (once per unknown value)."""
        if mhc_class_value in COLOR_CLASS:
            return COLOR_CLASS[mhc_class_value]
        if mhc_class_value not in _warned:
            print(f"  WARNING: mhc_class '{mhc_class_value}' is not in COLOR_CLASS -- "
                  f"using gray. Add this key to COLOR_CLASS for a specific color. "
                  f""
                  f"")
            _warned.add(mhc_class_value)
        return "#999999"


    def get_mhc_fill_edge(mhc_class_value):
        """Returns (fill, edge) for an MHC class: fill = exact opaque color of
        COLOR_CLASS, edge always black."""
        return get_mhc_color(mhc_class_value), "black"


    def classes_in_palette_order(values_present, palette=COLOR_CLASS):
        """Sorts by the order of the palette dictionary; values outside it go last."""
        values_present = set(values_present)
        ordered = [c for c in palette if c in values_present]
        ordered += sorted(values_present - set(palette))
        return ordered


    def build_manual_legend(ax, sections, swatch_size=11, font_size=None, item_sep=5,
                             section_sep=6, loc="upper left", bbox_to_anchor=(1.02, 1.0)):
        """Manual legend via matplotlib.offsetbox: a single column, with each section
        title aligned with the color squares of its rows."""
        fontsize = font_size or plt.rcParams["font.size"]
        rows = []
        for title, entries in sections:
            title_box = TextArea(title, textprops=dict(fontsize=fontsize, fontweight="bold"))
            rows.append(HPacker(children=[title_box], align="left", pad=0, sep=0))

            for entry in entries:
                da = DrawingArea(swatch_size, swatch_size, 0, 0)
                if entry["kind"] == "color":
                    rect = mpatches.Rectangle((0, 0), swatch_size, swatch_size,
                                               facecolor=entry["fill"], edgecolor=entry["edge"],
                                               linewidth=1.2)
                    da.add_artist(rect)
                elif entry["kind"] == "vline":
                    da.add_artist(Line2D([swatch_size / 2] * 2, [0, swatch_size], color="black", linewidth=1.4))
                elif entry["kind"] == "hline":
                    da.add_artist(Line2D([0, swatch_size], [swatch_size / 2] * 2, color="black", linewidth=1.4))
                elif entry["kind"] == "marker":
                    line = Line2D([swatch_size / 2], [swatch_size / 2], marker=entry["marker"],
                                  markerfacecolor=entry.get("facecolor", "none"),
                                  markeredgecolor=entry.get("edgecolor", "black"),
                                  markersize=swatch_size * 0.8, linestyle="None")
                    da.add_artist(line)
                text_box = TextArea(entry["label"], textprops=dict(fontsize=fontsize))
                rows.append(HPacker(children=[da, text_box], align="center", pad=0, sep=item_sep))

        vbox = VPacker(children=rows, align="left", pad=0, sep=4)
        anchored = AnchoredOffsetbox(loc=loc, child=vbox, pad=0, frameon=False,
                                      bbox_to_anchor=bbox_to_anchor, bbox_transform=ax.transAxes,
                                      borderpad=0)
        ax.add_artist(anchored)
        return anchored


    def mhc_color_legend_section(mhc_classes, title="MHC class"):
        ordered = classes_in_palette_order(mhc_classes)
        entries = []
        for m in ordered:
            fill, edge = get_mhc_fill_edge(m)
            entries.append({"label": m, "kind": "color", "fill": fill, "edge": edge})
        return (title, entries)


    def median_legend_section(orientation="vertical", title="Statistic"):
        """Legend entry for the median line of the violins. orientation = direction of the line in the figure:
        'vertical' for horizontal violins (values on the X axis), 'horizontal' for upright violins."""
        return (title, [{"label": "Median", "kind": "vline" if orientation == "vertical" else "hline"}])


# 7. Palette of the secondary-structure bars


def step_ss_palette():
    global SS_COLOR_LIGHTNESS, SS_COLOR_SATURATION, SS_HUES, SS_PALETTE, _hsl_color, _hue, _ss, ax_prev
    global fig_prev, i, ss
    # ============================================================================
    # Palette of the secondary-structure bars: solid opaque fill, black edge
    # (Helix ~ orange/red, Sheet ~ blue, Coil ~ green).
    # ============================================================================
    SS_HUES = {"Helix": 20, "Sheet": 210, "Coil": 150}

    SS_COLOR_LIGHTNESS, SS_COLOR_SATURATION = 0.45, 0.60


    def _hsl_color(hue_deg):
        return colorsys.hls_to_rgb(hue_deg / 360, SS_COLOR_LIGHTNESS, SS_COLOR_SATURATION)


    SS_PALETTE = {"fill": {}, "edge": {}}
    for _ss, _hue in SS_HUES.items():
        SS_PALETTE["fill"][_ss] = _hsl_color(_hue)
        SS_PALETTE["edge"][_ss] = "black"

    # Quick preview of the SS palette
    fig_prev, ax_prev = plt.subplots(figsize=(3.2, 0.8))
    for i, ss in enumerate(SS_ORDER):
        ax_prev.bar(i, 1, color=SS_PALETTE["fill"][ss], edgecolor=SS_PALETTE["edge"][ss], linewidth=1.3)
    ax_prev.set_xticks(range(len(SS_ORDER)))
    ax_prev.set_xticklabels(SS_ORDER)
    ax_prev.set_yticks([])
    ax_prev.set_title("Secondary-structure palette", fontsize=8)
    plt.show()


# 8. Grouping by biological family + fixed mhc_class order + Y positions


def step_layout():
    global BINDER_CLASS_RANK, BINDER_FAMILY_ORDER, BINDER_FAMILY_RULES, BINDER_GROUP_GAP, CATEGORY_PRIORITY, MHC_CLASS_ORDER_RAW, MHC_CLASS_RANK, MHC_SUBCLASS_GAP
    global _mhc_sort_key, build_items, dominant_mhc_class, find_multi_mhc_binder_classes, get_binder_family, normalize_mhc_label
    # ============================================================================
    # Biological grouping of the binder_class values + fixed mhc_class order
    # ============================================================================
    BINDER_FAMILY_RULES = [
        ("TCR",         r"TCR"),
        ("NK receptor", r"KIR|NKG|CD94"),
        ("Antibody",    r"\bAb[HL]\b|scFv"),
        ("Viral",       r"Capsid|\bUS\d+\b|\bUL\d+\b|\bE\d\b|Echo"),
    ]
    BINDER_FAMILY_ORDER = ["TCR", "NK receptor", "Antibody", "Viral", "Malaria", "Other"]

    MHC_CLASS_ORDER_RAW = [
        "HLA Ia", "HLA Ib", "CD1", "MR1", "EPCR", "ZAG", "HFE", "FCRN",
        "MIC", "ULBP", "UL18", "OMPC", "2L", "Synthetic PfEMP1", "PfEMP1"
    ]


    def normalize_mhc_label(s):
        s = str(s).upper()
        s = s.replace("CLASS", "")
        s = re.sub(r"[^A-Z0-9]", "", s)
        if s == "OMPC":
            s = "OMCP"
        return s


    MHC_CLASS_RANK = {normalize_mhc_label(x): i for i, x in enumerate(MHC_CLASS_ORDER_RAW)}


    def _mhc_sort_key(mhc_class_value):
        key = normalize_mhc_label(mhc_class_value)
        return MHC_CLASS_RANK.get(key, len(MHC_CLASS_RANK))


    def get_binder_family(binder_class):
        s = str(binder_class)
        for family, pattern in BINDER_FAMILY_RULES:
            if re.search(pattern, s, flags=re.IGNORECASE):
                return family
        return "Other"


    # Priority within a family (lower = first).
    CATEGORY_PRIORITY = {
        "KIR2": 0,   # KIR2 first
        "KIR3": 1,   # then KIR3
    }

    # Rank by position in BINDER_CLASS_ORDER. Classes not listed there use the
    # automatic order (family + CATEGORY_PRIORITY + count).
    BINDER_CLASS_RANK = {bc: i for i, bc in enumerate(BINDER_CLASS_ORDER)}


    def find_multi_mhc_binder_classes(df, min_classes=MULTI_MHC_MIN_CLASSES):
        sub = df.dropna(subset=["binder_class", "mhc_class"])
        counts = sub.groupby("binder_class")["mhc_class"].nunique()
        return sorted(counts[counts >= min_classes].index.tolist())


    def dominant_mhc_class(df, bc, group_col="binder_class", mhc_col="mhc_class"):
        vals = df.loc[df[group_col] == bc, mhc_col].dropna()
        return vals.mode().iloc[0] if not vals.empty else None


    # Spacings (equidistant)
    BINDER_GROUP_GAP = 0.35
    MHC_SUBCLASS_GAP = 0.9


    def build_items(df_categories, min_n=MIN_N_PER_GROUP):
        """Builds the ordered list of positions (aggregate + sub-rows per mhc_class)
        shared by ALL panels of the combined figure."""
        sub = df_categories.dropna(subset=["binder_class"]).copy()
        counts_bc_all = sub["binder_class"].value_counts()
        valid_bc = counts_bc_all[counts_bc_all >= min_n].index.tolist()
        sub = sub[sub["binder_class"].isin(valid_bc)]
        if sub.empty:
            raise ValueError("Not enough data to build the groups (check MIN_N_PER_GROUP).")

        qualifying = set(find_multi_mhc_binder_classes(sub)) & set(valid_bc)

        family_of = {bc: get_binder_family(bc) for bc in valid_bc}
        family_rank = {fam: i for i, fam in enumerate(BINDER_FAMILY_ORDER)}
        counts_bc = sub.groupby("binder_class").size()

        def sort_key_within_family(bc):
            if bc in CATEGORY_PRIORITY:
                return (0, CATEGORY_PRIORITY[bc])
            return (1, -counts_bc[bc])

        def group_sort_key(bc):
            # Groups of BINDER_CLASS_ORDER come first, in the order of the list. The
            # others use the automatic order (biological family -> CATEGORY_PRIORITY
            # -> decreasing count).
            if bc in BINDER_CLASS_RANK:
                return (0, BINDER_CLASS_RANK[bc])
            return (1, family_rank.get(family_of[bc], len(BINDER_FAMILY_ORDER)), sort_key_within_family(bc))

        group_order = sorted(valid_bc, key=group_sort_key)
        group_order = group_order[::-1]   # larger positions = higher on the Y axis

        # item: {"kind": "aggregate"|"sub", "binder_class", "mhc_class", "position"};
        # the "aggregate" of a binder with a SINGLE mhc_class (no sub-rows) also has
        # "single_mhc_class", used in the label (see format_row_label).
        items = []
        pos = 0.0
        for bc in group_order:
            single_mhc = None
            if bc in qualifying:
                mhc_classes_here = sorted(
                    sub.loc[sub["binder_class"] == bc, "mhc_class"].dropna().unique(),
                    key=_mhc_sort_key,
                )
                for mhc_cls in mhc_classes_here:
                    items.append({"kind": "sub", "binder_class": bc, "mhc_class": mhc_cls, "position": pos})
                    pos += MHC_SUBCLASS_GAP
            else:
                mhc_here = sub.loc[sub["binder_class"] == bc, "mhc_class"].dropna().unique()
                if len(mhc_here) == 1:
                    single_mhc = mhc_here[0]
            items.append({"kind": "aggregate", "binder_class": bc, "mhc_class": None,
                          "single_mhc_class": single_mhc, "position": pos})
            pos += MHC_SUBCLASS_GAP
            pos += BINDER_GROUP_GAP

        return items, sub


# 9. Drawing functions (full/half violin, thick/thin bar)


def step_drawing():
    global BAR_HEIGHT_AGGREGATE, BAR_HEIGHT_SUB, ENHANCED_STYLE, SUBVIOLIN_HALF, VIOLIN_EDGE_LINEWIDTH, VIOLIN_SUB_EDGE_LINEWIDTH, _apply_bold_labels, _mathbf_escape
    global bold_name_mathtext, draw_ss_bar, draw_violin, draw_violin_enhanced, draw_violin_flexible, format_row_label, ss_fraction_for
    # ============================================================================
    # Violins: fill in the exact opaque color of the class; edge and median line
    # ALWAYS thin and black (the input edge_color is ignored on purpose). Full body for
    # the aggregate, half violin (upper half) for the mhc_class subgroups.
    # ============================================================================
    ENHANCED_STYLE = False
    SUBVIOLIN_HALF = True

    VIOLIN_EDGE_LINEWIDTH = 0.5           # body edge (aggregate)
    VIOLIN_SUB_EDGE_LINEWIDTH = 0.6       # body edge (half violin / subgroup)


    def draw_violin(ax, values, position, face_color, edge_color=None):
        """One full violin in plain matplotlib. Edge always black."""
        values = np.asarray(values, dtype=float)
        values = values[~np.isnan(values)]
        if len(values) == 0:
            return False
        try:
            parts = ax.violinplot(values, positions=[position], vert=False,
                                   widths=0.8, showmedians=True, showextrema=False)
        except Exception as e:
            print(f"  WARNING: could not draw the violin at position {position} ({len(values)} points): {e}")
            return False

        for body in parts["bodies"]:
            body.set_facecolor(face_color)
            body.set_edgecolor("black")
            body.set_linewidth(VIOLIN_EDGE_LINEWIDTH)
            body.set_alpha(1.0)
        # only the median (black line)
        parts["cmedians"].set_color("black")
        parts["cmedians"].set_linewidth(1.0)
        return True


    def draw_violin_enhanced(ax, values, position, face_color, edge_color=None, side="full"):
        """Half violin (side='upper'/'lower') for the subgroups. Edge always black."""
        values = np.asarray(values, dtype=float)
        values = values[~np.isnan(values)]
        if len(values) == 0:
            return False
        try:
            parts = ax.violinplot(values, positions=[position], vert=False,
                                   widths=0.85, showmedians=False, showextrema=False)
        except Exception as e:
            print(f"  WARNING: could not draw the violin at position {position} ({len(values)} points): {e}")
            return False

        for body in parts["bodies"]:
            if side in ("upper", "lower"):
                verts = body.get_paths()[0].vertices
                if side == "upper":
                    verts[:, 1] = np.maximum(verts[:, 1], position)
                else:
                    verts[:, 1] = np.minimum(verts[:, 1], position)
            body.set_facecolor(face_color)
            body.set_edgecolor("black")
            body.set_linewidth(VIOLIN_SUB_EDGE_LINEWIDTH)
            body.set_alpha(1.0)
        # only the median (black line, on the drawn side)
        half = 0.85 / 2
        y_lo, y_hi = (position, position + half) if side == "upper" else \
                     (position - half, position) if side == "lower" else \
                     (position - half, position + half)
        ax.plot([np.median(values)] * 2, [y_lo, y_hi], color="black", linewidth=1.0, zorder=4)
        return True


    def draw_violin_flexible(ax, values, position, face_color, edge_color, side="full"):
        if not ENHANCED_STYLE and side == "full":
            return draw_violin(ax, values, position, face_color, edge_color)
        return draw_violin_enhanced(ax, values, position, face_color, edge_color, side=side)


    # ============================================================================
    # SS bars: stacked composition bars, THICK for the aggregate (0.8) and THIN for the
    # mhc_class subgroups (0.4), the same 2:1 ratio of the full and half violins.
    # ============================================================================
    BAR_HEIGHT_AGGREGATE = 0.8
    BAR_HEIGHT_SUB        = 0.4


    def ss_fraction_for(df_ss_local, binder_class, mhc_class=None):
        if mhc_class is None:
            mask = df_ss_local["binder_class"] == binder_class
        else:
            mask = (df_ss_local["binder_class"] == binder_class) & (df_ss_local["mhc_class"] == mhc_class)
        counts = df_ss_local.loc[mask, "ss3"].value_counts()
        total = counts.sum()
        if total == 0:
            return {ss: np.nan for ss in SS_ORDER}
        return {ss: counts.get(ss, 0) / total for ss in SS_ORDER}


    def draw_ss_bar(ax, frac_row, position, height, palette, show_text, text_min_frac=0.09):
        left = 0.0
        for ss in SS_ORDER:
            v = frac_row.get(ss, np.nan)
            if not np.isfinite(v) or v <= 0:
                continue
            ax.barh(position, v, left=left, height=height,
                    color=palette["fill"][ss], edgecolor="black", linewidth=0.4)
            if show_text and v >= text_min_frac:
                ax.text(left + v / 2, position, f"{v:.0%}", ha="center", va="center",
                         fontsize=6.5, fontweight="bold", color="white")
            left += v
        return left > 0   # True if something was drawn


    def _mathbf_escape(s):
        """Escapes `s` for use inside $\\mathbf{...}$ (spaces and mathtext special
        characters)."""
        out = []
        for ch in s:
            if ch == " ":
                out.append("\\ ")
            elif ch in "_{}$%#&":
                out.append("\\" + ch)
            else:
                out.append(ch)
        return "".join(out)


    def bold_name_mathtext(name):
        """Mathtext that renders `name` in bold within a label of normal weight. The
        hyphen stays outside math mode (inside $..$ it would become a minus sign)."""
        return "-".join(
            f"$\\mathbf{{{_mathbf_escape(p)}}}$" if p else ""
            for p in str(name).split("-")
        )


    def format_row_label(it, n_agg, n_sub):
        """Label of one row of the category axis.
          - sub-row (mhc_class): "    <mhc>  (n=..)", normal weight;
          - aggregate of a binder with >=2 mhc_class values: "<binder>  (n=..)",
            all bold (via _apply_bold_labels);
          - aggregate of a binder with a SINGLE mhc_class: "<binder>-<MHC>  (n=..)",
            with only the binder name in bold (mathtext)."""
        bc = it["binder_class"]
        if it["kind"] == "sub":
            return f"    {it['mhc_class']}  (n={n_sub[(bc, it['mhc_class'])]})"
        single_mhc = it.get("single_mhc_class")
        if single_mhc:
            return f"{bold_name_mathtext(bc)}-{single_mhc}  (n={n_agg[bc]})"
        return f"{bc}  (n={n_agg[bc]})"


    def _apply_bold_labels(ax, items, bold_kinds):
        """Bolds only the aggregate rows of the Y axis. Aggregates with a single
        mhc_class already have the binder name in bold (mathtext, see
        format_row_label) and are skipped."""
        tick_labels = ax.get_yticklabels()
        for text_obj, item in zip(tick_labels, items):
            if item["kind"] in bold_kinds and not item.get("single_mhc_class"):
                text_obj.set_fontweight("bold")


# 10. Combined figure (4 panels): creation and saving as PDF + PNG


def step_horizontal_figures():
    global FIGURE_VERSIONS, HBOND_NORM_SCALE, METRICS_NORM, METRICS_RAW, METRIC_LABELS, fig, items, metrics
    global out_name, p, plot_combined_figure, save_figure, saved_paths, sub_cat
    # ============================================================================
    # Combined figure: panel 1 = SS distribution (stacked bars, thick=aggregate /
    # thin=mhc_class subgroup); panels 2-4 = violins of interface area, shape
    # complementarity and satisfied H-bonds (full=aggregate / half=subgroup), with the
    # SAME Y axis.
    #
    # Two versions of panel 4 (H-bonds): raw count (interface_hbonds) and normalized by
    # the interface area (interface_hbonds / dSASA_total), since raw H-bonds tend to
    # scale with the interface size.
    # ============================================================================
    HBOND_NORM_SCALE = 1000   # "H-bonds per 100 A^2"

    df_combined["interface_hbonds_per_area"] = np.where(
        df_combined["dSASA_total"] > 0,
        df_combined["interface_hbonds"] / df_combined["dSASA_total"] * HBOND_NORM_SCALE,
        np.nan,
    )

    METRIC_LABELS = {
        "dSASA_total":               "Interface area\n(ΔSASA, Å²)",
        "sc_value":                  "Shape\nComplementarity",
        "interface_hbonds":          "Satisfied\nH-bonds (n)",
        "interface_hbonds_per_area": f"Satisfied H-bonds\n(per {HBOND_NORM_SCALE} Å²)",
    }
    METRICS_RAW  = ["dSASA_total", "sc_value", "interface_hbonds"]
    METRICS_NORM = ["dSASA_total", "sc_value", "interface_hbonds_per_area"]


    def plot_combined_figure(items, sub_cat, df_ss_local, df_metrics_combined,
                              metrics=METRICS_RAW, metric_labels=METRIC_LABELS,
                              ss_palette=SS_PALETTE, bar_panel_width=3.6,
                              metric_panel_width=2.6, panel_height_per_item=0.30):
        all_positions = [it["position"] for it in items]
        fig_h = max(4.5, panel_height_per_item * len(items) + 1.2)
        n_metric_panels = len(metrics)

        fig, axes = plt.subplots(
            1, 1 + n_metric_panels,
            figsize=(bar_panel_width + metric_panel_width * n_metric_panels, fig_h),
            sharey=True,
            gridspec_kw={"width_ratios": [bar_panel_width] + [metric_panel_width] * n_metric_panels},
        )
        ax_bar = axes[0]
        metric_axes = axes[1:]

        # -------- Panel 1: secondary-structure distribution (bars) -------------
        n_no_data = 0
        for it in items:
            height = BAR_HEIGHT_AGGREGATE if it["kind"] == "aggregate" else BAR_HEIGHT_SUB
            mhc_for_frac = None if it["kind"] == "aggregate" else it["mhc_class"]
            frac = ss_fraction_for(df_ss_local, it["binder_class"], mhc_for_frac)
            drew = draw_ss_bar(ax_bar, frac, it["position"], height, ss_palette,
                                show_text=(it["kind"] == "aggregate"))
            if not drew:
                n_no_data += 1
        if n_no_data:
            print(f"WARNING: {n_no_data} row(s) without mapped SS residues (empty bar at these positions).")

        ax_bar.set_xlim(0, 1.02)
        ax_bar.xaxis.set_major_formatter(mticker.PercentFormatter(xmax=1, decimals=0))
        ax_bar.set_xlabel("Residue fraction")
        ax_bar.set_ylabel("")

        # SS legend = illustrative bar (same colors/edge as the data bars) in the
        # EMPTY margin above the first row, hence the extra space at the top of the
        # ylim. With sharey=True this space also appears in the 3 violin panels.
        legend_y = max(all_positions) + 1.15
        legend_height = 0.62
        seg_width = 1.0 / len(SS_ORDER)
        left = 0.0
        for ss in SS_ORDER:
            ax_bar.barh(legend_y, seg_width, left=left, height=legend_height,
                        color=ss_palette["fill"][ss], edgecolor="black", linewidth=0.6)
            ax_bar.text(left + seg_width / 2, legend_y, ss, ha="center", va="center",
                        fontsize=6.5, fontweight="bold", color="white")
            left += seg_width
        ax_bar.text(0.0, legend_y + legend_height / 2 + 0.30, "Secondary structure",
                    ha="left", va="bottom", fontsize=7, fontweight="bold")

        # -------- Panels 2-4: metric violins ------------------------------------
        for ax, metric in zip(metric_axes, metrics):
            for item in items:
                bc = item["binder_class"]
                if item["kind"] == "aggregate":
                    vals = df_metrics_combined.loc[df_metrics_combined["binder_class"] == bc, metric].dropna().values
                    mhc_cls = dominant_mhc_class(df_metrics_combined, bc)
                    fill, edge = get_mhc_fill_edge(mhc_cls) if mhc_cls else ("#dddddd", "#999999")
                    side = "full"
                else:
                    mhc_cls = item["mhc_class"]
                    vals = df_metrics_combined.loc[
                        (df_metrics_combined["binder_class"] == bc) & (df_metrics_combined["mhc_class"] == mhc_cls),
                        metric,
                    ].dropna().values
                    fill, edge = get_mhc_fill_edge(mhc_cls)
                    side = "upper" if SUBVIOLIN_HALF else "full"
                draw_violin_flexible(ax, vals, item["position"], fill, edge, side=side)
            ax.set_ylabel("")
            ax.set_xlabel(metric_labels.get(metric, metric))

        # -------- Shared Y axis (labels + n) ------------------------------------
        # Extra space at the top (SS_LEGEND_TOP_MARGIN) reserved for the SS legend.
        SS_LEGEND_TOP_MARGIN = 3.2
        ax_bar.set_ylim(min(all_positions) - 0.6, max(all_positions) + SS_LEGEND_TOP_MARGIN)
        ax_bar.set_yticks(all_positions)

        n_agg = sub_cat.groupby("binder_class").size()
        n_sub = sub_cat.groupby(["binder_class", "mhc_class"]).size()
        labels = [format_row_label(it, n_agg, n_sub) for it in items]
        ax_bar.set_yticklabels(labels)
        _apply_bold_labels(ax_bar, items, bold_kinds={"aggregate"})

        # -------- MHC class legend (same palette as the violins) ----------------
        used_mhc_classes = (
            {dominant_mhc_class(df_metrics_combined, bc) for bc in sub_cat["binder_class"].unique()
             if dominant_mhc_class(df_metrics_combined, bc)} |
            {it["mhc_class"] for it in items if it["kind"] == "sub"}
        )
        build_manual_legend(metric_axes[-1], [mhc_color_legend_section(used_mhc_classes),
                                              median_legend_section(orientation="vertical")])

        fig.suptitle("Secondary structure & interface quality by binder_class / mhc_class", y=1.02)
        fig.tight_layout()
        return fig


    def save_figure(fig, name, out_dir=OUT_DIR):
        saved = []
        if SAVE_PDF:
            p = os.path.join(out_dir, f"{name}.pdf")
            fig.savefig(p)
            saved.append(p)
        if SAVE_PNG:
            p = os.path.join(out_dir, f"{name}.png")
            fig.savefig(p, dpi=DPI_PNG)
            saved.append(p)
        return saved


    # ---- figure creation (raw H-bonds + normalized) ----------------------------
    items, sub_cat = build_items(df_cat, min_n=MIN_N_PER_GROUP)
    print(f"{len(items)} rows on the Y axis "
          f"({sum(1 for it in items if it['kind'] == 'aggregate')} groups, "
          f"{sum(1 for it in items if it['kind'] == 'sub')} mhc_class subgroups)")

    FIGURE_VERSIONS = [
        (METRICS_RAW,  f"fig_ss_and_interface_metrics_by_binder_mhc_class_{INTERFACE_TYPE_MAIN}"),
        (METRICS_NORM, f"fig_ss_and_interface_metrics_by_binder_mhc_class_{INTERFACE_TYPE_MAIN}_hbonds_per_area"),
    ]

    for metrics, out_name in FIGURE_VERSIONS:
        print(f"\nCreating figure: {out_name}  (panels: {metrics})")
        fig = plot_combined_figure(items, sub_cat, df_ss, df_combined, metrics=metrics)
        saved_paths = save_figure(fig, out_name)
        plt.close(fig)
        print("Saved files:")
        for p in saved_paths:
            print(f"  {p}")


# 11. Vertical combined figure
#
# Transposed version of the figure of section 10: binder_class/mhc_class go to the
# X axis (vertical labels, shared by the 4 panels) and each panel (stacked SS bars +
# 3 violins) becomes a row. Same two versions (raw and area-normalized H-bonds).
#
# - The 4 panels share the X axis (sharex=True); only the bottom one shows the
#   category labels (rotated 90°).
# - The figure width grows with the number of items, so that the distance between
#   columns in inches is constant.
# - Both legends (secondary structure and MHC class) are anchored outside the data
#   area (bbox_to_anchor in axis coordinates).


def step_vertical_drawing():
    global _apply_bold_labels_x, draw_ss_bar_v, draw_violin_enhanced_v, draw_violin_flexible_v, draw_violin_v, plot_combined_figure_vertical, ss_color_legend_section
    # ============================================================================
    # Vertical drawing functions (vert=True / stacked vertical bars): transposed
    # versions of those of section 9. "position" is the X position (category) and the
    # values/fractions go on the Y axis; half violins are cut along X ("right"/"left").
    # ============================================================================
    def draw_violin_v(ax, values, position, face_color, edge_color=None):
        """One full vertical violin. Edge always black."""
        values = np.asarray(values, dtype=float)
        values = values[~np.isnan(values)]
        if len(values) == 0:
            return False
        try:
            parts = ax.violinplot(values, positions=[position], vert=True,
                                   widths=0.8, showmedians=True, showextrema=False)
        except Exception as e:
            print(f"  WARNING: could not draw the violin at position {position} ({len(values)} points): {e}")
            return False

        for body in parts["bodies"]:
            body.set_facecolor(face_color)
            body.set_edgecolor("black")
            body.set_linewidth(VIOLIN_EDGE_LINEWIDTH)
            body.set_alpha(1.0)
        # only the median (black line)
        parts["cmedians"].set_color("black")
        parts["cmedians"].set_linewidth(1.0)
        return True


    def draw_violin_enhanced_v(ax, values, position, face_color, edge_color=None, side="full"):
        """Vertical half violin (side='right'/'left') for the subgroups."""
        values = np.asarray(values, dtype=float)
        values = values[~np.isnan(values)]
        if len(values) == 0:
            return False
        try:
            parts = ax.violinplot(values, positions=[position], vert=True,
                                   widths=0.85, showmedians=False, showextrema=False)
        except Exception as e:
            print(f"  WARNING: could not draw the violin at position {position} ({len(values)} points): {e}")
            return False

        for body in parts["bodies"]:
            if side in ("right", "left"):
                verts = body.get_paths()[0].vertices
                if side == "right":
                    verts[:, 0] = np.maximum(verts[:, 0], position)
                else:
                    verts[:, 0] = np.minimum(verts[:, 0], position)
            body.set_facecolor(face_color)
            body.set_edgecolor("black")
            body.set_linewidth(VIOLIN_SUB_EDGE_LINEWIDTH)
            body.set_alpha(1.0)
        # only the median (black line, on the drawn side)
        half = 0.85 / 2
        x_lo, x_hi = (position, position + half) if side == "right" else \
                     (position - half, position) if side == "left" else \
                     (position - half, position + half)
        ax.plot([x_lo, x_hi], [np.median(values)] * 2, color="black", linewidth=1.0, zorder=4)
        return True


    def draw_violin_flexible_v(ax, values, position, face_color, edge_color, side="full"):
        if not ENHANCED_STYLE and side == "full":
            return draw_violin_v(ax, values, position, face_color, edge_color)
        return draw_violin_enhanced_v(ax, values, position, face_color, edge_color, side=side)


    def draw_ss_bar_v(ax, frac_row, position, width, palette, show_text, text_min_frac=0.09):
        """VERTICAL stacked bar (SS composition), transposed version of draw_ss_bar:
        "position" on the X axis, fractions stacked upwards on the Y axis."""
        bottom = 0.0
        for ss in SS_ORDER:
            v = frac_row.get(ss, np.nan)
            if not np.isfinite(v) or v <= 0:
                continue
            ax.bar(position, v, bottom=bottom, width=width,
                   color=palette["fill"][ss], edgecolor="black", linewidth=0.4)
            if show_text and v >= text_min_frac:
                ax.text(position, bottom + v / 2, f"{v:.0%}", ha="center", va="center",
                        fontsize=6.5, fontweight="bold", color="white", rotation=90)
            bottom += v
        return bottom > 0


    def ss_color_legend_section(ss_order=SS_ORDER, palette=SS_PALETTE, title="Secondary structure"):
        """Legend section (same format as mhc_color_legend_section) for the
        secondary-structure colors, anchored outside the data area
        (build_manual_legend)."""
        entries = [{"label": ss, "kind": "color", "fill": palette["fill"][ss], "edge": "black"}
                   for ss in ss_order]
        return (title, entries)


    def _apply_bold_labels_x(ax, items, bold_kinds):
        """Transposed version of _apply_bold_labels: the category labels are on the X
        axis (get_xticklabels)."""
        tick_labels = ax.get_xticklabels()
        for text_obj, item in zip(tick_labels, items):
            if item["kind"] in bold_kinds and not item.get("single_mhc_class"):
                text_obj.set_fontweight("bold")


    # ============================================================================
    # Vertical combined figure: the 4 panels of section 10 (SS + area + SC + H-bonds)
    # with binder_class/mhc_class on the X axis (shared, labeled only in the bottom
    # panel). The figure WIDTH grows with the number of items (panel_width_per_item).
    # ============================================================================
    def plot_combined_figure_vertical(items, sub_cat, df_ss_local, df_metrics_combined,
                                       metrics=METRICS_RAW, metric_labels=METRIC_LABELS,
                                       ss_palette=SS_PALETTE, panel_width_per_item=0.32,
                                       bar_panel_height=2.4, metric_panel_height=1.9,
                                       margin_height=3.0):
        all_positions = [it["position"] for it in items]
        fig_w = max(9.0, panel_width_per_item * len(items) + 2.5)
        n_metric_panels = len(metrics)
        panels_h = bar_panel_height + metric_panel_height * n_metric_panels

        # VERTICAL order, top to bottom: SS, then metrics[0] (area), metrics[1] (SC),
        # metrics[2] (H-bonds). The category labels (shared X axis) go on the bottom
        # panel.
        #
        # `margin_height` reserves EXTRA inches for the title (top) and the rotated
        # category labels (bottom); without it, fig.tight_layout() cannot fit the
        # decorations of the 4 stacked axes and falls back to the default margins. For
        # the same reason, the hspace between panels is set later via subplots_adjust
        # and not in gridspec_kw.
        fig, axes = plt.subplots(
            1 + n_metric_panels, 1,
            figsize=(fig_w, panels_h + margin_height),
            sharex=True,
            gridspec_kw={"height_ratios": [bar_panel_height] + [metric_panel_height] * n_metric_panels},
        )
        ax_bar = axes[0]                               # top: SS panel
        metric_axes = axes[1:]                         # metric panels, below the SS, in the order of `metrics`
        ax_labels = axes[-1]                            # bottom of the stack: last metric panel
        metrics_top_to_bottom = list(metrics)

        # -------- Metric violin panels (below the SS panel, in the order -------
        # -------- of `metrics`) ------------------------------------------------
        for ax, metric in zip(metric_axes, metrics_top_to_bottom):
            for item in items:
                bc = item["binder_class"]
                if item["kind"] == "aggregate":
                    vals = df_metrics_combined.loc[df_metrics_combined["binder_class"] == bc, metric].dropna().values
                    mhc_cls = dominant_mhc_class(df_metrics_combined, bc)
                    fill, edge = get_mhc_fill_edge(mhc_cls) if mhc_cls else ("#dddddd", "#999999")
                    side = "full"
                else:
                    mhc_cls = item["mhc_class"]
                    vals = df_metrics_combined.loc[
                        (df_metrics_combined["binder_class"] == bc) & (df_metrics_combined["mhc_class"] == mhc_cls),
                        metric,
                    ].dropna().values
                    fill, edge = get_mhc_fill_edge(mhc_cls)
                    side = "right" if SUBVIOLIN_HALF else "full"
                draw_violin_flexible_v(ax, vals, item["position"], fill, edge, side=side)
            ax.set_xlabel("")
            ax.set_ylabel(metric_labels.get(metric, metric))

        # -------- SS panel (top) -----------------------------------------------
        n_no_data = 0
        for it in items:
            width = BAR_HEIGHT_AGGREGATE if it["kind"] == "aggregate" else BAR_HEIGHT_SUB
            mhc_for_frac = None if it["kind"] == "aggregate" else it["mhc_class"]
            frac = ss_fraction_for(df_ss_local, it["binder_class"], mhc_for_frac)
            drew = draw_ss_bar_v(ax_bar, frac, it["position"], width, ss_palette,
                                  show_text=(it["kind"] == "aggregate"))
            if not drew:
                n_no_data += 1
        if n_no_data:
            print(f"WARNING: {n_no_data} row(s) without mapped SS residues (empty bar at these positions).")

        ax_bar.set_ylim(0, 1.02)
        ax_bar.yaxis.set_major_formatter(mticker.PercentFormatter(xmax=1, decimals=0))
        ax_bar.set_ylabel("Residue fraction")
        build_manual_legend(ax_bar, [ss_color_legend_section()])

        # -------- Shared X axis (labels + n), only on the bottom panel ---------
        for ax in axes[:-1]:
            ax.tick_params(labelbottom=False)

        ax_labels.set_xlim(min(all_positions) - 0.6, max(all_positions) + 0.6)
        ax_labels.set_xticks(all_positions)

        n_agg = sub_cat.groupby("binder_class").size()
        n_sub = sub_cat.groupby(["binder_class", "mhc_class"]).size()
        labels = [format_row_label(it, n_agg, n_sub) for it in items]
        ax_labels.set_xticklabels(labels, rotation=90, ha="center", va="top")
        _apply_bold_labels_x(ax_labels, items, bold_kinds={"aggregate"})

        # -------- MHC class legend (same palette as the violins), on the first --
        # -------- metric panel (right below the SS) ----------------------------
        used_mhc_classes = (
            {dominant_mhc_class(df_metrics_combined, bc) for bc in sub_cat["binder_class"].unique()
             if dominant_mhc_class(df_metrics_combined, bc)} |
            {it["mhc_class"] for it in items if it["kind"] == "sub"}
        )
        build_manual_legend(metric_axes[0], [mhc_color_legend_section(used_mhc_classes),
                                             median_legend_section(orientation="horizontal")])

        # The title stays INSIDE the normal figure area (y=0.995): with y > 1.0 and
        # several stacked panels, tight_layout() falls back to the default margins.
        fig.suptitle("Secondary structure & interface quality by binder_class / mhc_class (vertical)", y=0.995)
        fig.tight_layout()
        # tight_layout() recomputes the hspace to fit the Y labels of each panel;
        # the small value is applied again so that the panels stay close together.
        fig.subplots_adjust(hspace=0.08)
        return fig


def step_vertical_figures():
    global FIGURE_VERSIONS_VERTICAL, _max_pos_vertical, fig, items_vertical, metrics, out_name, p, saved_paths
    # ---- creation of the 2 vertical figures (raw H-bonds + normalized) ---------
    FIGURE_VERSIONS_VERTICAL = [
        (METRICS_RAW,  f"fig_ss_and_interface_metrics_by_binder_mhc_class_{INTERFACE_TYPE_MAIN}_vertical"),
        (METRICS_NORM, f"fig_ss_and_interface_metrics_by_binder_mhc_class_{INTERFACE_TYPE_MAIN}_vertical_hbonds_per_area"),
    ]

    # `items` comes from build_items() in the order of the Y axis of the horizontal
    # figure (larger position = higher). On the X axis that order would be reversed,
    # so the positions are mirrored for this figure only.
    _max_pos_vertical = max(it["position"] for it in items)
    items_vertical = [{**it, "position": _max_pos_vertical - it["position"]} for it in items]

    for metrics, out_name in FIGURE_VERSIONS_VERTICAL:
        print(f"\nCreating figure: {out_name}  (panels: {metrics})")
        fig = plot_combined_figure_vertical(items_vertical, sub_cat, df_ss, df_combined, metrics=metrics)
        saved_paths = save_figure(fig, out_name)
        plt.close(fig)
        print("Saved files:")
        for p in saved_paths:
            print(f"  {p}")


STEPS = [step_binder_order, step_config, step_population, step_metrics, step_ss_distribution, step_style, step_mhc_palette, step_ss_palette, step_layout, step_drawing, step_horizontal_figures, step_vertical_drawing, step_vertical_figures]


def add_arguments(p):
    p.add_argument("--recompute-ss", action="store_true", help="ignore the SS cache (pydssp)")


def main(args):
    global FORCE_RECOMPUTE_SS
    FORCE_RECOMPUTE_SS = bool(getattr(args, "recompute_ss", False))
    OUT.mkdir(parents=True, exist_ok=True)
    paths.CACHE.mkdir(parents=True, exist_ok=True)
    for step in STEPS:
        step()
