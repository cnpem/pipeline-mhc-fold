#!/usr/bin/env python3
"""
Generic violin plotter for a user-provided column, with built-in merge
against the annotation file (which carries 'mapped_class', 'binder', etc.).

The helix-pipeline CSV (e.g. get_mhc_helices_v11.py output) does NOT contain
'mapped_class' by itself. This script merges it on the fly against the
annotation CSV, using the same PDB/AFDB key-normalization rules used
throughout the project:
    - PDB entries: strip known suffixes, uppercase, take first 4 characters.
    - AFDB entries: extract UniProt accession from 'AF_P01889_...' or
      'AF-P01889-...' style filenames.

Usage:
    python violin.py --input helix_output.csv --annotation annotation.csv \\
                      --column helix_com_dist \\
                      --title "Helix COM Distance" \\
                      --output_dir ./my_plots

If --annotation is omitted, the script assumes --input already has a
'mapped_class' column (old behaviour) and skips the merge step.
"""

import argparse
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors

# ==============================================================
# Annotation-merge logic
# ==============================================================
KNOWN_SUFFIXES = [
    "_mhc_groove_aligned",
    "_mhc_all_aligned",
    "_mhc_groove",
    "_mhc_all",
]

AFDB_PATTERNS = [
    re.compile(r"AF[_-]([A-Z0-9]+)[_-]"),  # matches AF_P01889_ or AF-P01889-
]


def strip_extension_and_suffix(name: str) -> str:
    """Remove file extension (.pdb, .cif, etc.) and known pipeline suffixes."""
    stem = Path(name).stem
    for suf in KNOWN_SUFFIXES:
        if stem.endswith(suf):
            stem = stem[: -len(suf)]
            break
    return stem


def extract_key(name: str):
    """
    Given a filename/identifier from the helix-pipeline output, return a
    (key_type, key) tuple where key_type is 'pdb' or 'afdb'.
    """
    for pattern in AFDB_PATTERNS:
        m = pattern.search(name)
        if m:
            return "afdb", m.group(1).upper()
    stem = strip_extension_and_suffix(name)
    return "pdb", stem.upper()[:4]


def build_helix_keys(df: pd.DataFrame, helix_col: str) -> pd.DataFrame:
    keys = df[helix_col].astype(str).apply(extract_key)
    df["_key_type"] = keys.apply(lambda t: t[0])
    df["_merge_key"] = keys.apply(lambda t: t[1])
    return df


def build_annotation_keys(df: pd.DataFrame, anno_pdb_col: str, anno_uniprot_col: str) -> pd.DataFrame:
    """
    Annotation rows are treated as 'pdb' type if anno_pdb_col is non-empty,
    otherwise as 'afdb' type keyed on the UniProt accession.
    """
    key_type, merge_key = [], []
    for _, row in df.iterrows():
        pdb_val = str(row.get(anno_pdb_col, "")).strip()
        if pdb_val and pdb_val.lower() != "nan":
            key_type.append("pdb")
            merge_key.append(pdb_val.upper()[:4])
        else:
            uni_val = str(row.get(anno_uniprot_col, "")).strip()
            key_type.append("afdb")
            merge_key.append(uni_val.upper())
    df["_key_type"] = key_type
    df["_merge_key"] = merge_key
    return df


STEP9_PATTERN = re.compile(r"step_?9.*\.csv$", re.IGNORECASE)


def find_step9_annotation(input_path: str):
    """Look for a 'step9_annotations.csv'-like file next to --input."""
    candidates = sorted(p for p in Path(input_path).parent.glob("*.csv") if STEP9_PATTERN.match(p.name))
    return str(candidates[0]) if candidates else None


def merge_with_annotation(
    df_helix: pd.DataFrame,
    annotation_path: str,
    helix_col: str,
    anno_pdb_col: str,
    anno_uniprot_col: str,
    anno_cols: list[str] | None,
    how: str,
) -> pd.DataFrame:
    df_anno = pd.read_csv(annotation_path)

    if anno_pdb_col not in df_anno.columns:
        print(f"Error: column '{anno_pdb_col}' not found in annotation CSV.", file=sys.stderr)
        sys.exit(1)

    df_helix = build_helix_keys(df_helix, helix_col)
    df_anno = build_annotation_keys(df_anno, anno_pdb_col, anno_uniprot_col)

    # Guard against duplicated keys in the annotation file
    dup_keys = df_anno[df_anno.duplicated(subset=["_key_type", "_merge_key"], keep=False)]
    if not dup_keys.empty:
        print(
            f"Warning: {dup_keys['_merge_key'].nunique()} duplicated key(s) found in "
            f"annotation file. First occurrence will be used for each.",
            file=sys.stderr,
        )
        print(dup_keys[["_key_type", "_merge_key", anno_pdb_col]].to_string(index=False), file=sys.stderr)
        df_anno = df_anno.drop_duplicates(subset=["_key_type", "_merge_key"], keep="first")

    if anno_cols:
        cols_to_bring = anno_cols
        missing = [c for c in cols_to_bring if c not in df_anno.columns]
        if missing:
            print(f"Error: requested annotation column(s) not found: {missing}", file=sys.stderr)
            sys.exit(1)
    else:
        already_present = set(df_helix.columns)
        cols_to_bring = [
            c for c in df_anno.columns
            if c not in already_present and c not in ("_key_type", "_merge_key")
        ]

    merge_cols = ["_key_type", "_merge_key"] + cols_to_bring
    merged = df_helix.merge(
        df_anno[merge_cols],
        on=["_key_type", "_merge_key"],
        how=how,
        validate="m:1",
    )
    if cols_to_bring:
        probe_col = cols_to_bring[0]
        if probe_col not in merged.columns:
            probe_col = f"{probe_col}_y"
        unmatched = merged[merged[probe_col].isna()]
        if not unmatched.empty:
            print(
                f"Warning: {len(unmatched)} row(s) from '{helix_col}' had no annotation match:",
                file=sys.stderr,
            )
            print(unmatched[[helix_col, "_key_type", "_merge_key"]].to_string(index=False), file=sys.stderr)

    return merged.drop(columns=["_key_type", "_merge_key"])


# ==============================================================
# Plot styling (unchanged from original script)
# ==============================================================
BASE_FONT_SIZE = 14  # NEW: increased from 9 -> 12 -> 14 (user decision, 2026-09-09)


def apply_nature_style(base_font_size=BASE_FONT_SIZE):
    plt.rcParams.update({
        "figure.dpi": 120,
        "savefig.dpi": 300,
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"],  # NEW: Liberation Sans added (was missing, caused a different font from the other violin plots -- Arial/Helvetica not installed on this system, user decision, 2026-09-09)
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
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
    })


SUPTITLE_FONTSIZE = BASE_FONT_SIZE + 4
AXIS_LABEL_FONTSIZE = BASE_FONT_SIZE + 1

ORDERED_CLASSES = [
    "2L", "OMCP", "UL18",
    "ULBP", "MIC",
    "FcRn", "HFE", "ZAG", "EPCR",
    "CD chimera", "CD SC", "CD1",
    "MR1", "MR1 SC",
    "HLA Class Ib", "HLA Class Ia SC", "HLA Class Ia"
]

CLASS_COLORS = {
    "HLA Class Ia":     "#2878C8",
    "HLA Class Ib":     "#6BAEE0",
    "HLA Class Ia SC":  "#AAD0F0",
    "CD1":              "#C84820",
    "CD SC":            "#E07860",
    "CD chimera":       "#F0A890",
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

# NEW: canonical order by individual gene (same list as
# plot_scatter_universal.py::GENE_ORDER / mhc_groove_cavity_characterization.py
# ::GENE_ORDER_CANONICAL), plus HLA-H (did not appear in any previous
# project dataset -- only appeared in the AFDB reviewed one). "unknown" is always
# last. ORDERED_GENES below reverses this list (same logic as
# ORDERED_CLASSES/CLASS_COLORS above: position 0 = top of the canonical list goes
# to the BOTTOM of the chart, last item of the list appears at the TOP).
GENE_ORDER_CANONICAL = [
    "HLA-A", "HLA-A_SC",
    "HLA-B", "HLA-B_SC",
    "HLA-C", "HLA-E", "HLA-F", "HLA-G", "HLA-H",
    "MR1", "MR1_SC",
    "CD1a",
    "CD1b",
    "CD1c", "CD1c_SC", "CD1c_chimera",
    "CD1d", "CD1d_chimera",
    "CD1e", "CD1e_SC",
    "EPCR",
    "ZAG",
    "HFE",
    "FcRn",
    "MICA", "MICB",
    "ULBP",
    "UL18",
    "OMCP",
    "2L",
]
ORDERED_GENES = list(reversed(GENE_ORDER_CANONICAL))

COLOR_GENE_UNKNOWN = "#C0C0B8"


def order_genes_present(genes) -> list:
    present = set(genes)
    has_unknown = "unknown" in present
    present.discard("unknown")
    ordered = [g for g in ORDERED_GENES if g in present]
    ordered += sorted(present - set(ordered))
    if has_unknown:
        ordered = ["unknown"] + ordered  # unknown at the bottom of the chart
    return ordered


def build_gene_palette(genes_ordered: list) -> dict:
    """Colors dynamically generated for an (already ordered) list of genes --
    tab20 for up to 20 genes, gist_ncar above that. Same logic as
    mhc_groove_cavity_characterization.py::build_gene_palette. "unknown"
    always gets a fixed gray."""
    genes = [g for g in genes_ordered if g != "unknown"]
    n = max(len(genes), 1)
    cmap_name = "tab20" if n <= 20 else "gist_ncar"
    cmap = plt.get_cmap(cmap_name, n)
    palette = {g: mcolors.to_hex(cmap(i)) for i, g in enumerate(genes)}
    palette["unknown"] = COLOR_GENE_UNKNOWN
    return palette


def draw_violin(ax, values, position, face_color, edge_linewidth=0.9):
    """Draw one full violin (horizontal) at given y-position.

    The border and the extrema/median/quartile lines are always black;
    only the fill uses the (fully opaque) class color.
    """
    values = np.asarray(values, dtype=float)
    values = values[~np.isnan(values)]
    if len(values) == 0:
        return False
    try:
        parts = ax.violinplot(values, positions=[position], vert=False,
                              widths=0.8, showmedians=True, showextrema=True)
    except Exception as e:
        print(f"  Warning: could not draw violin at position {position}: {e}")
        return False

    for body in parts["bodies"]:
        body.set_facecolor(face_color)
        body.set_edgecolor("black")
        body.set_linewidth(edge_linewidth)
        body.set_alpha(1.0)
    for key in ("cmedians", "cmins", "cmaxes", "cbars"):
        if key in parts:
            parts[key].set_color("black")
            parts[key].set_linewidth(1.0)

    if len(values) >= 2:
        q1, q3 = np.percentile(values, [25, 75])
        for q in (q1, q3):
            ax.plot([q, q], [position - 0.15, position + 0.15],
                    color="black", linestyle=":", linewidth=1.0, alpha=0.8)
    return True


def style_axis_common(ax):
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)


def plot_generic_violin(df, column, title, output_dir, class_col="mapped_class", edge_linewidth=0.9):
    is_gene_plot = class_col == "gene_name"

    if is_gene_plot:
        present_classes = order_genes_present(df[class_col].dropna().unique())
        df = df[df[class_col].isin(present_classes)].copy()
        class_colors = build_gene_palette(present_classes)
    else:
        df = df[df[class_col].isin(ORDERED_CLASSES)].copy()
        present_classes = [c for c in ORDERED_CLASSES if c in df[class_col].unique()]
        class_colors = CLASS_COLORS

    if not present_classes:
        print("No data for any of the predefined classes. Exiting.")
        return

    vals = df[column].dropna()
    if vals.empty:
        print(f"Column '{column}' contains no valid numeric data.")
        return
    vmin, vmax = vals.min(), vals.max()
    pad = (vmax - vmin) * 0.05
    xlim = (vmin - pad, vmax + pad)

    fig_height = max(4.5, 0.32 * len(present_classes) + 1.2)
    fig, ax = plt.subplots(figsize=(5.5, fig_height))  # NEW: width reduced from 7 (user decision, 2026-09-09)

    for i, cls in enumerate(present_classes):
        cls_vals = df.loc[df[class_col] == cls, column].values
        fill = class_colors.get(cls, "#B0B0B0")
        draw_violin(ax, cls_vals, position=i, face_color=fill, edge_linewidth=edge_linewidth)

    ax.set_ylim(-0.6, len(present_classes) - 1 + 0.6)
    ax.set_yticks(range(len(present_classes)))
    if is_gene_plot:
        # NEW: label with count per gene (user decision) -- only in the
        # per-gene plot, not in the per-family one (that one keeps the simple label).
        n_by_class = df.groupby(class_col)[column].apply(lambda s: s.dropna().shape[0])
        tick_labels = [f"{cls} (n={n_by_class.get(cls, 0)})" for cls in present_classes]
    else:
        tick_labels = present_classes
    ax.set_yticklabels(tick_labels, fontsize=BASE_FONT_SIZE - 1)
    ax.set_ylabel("Family/Group" if class_col == "mapped_class" else "Protein", fontsize=AXIS_LABEL_FONTSIZE)
    ax.set_xlabel(title if title else column, fontsize=AXIS_LABEL_FONTSIZE)
    ax.set_xlim(xlim)
    style_axis_common(ax)

    if title:
        fig.suptitle(title, fontsize=SUPTITLE_FONTSIZE, fontweight="bold", y=1.02)

    plt.tight_layout()

    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    safe_name = (title if title else column).replace(" ", "_").replace("/", "-")
    out_path = output_dir / f"violin_{safe_name}.png"
    plt.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close()
    print(f"Saved: {out_path}")


# ==============================================================
# CLI
# ==============================================================
def main():
    parser = argparse.ArgumentParser(
        description="Generate a violin plot for a given column across fixed MHC classes, "
                    "merging with the annotation file if needed."
    )
    parser.add_argument("--input", required=True,
                        help="Helix-pipeline CSV (must contain 'file' col, or already have 'mapped_class')")
    parser.add_argument("--column", required=True,
                        help="Name of the numeric column to plot on the x-axis")
    parser.add_argument("--title", default=None,
                        help="Title for the plot and x-axis label (if omitted, uses column name)")
    parser.add_argument("--class_col", default="mapped_class",
                        help="Column name that holds the class labels (default: mapped_class)")
    parser.add_argument("--output_dir", default=".",
                        help="Directory where the output PNG will be saved (default: current)")
    parser.add_argument("--edge_linewidth", type=float, default=0.5,
                        help="Line width of the (black) violin border (default: 0.5)")

    # Annotation-merge options
    parser.add_argument("--annotation", default=None,
                        help="Annotation CSV to merge in (provides mapped_class, binder, ligand, etc.). "
                             "If omitted, the script auto-detects a 'step9_annotations'-style CSV "
                             "next to --input; if none is found, --input must already contain --class_col.")
    parser.add_argument("--helix_col", default="file",
                        help="Identifier column in --input used for merge key (default: file)")
    parser.add_argument("--anno_pdb_col", default="pdb_id",
                        help="PDB id column in annotation CSV (default: pdb_id)")
    parser.add_argument("--anno_uniprot_col", default="uniprot_id",
                        help="UniProt accession column in annotation CSV, used for AFDB rows (default: uniprot_id)")
    parser.add_argument("--anno_cols", default=None,
                        help="Comma-separated annotation columns to bring over "
                             "(default: all annotation columns not already in --input)")
    parser.add_argument("--merge_how", default="left", choices=["left", "inner", "right", "outer"],
                        help="Merge type (default: left, keeps all rows from --input)")
    parser.add_argument("--save_merged", default=None,
                        help="Optional path to also save the merged CSV (for inspection/reuse)")

    # Exclusion options
    parser.add_argument("--exclude_ids", default=None,
                        help="Comma-separated identifiers to exclude (matched against the normalized "
                             "4-char PDB code or AFDB accession derived from --helix_col, e.g. '1AO7,2X4P')")
    parser.add_argument("--exclude_class", default=None,
                        help="Comma-separated class labels to exclude from --class_col (e.g. 'CD1 chimera,MR1 SC')")
    parser.add_argument("--exclude_query", default=None,
                        help="Pandas query expression to drop rows, e.g. \"helix1_len < 5\" or "
                             "\"error.notna()\". Rows matching the expression are REMOVED.")

    args = parser.parse_args()


    apply_nature_style()

    df = pd.read_csv(args.input)

    if not args.annotation and args.class_col not in df.columns:
        auto_annotation = find_step9_annotation(args.input)
        if auto_annotation:
            print(f"Auto-detected annotation CSV: {auto_annotation}")
            args.annotation = auto_annotation

    if args.annotation:
        anno_cols = [c.strip() for c in args.anno_cols.split(",")] if args.anno_cols else None
        df = merge_with_annotation(
            df_helix=df,
            annotation_path=args.annotation,
            helix_col=args.helix_col,
            anno_pdb_col=args.anno_pdb_col,
            anno_uniprot_col=args.anno_uniprot_col,
            anno_cols=anno_cols,
            how=args.merge_how,
        )
        if args.save_merged:
            df.to_csv(args.save_merged, index=False)
            print(f"Saved merged CSV: {args.save_merged}")

    if args.class_col not in df.columns:
        print(f"Error: Column '{args.class_col}' not found (after merge, if applicable).")
        return

    if args.column not in df.columns:
        print(f"Error: Column '{args.column}' not found in the data.")
        return

    # ---- exclusions ----
    n_before = len(df)

    if args.exclude_ids:
        ids_to_drop = {i.strip().upper() for i in args.exclude_ids.split(",")}
        keys = df[args.helix_col].astype(str).apply(lambda n: extract_key(n)[1])
        mask = keys.isin(ids_to_drop)
        if mask.any():
            print(f"Excluding {mask.sum()} row(s) matching --exclude_ids: {sorted(ids_to_drop & set(keys[mask]))}")
        df = df[~mask]

    if args.exclude_class:
        classes_to_drop = {c.strip() for c in args.exclude_class.split(",")}
        mask = df[args.class_col].isin(classes_to_drop)
        if mask.any():
            print(f"Excluding {mask.sum()} row(s) matching --exclude_class: {sorted(classes_to_drop)}")
        df = df[~mask]

    if args.exclude_query:
        try:
            mask = df.eval(args.exclude_query)
        except Exception as e:
            print(f"Error evaluating --exclude_query '{args.exclude_query}': {e}", file=sys.stderr)
            return
        mask = mask.fillna(False).astype(bool)
        if mask.any():
            print(f"Excluding {mask.sum()} row(s) matching --exclude_query: \"{args.exclude_query}\"")
        df = df[~mask]

    if n_before != len(df):
        print(f"Rows before exclusion: {n_before} -> after: {len(df)}")

    df[args.column] = pd.to_numeric(df[args.column], errors="coerce")

    plot_generic_violin(
        df=df,
        column=args.column,
        title=args.title or args.column,
        output_dir=args.output_dir,
        class_col=args.class_col,
        edge_linewidth=args.edge_linewidth,
    )


if __name__ == "__main__":
    main()
