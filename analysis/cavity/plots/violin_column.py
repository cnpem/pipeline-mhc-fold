#!/usr/bin/env python3
"""Generic violin plotter for a user-provided column.
Produces a figure with one violin per class, with a pastel fill and a
saturated edge.

Usage:
    python -m analysis.cavity.plots.violin_column --input data.csv --column avg_depth_A \\
        --title "Mean depth" --output_dir ./my_plots

The CSV must contain a column 'mapped_class' (values from the predefined class list)
and the numeric column given by --column."""

import argparse
import colorsys
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

# ------------------------------------------------------------
# Figure style
# ------------------------------------------------------------
BASE_FONT_SIZE = 9

def apply_nature_style(base_font_size=BASE_FONT_SIZE):
    plt.rcParams.update({
        "figure.dpi": 120,
        "savefig.dpi": 300,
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
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
    })

SUPTITLE_FONTSIZE = BASE_FONT_SIZE + 4
AXIS_LABEL_FONTSIZE = BASE_FONT_SIZE + 1

# ------------------------------------------------------------
# Fixed class order and colors
# ------------------------------------------------------------
ORDERED_CLASSES = [
    "2L", "OMCP", "UL18",
    "ULBP", "MIC",
    "FcRn", "HFE", "ZAG", "EPCR",
    "CD1 chimera", "CD1 SC", "CD1",
    "MR1 SC", "MR1",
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

# ------------------------------------------------------------
# Pastel fill + saturated edge derived from a hex color
# ------------------------------------------------------------
def derive_fill_edge(hex_color, pastel_lightness=0.84, pastel_saturation=0.55,
                     accent_lightness=0.45, accent_saturation=0.60):
    hex_color = hex_color.lstrip("#")
    r, g, b = tuple(int(hex_color[i:i+2], 16) / 255 for i in (0, 2, 4))
    h, _l, _s = colorsys.rgb_to_hls(r, g, b)
    fill = colorsys.hls_to_rgb(h, pastel_lightness, pastel_saturation)
    edge = colorsys.hls_to_rgb(h, accent_lightness, accent_saturation)
    return fill, edge

CLASS_FILL_EDGE = {name: derive_fill_edge(hexcode) for name, hexcode in CLASS_COLORS.items()}

# ------------------------------------------------------------
# Violin drawing
# ------------------------------------------------------------
def draw_violin(ax, values, position, face_color, edge_color):
    """Draw one full violin (horizontal) at given y‑position."""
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
        body.set_edgecolor(edge_color)
        body.set_linewidth(0.9)
        body.set_alpha(1.0)
    for key in ("cmedians", "cmins", "cmaxes", "cbars"):
        if key in parts:
            parts[key].set_color(edge_color)
            parts[key].set_linewidth(1.0)

    if len(values) >= 2:
        q1, q3 = np.percentile(values, [25, 75])
        for q in (q1, q3):
            ax.plot([q, q], [position - 0.15, position + 0.15],
                    color=edge_color, linestyle=":", linewidth=1.0, alpha=0.8)
    return True

def style_axis_common(ax):
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

# ------------------------------------------------------------
# Main plotting function
# ------------------------------------------------------------
def plot_generic_violin(df, column, title, output_dir, class_col="mapped_class"):
    # Keep only rows with a class present in the predefined list
    df = df[df[class_col].isin(ORDERED_CLASSES)].copy()
    present_classes = [c for c in ORDERED_CLASSES if c in df[class_col].unique()]

    if not present_classes:
        print("No data for any of the predefined classes. Exiting.")
        return

    # Compute x limits with a small margin
    vals = df[column].dropna()
    if vals.empty:
        print(f"Column '{column}' contains no valid numeric data.")
        return
    vmin, vmax = vals.min(), vals.max()
    pad = (vmax - vmin) * 0.05
    xlim = (vmin - pad, vmax + pad)

    # Create figure
    fig_height = max(4.5, 0.32 * len(present_classes) + 1.2)
    fig, ax = plt.subplots(figsize=(7, fig_height))

    # Draw one violin per class
    for i, cls in enumerate(present_classes):
        cls_vals = df.loc[df[class_col] == cls, column].values
        fill, edge = CLASS_FILL_EDGE.get(cls, ((0.7,0.7,0.7),(0.4,0.4,0.4)))
        draw_violin(ax, cls_vals, position=i, face_color=fill, edge_color=edge)

    # Axis styling
    ax.set_ylim(-0.6, len(present_classes) - 1 + 0.6)
    ax.set_yticks(range(len(present_classes)))
    ax.set_yticklabels(present_classes, fontsize=BASE_FONT_SIZE - 1)
    ax.set_ylabel("Class", fontsize=AXIS_LABEL_FONTSIZE)
    ax.set_xlabel(title if title else column, fontsize=AXIS_LABEL_FONTSIZE)
    ax.set_xlim(xlim)
    style_axis_common(ax)

    # Optional suptitle
    if title:
        fig.suptitle(title, fontsize=SUPTITLE_FONTSIZE, fontweight="bold", y=1.02)

    plt.tight_layout()

    # Save
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    safe_name = (title if title else column).replace(" ", "_").replace("/", "-")
    out_path = output_dir / f"violin_{safe_name}.png"
    plt.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close()
    print(f"Saved: {out_path}")

# ------------------------------------------------------------
# Command‑line interface
# ------------------------------------------------------------
def main(argv=None):
    parser = argparse.ArgumentParser(
        description="Generate a violin plot for a given column across fixed MHC classes."
    )
    parser.add_argument("--input", required=True,
                        help="CSV file with data (must contain 'mapped_class' column)")
    parser.add_argument("--column", required=True,
                        help="Name of the numeric column to plot on the x‑axis")
    parser.add_argument("--title", default=None,
                        help="Title for the plot and x‑axis label (if omitted, uses column name)")
    parser.add_argument("--class_col", default="mapped_class",
                        help="Column name that holds the class labels (default: mapped_class)")
    parser.add_argument("--output_dir", default=".",
                        help="Directory where the output PNG will be saved (default: current)")
    args = parser.parse_args(argv)

    # Apply the same global style
    apply_nature_style()

    # Read data
    df = pd.read_csv(args.input)

    # Ensure the class column exists
    if args.class_col not in df.columns:
        print(f"Error: Column '{args.class_col}' not found in the input file.")
        return

    # Ensure the data column exists
    if args.column not in df.columns:
        print(f"Error: Column '{args.column}' not found in the input file.")
        return

    # Convert to numeric, coerce errors to NaN
    df[args.column] = pd.to_numeric(df[args.column], errors="coerce")

    # Plot
    plot_generic_violin(
        df=df,
        column=args.column,
        title=args.title or args.column,
        output_dir=args.output_dir,
        class_col=args.class_col
    )

if __name__ == "__main__":
    main()
