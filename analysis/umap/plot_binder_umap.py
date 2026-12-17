"""UMAP of the MHC structures with a binder, colored by binder class.

Inputs:  data/umap/umap_binder.csv (precomputed UMAP coordinates)
         data/umap/umap_binder_classes.csv (pdb_id, binder_class)
Output:  results/umap_binders/umap_full_{grouped|ungrouped}{,_transparent}.{pdf,png}"""
from pathlib import Path

import pandas as pd

from analysis.common import paths
from analysis.common import scatter as sc

UMAP_CSV = paths.DATA / "umap" / "umap_binder.csv"
INTERFACE_CSV = paths.DATA / "umap" / "umap_binder_classes.csv"

FALLBACK_COLOR = "#888888"
BINDER_COLORS = {
    "TCRα|β": "#2E7D32", "TCRγ|δ": "#81C784", "TCRδ|β": "#4CAF50",
    "KIR3": "#1E88E5", "NKG2D": "#42A5F5", "KIR2": "#1565C0", "CD94|NKG2A": "#90CAF9",
    "AbH|AbL": "#D84315", "ALB|AbH": "#F06292", "scFv": "#FF7043",
    "E3": "#4A148C", "Echo 11": "#8E24AA", "Echo 18": "#AB47BC", "Echo 30": "#CE93D8",
    "Echo 6": "#6A1B9A", "UL16": "#7E57C2", "US2": "#78909C", "ALB": "#AD1457",
    "TAPBP": "#8D6E63", "CIDRα": "#D81B60", "TFR": "#F48FB1", "TNF": "#5D4037",
    "Synthetic PfEMP1": "#C2185B", "PfEMP1": "#880E4F", "TRACeR-I": "#616161",
}
# binder_class of the CSV -> display group (key of BINDER_COLORS)
BINDER_CLASS_TO_GROUP = {
    **{k: k for k in ["KIR2", "KIR3", "NKG2D", "scFv", "E3", "Echo 11", "Echo 18", "Echo 30",
                      "Echo 6", "UL16", "US2", "ALB", "TAPBP", "TFR", "TNF", "PfEMP1",
                      "Synthetic PfEMP1", "TRACeR-I"]},
    "TCRa|TCRb": "TCRα|β", "TCRb|TCRa": "TCRα|β",
    "TCRg|TCRd": "TCRγ|δ", "TCRd|TCRg": "TCRγ|δ",
    "TCRd|TCRb": "TCRδ|β", "TCRb|TCRd": "TCRδ|β",
    "KIR3DL1": "KIR3", "KIR3DL2": "KIR3", "KIR3DS1": "KIR3",
    "KIR2DL1": "KIR2", "KIR2DL2": "KIR2", "KIR2DL3": "KIR2", "KIR2DS2": "KIR2", "KIR2DS4": "KIR2",
    "CD94|NKG2A": "CD94|NKG2A", "NKG2A|CD94": "CD94|NKG2A",
    "AbH|AbL": "AbH|AbL", "AbL|AbH": "AbH|AbL", "ALB|AbH": "ALB|AbH", "AbH|ALB": "ALB|AbH",
    "CIDRa": "CIDRα", "CIDRα": "CIDRα",
}

CFG = dict(
    prefix="umap", dpi=300, fig_w=10, fig_h=9, point_size=60, alpha_full=0.9,
    marker="o", edge_lw=0.5, edge_color="black", axes_frame_alpha=1.0,
    axis_style="arrow", arrow_axis_frac=0.15, arrow_corner="left",
    legend_fontsize=12, padding_frac=0.06, axes_bbox_full=(0.07, 0.13, 0.64, 0.82),
    font_family=["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"], base_fontsize=11,
)


def run(umap_csv=UMAP_CSV, interface_csv=INTERFACE_CSV, grouped=True, out=None, cfg=CFG):
    import matplotlib.colors as mcolors
    import matplotlib.patches as mpatches
    import matplotlib.pyplot as plt

    out = Path(out) if out else paths.results("umap_binders")
    df = pd.read_csv(umap_csv)
    iface = pd.read_csv(interface_csv, usecols=["pdb_id", "binder_class"]).drop_duplicates("pdb_id")
    df = df.merge(iface, on="pdb_id", how="left")
    df["label"] = df["binder_class"].map(lambda bc: BINDER_CLASS_TO_GROUP.get(bc, bc))
    print(f"n = {len(df)} points | without binder_class after the merge: {df['binder_class'].isna().sum()}")

    if grouped:
        class_col = "label"

        def get_color(c):
            return BINDER_COLORS.get(c, FALLBACK_COLOR)
    else:
        class_col = "mapped_class"
        cats = sorted(df[class_col].dropna().unique())
        if len(cats) <= 60:
            base = (list(plt.get_cmap("tab20").colors) + list(plt.get_cmap("tab20b").colors)
                    + list(plt.get_cmap("tab20c").colors))[:len(cats)]
        else:
            base = [plt.get_cmap("hsv")(i / len(cats)) for i in range(len(cats))]
        raw = {c: mcolors.to_hex(col) for c, col in zip(cats, base)}

        def get_color(c):
            return raw.get(c, FALLBACK_COLOR)

    classes_ordered = sc.classes_by_mean(df, class_col, "UMAP1")
    sc.apply_umap_rcparams(cfg["font_family"], cfg["base_fontsize"], cfg["legend_fontsize"])

    fig = plt.figure(figsize=(cfg["fig_w"], cfg["fig_h"]))
    ax = fig.add_axes(cfg["axes_bbox_full"])
    handles = []
    for cls in classes_ordered:
        sub = df[df[class_col] == cls]
        col = get_color(cls)
        ax.scatter(sub["UMAP1"], sub["UMAP2"], s=cfg["point_size"], c=col, alpha=cfg["alpha_full"],
                   marker=cfg["marker"], linewidths=cfg["edge_lw"], edgecolors=cfg["edge_color"],
                   rasterized=True, zorder=3, label=cls)
        handles.append(mpatches.Patch(facecolor=col, label=f"{cls}  (n={len(sub)})"))
    xlim, ylim = sc.data_limits(df, "UMAP1", "UMAP2", cfg["padding_frac"])
    ax.set_xlim(xlim)
    ax.set_ylim(ylim)
    ax.set_xticks([])
    ax.set_yticks([])
    sc.draw_axes_style(ax, xlim, ylim, cfg["axis_style"], cfg["arrow_axis_frac"], cfg["base_fontsize"],
                       cfg["axes_frame_alpha"], "UMAP 1", "UMAP 2", arrow_corner=cfg["arrow_corner"])
    leg = ax.legend(handles=handles, ncol=1, fontsize=cfg["legend_fontsize"], markerscale=1,
                    loc="upper left", bbox_to_anchor=(1.01, 1), handlelength=1.0, handleheight=1.0,
                    title="Binder class")
    leg.get_title().set_fontweight("bold")
    leg.get_title().set_fontsize(cfg["legend_fontsize"])
    leg._legend_box.align = "left"

    stem = out / f"{cfg['prefix']}_full_{'grouped' if grouped else 'ungrouped'}"
    fig.savefig(f"{stem}.pdf", dpi=cfg["dpi"], facecolor="white")
    fig.savefig(f"{stem}.png", dpi=cfg["dpi"], facecolor="white")
    fig.savefig(f"{stem}_transparent.png", dpi=cfg["dpi"], transparent=True,
                facecolor="none", edgecolor="none")
    plt.close(fig)
    print(f"Saved: {stem}.{{pdf,png}} + _transparent.png")


def add_arguments(p):
    p.add_argument("--ungrouped", action="store_true", help="color by raw mapped_class instead of binder group")
    p.add_argument("--umap-csv", default=UMAP_CSV, help="table with the UMAP1/UMAP2 coordinates")
    p.add_argument("--interface-csv", default=INTERFACE_CSV,
                   help="interface table that gives the binder_class of each pdb_id")


def main(args):
    run(args.umap_csv, args.interface_csv, grouped=not args.ungrouped)
