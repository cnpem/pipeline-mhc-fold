"""UMAP of the MHC structural family (full figure + version highlighting selected PDBs).

Inputs:  data/umap/umap_mhc.csv (precomputed UMAP coordinates, 1 - TM-score)
         pipeline/pdb_pipeline/supplementary_scripts/check_pdb_assemblies/needs_manual_check.csv
         (PDBs to highlight)
Output:  results/umap_mhc/pca_full{,_transparent}.{pdf,png}
         results/umap_mhc/pca_full_highlight_table{,_transparent}.{pdf,png}"""
from pathlib import Path

import pandas as pd

from analysis.common import paths
from analysis.common.classes import COLOR_CLASS, FALLBACK_COLOR
from analysis.common import scatter as sc

UMAP_CSV = paths.DATA / "umap" / "umap_mhc.csv"
CHECK_CSV = paths.MANUAL_CHECK_CSV

CFG = dict(
    label_column="mapped_class", prefix="pca", dpi=300, fig_w=10, fig_h=9,
    axis_style="arrow", arrow_axis_frac=0.15, axes_frame_alpha=0.4,
    point_size=50, alpha_full=0.72, alpha_highlight=0.88, marker="o",
    edge_lw=0.5, edge_color="black", afdb_marker="^", exclude_afdb=False,
    legend_fontsize=12, padding_frac=0.06,
    axes_bbox_full=(0.07, 0.13, 0.64, 0.82),
    axes_bbox_side=(0.07, 0.13, 0.60, 0.82),
    font_family=["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"], base_fontsize=11,
    highlight_marker="D", highlight_edge_color="black", highlight_edge_lw=0.9,
    table_fontsize=8.5, table_title="Needs manual check",
)


def _save(fig, out, stem, cfg, bbox_inches="__default__"):
    kw = {} if bbox_inches == "__default__" else {"bbox_inches": bbox_inches}
    fig.savefig(out / f"{stem}.pdf", dpi=cfg["dpi"], facecolor="white", **kw)
    fig.savefig(out / f"{stem}.png", dpi=cfg["dpi"], facecolor="white", **kw)
    fig.savefig(out / f"{stem}_transparent.png", dpi=cfg["dpi"], transparent=True,
                facecolor="none", edgecolor="none", **kw)
    print(f"Saved: {out / stem}.{{pdf,png}} + _transparent.png")


def run(umap_csv=UMAP_CSV, check_csv=CHECK_CSV, out=None, cfg=CFG):
    import matplotlib.patches as mpatches
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D

    out = Path(out) if out else paths.results("umap_mhc")
    lab = cfg["label_column"]
    df = pd.read_csv(umap_csv)
    if cfg["exclude_afdb"]:
        df = df[df["source"] != "af"].reset_index(drop=True)
    classes_ordered = sc.classes_by_mean(df, lab, "UMAP1")
    print(f"n = {len(df)} points | {len(classes_ordered)} classes")

    sc.apply_umap_rcparams(cfg["font_family"], cfg["base_fontsize"], cfg["legend_fontsize"])
    get_color = sc.make_color_getter(df[lab].unique().tolist(), COLOR_CLASS, FALLBACK_COLOR)
    xlim, ylim = sc.data_limits(df, "UMAP1", "UMAP2", cfg["padding_frac"])

    def draw_background(ax, with_labels):
        for cls in classes_ordered:
            sub = df[df[lab] == cls]
            sc.scatter_by_source(ax, sub, "UMAP1", "UMAP2", get_color(cls), cfg["point_size"],
                                 cfg["alpha_full"], cfg["edge_lw"], cfg["edge_color"], zorder=3,
                                 label=cls if with_labels else None,
                                 marker=cfg["marker"], afdb_marker=cfg["afdb_marker"])
        ax.set_xlim(xlim)
        ax.set_ylim(ylim)
        ax.set_xticks([])
        ax.set_yticks([])
        sc.draw_axes_style(ax, xlim, ylim, cfg["axis_style"], cfg["arrow_axis_frac"],
                           cfg["base_fontsize"], cfg["axes_frame_alpha"], "UMAP1", "UMAP2")

    # ---- full figure ------------------------------------------------------
    fig = plt.figure(figsize=(cfg["fig_w"], cfg["fig_h"]))
    ax = fig.add_axes(cfg["axes_bbox_full"])
    draw_background(ax, with_labels=True)
    handles = [mpatches.Patch(facecolor=get_color(c), label=f"{c}  (n={(df[lab] == c).sum()})")
               for c in classes_ordered]
    if not cfg["exclude_afdb"]:
        n_af = int((df["source"] == "af").sum())
        for mk, txt in ((cfg["marker"], f"PDB (n={len(df) - n_af})"),
                        (cfg["afdb_marker"], f"AlphaFold (n={n_af})")):
            handles.append(Line2D([0], [0], marker=mk, linestyle="None", markersize=8,
                                  markerfacecolor="black", markeredgecolor="black", label=txt))
    leg = ax.legend(handles=handles, ncol=1, fontsize=cfg["legend_fontsize"], markerscale=1,
                    loc="upper left", bbox_to_anchor=(1.01, 1), handlelength=1.0,
                    handleheight=1.0, title="MHC class")
    leg.get_title().set_fontweight("bold")
    leg.get_title().set_fontsize(cfg["legend_fontsize"])
    leg._legend_box.align = "left"
    _save(fig, out, f"{cfg['prefix']}_full", cfg)
    plt.close(fig)

    # ---- highlighted figure (PDBs that need a manual check) ---------------
    check_csv = Path(check_csv)
    if not check_csv.exists():
        print(f"[warning] {check_csv} does not exist; highlighted figure skipped.")
        return
    check_ids = set(pd.read_csv(check_csv)["pdb_id"].astype(str).str.strip().str.upper())
    mask = df["pdb_id"].astype(str).str.strip().str.upper().isin(check_ids)
    print(f"PDBs of {check_csv.name} found: {mask.sum()} / {len(check_ids)}")

    fig = plt.figure(figsize=(cfg["fig_w"], cfg["fig_h"]))
    ax = fig.add_axes(cfg["axes_bbox_side"])
    for cls in classes_ordered:
        sub = df[df[lab] == cls]
        sc.scatter_by_source(ax, sub, "UMAP1", "UMAP2", get_color(cls), cfg["point_size"],
                             cfg["alpha_full"], cfg["edge_lw"], cfg["edge_color"], zorder=3,
                             marker=cfg["marker"], afdb_marker=cfg["afdb_marker"])
    sub_hl = df[mask]
    for cls in classes_ordered:
        s = sub_hl[sub_hl[lab] == cls]
        if s.empty:
            continue
        ax.scatter(s["UMAP1"], s["UMAP2"], s=cfg["point_size"] * 1.15, c=get_color(cls),
                   alpha=cfg["alpha_highlight"], marker=cfg["highlight_marker"],
                   linewidths=cfg["highlight_edge_lw"], edgecolors=cfg["highlight_edge_color"],
                   rasterized=True, zorder=5)
    ax.set_xlim(xlim)
    ax.set_ylim(ylim)
    ax.set_xticks([])
    ax.set_yticks([])
    sc.draw_axes_style(ax, xlim, ylim, cfg["axis_style"], cfg["arrow_axis_frac"],
                       cfg["base_fontsize"], cfg["axes_frame_alpha"], "UMAP1", "UMAP2")
    hl = sub_hl.copy()
    hl["_pdb_upper"] = hl["pdb_id"].astype(str).str.upper()
    hl["_class_rank"] = hl[lab].map({c: i for i, c in enumerate(classes_ordered)})
    hl = hl.sort_values(["_class_rank", "_pdb_upper"])
    handles = [Line2D([0], [0], marker=cfg["highlight_marker"], linestyle="None", markersize=7.5,
                      markerfacecolor=get_color(r[lab]), markeredgecolor=cfg["highlight_edge_color"],
                      markeredgewidth=cfg["highlight_edge_lw"], label=f"{r['_pdb_upper']}  —  {r[lab]}")
               for _, r in hl.iterrows()]
    leg = ax.legend(handles=handles, ncol=1, fontsize=cfg["table_fontsize"], markerscale=1,
                    loc="upper left", bbox_to_anchor=(1.02, 1), handlelength=1.2,
                    handleheight=1.2, labelspacing=0.6, title=cfg["table_title"])
    leg.get_title().set_fontweight("bold")
    leg.get_title().set_fontsize(cfg["table_fontsize"] + 0.5)
    leg._legend_box.align = "left"
    _save(fig, out, f"{cfg['prefix']}_full_highlight_table", cfg, bbox_inches=None)
    plt.close(fig)


def add_arguments(p):
    p.add_argument("--umap-csv", default=UMAP_CSV, help="table with the UMAP1/UMAP2 coordinates")
    p.add_argument("--check-csv", default=CHECK_CSV,
                   help="list of PDBs highlighted in the second figure")


def main(args):
    run(args.umap_csv, args.check_csv)
