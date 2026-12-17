"""Visual style shared by the figures (Nature-like rcParams and legend)."""
import matplotlib as mpl


def reset_rc():
    """Resets rcParams to the matplotlibrc defaults, so that consecutive figures do not share state."""
    mpl.rcParams.update(mpl.rcParamsOrig)


def apply_nature_style(base_font_size=9, savefig_dpi=300, tick_direction_out=False,
                       mathtext_sans=False):
    """Nature-like rcParams.

    tick_direction_out / mathtext_sans: extras used by the binder figures
    (fig_ss_metrics / ligand_violins)."""
    import matplotlib.pyplot as plt
    rc = {
        "figure.dpi": 120,
        "savefig.dpi": savefig_dpi,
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
    }
    if tick_direction_out:
        rc.update({"xtick.direction": "out", "ytick.direction": "out"})
    rc.update({
        "axes.grid": True,
        "grid.alpha": 0.25,
        "grid.linewidth": 0.5,
        "grid.color": "#b0b0b0",
        "axes.axisbelow": True,
        "savefig.bbox": "tight",
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
    })
    if mathtext_sans:
        rc.update({"mathtext.fontset": "custom", "mathtext.cal": "sans"})
    plt.rcParams.update(rc)


def build_manual_legend(ax, sections, swatch_size=11, font_size=None, item_sep=5,
                        loc="upper left", bbox_to_anchor=(1.02, 1.0), marker_scale=0.8):
    """Manual legend via matplotlib.offsetbox: a single column, with each section
    title aligned with the color squares.

    sections: [(title, [entry, ...]), ...]; entry = dict(label=..., kind=...)
      kind "color" (default): fill/edge -> square
      kind "vline"/"hline": black line (e.g. median)
      kind "marker": marker/facecolor/edgecolor
    """
    import matplotlib.patches as mpatches
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    from matplotlib.offsetbox import AnchoredOffsetbox, DrawingArea, HPacker, TextArea, VPacker

    fontsize = font_size or plt.rcParams["font.size"]
    rows = []
    for title, entries in sections:
        rows.append(HPacker(children=[TextArea(title, textprops=dict(fontsize=fontsize, fontweight="bold"))],
                            align="left", pad=0, sep=0))
        for entry in entries:
            da = DrawingArea(swatch_size, swatch_size, 0, 0)
            kind = entry.get("kind", "color")
            if kind == "color":
                da.add_artist(mpatches.Rectangle((0, 0), swatch_size, swatch_size, facecolor=entry["fill"],
                                                 edgecolor=entry["edge"], linewidth=1.2))
            elif kind == "vline":
                da.add_artist(Line2D([swatch_size / 2] * 2, [0, swatch_size], color="black", linewidth=1.4))
            elif kind == "hline":
                da.add_artist(Line2D([0, swatch_size], [swatch_size / 2] * 2, color="black", linewidth=1.4))
            elif kind == "marker":
                da.add_artist(Line2D([swatch_size / 2], [swatch_size / 2], marker=entry["marker"],
                                     markerfacecolor=entry.get("facecolor", "none"),
                                     markeredgecolor=entry.get("edgecolor", "black"),
                                     markersize=swatch_size * marker_scale, linestyle="None"))
            rows.append(HPacker(children=[da, TextArea(entry["label"], textprops=dict(fontsize=fontsize))],
                                align="center", pad=0, sep=item_sep))
    anchored = AnchoredOffsetbox(loc=loc, child=VPacker(children=rows, align="left", pad=0, sep=4), pad=0,
                                 frameon=False, bbox_to_anchor=bbox_to_anchor, bbox_transform=ax.transAxes,
                                 borderpad=0)
    ax.add_artist(anchored)
    return anchored
