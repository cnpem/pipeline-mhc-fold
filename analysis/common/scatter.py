"""Helpers shared by the UMAP scatters (MHC and binders)."""
import numpy as np


def apply_umap_rcparams(font_family, base_fontsize, legend_fontsize):
    import matplotlib.pyplot as plt
    plt.rcParams.update({
        "font.family": font_family,
        "font.size": base_fontsize,
        "axes.linewidth": 0.8,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "xtick.major.width": 0.8,
        "ytick.major.width": 0.8,
        "xtick.minor.width": 0.5,
        "ytick.minor.width": 0.5,
        "xtick.major.size": 4,
        "ytick.major.size": 4,
        "xtick.labelsize": 9,
        "ytick.labelsize": 9,
        "legend.frameon": False,
        "legend.fontsize": legend_fontsize,
        "pdf.fonttype": 42,
        "svg.fonttype": "none",
        "figure.facecolor": "white",
        "axes.facecolor": "white",
    })


def qualitative_colors(n):
    """n distinct colors: tab20 + tab20b + tab20c (60); HSV beyond that."""
    import matplotlib.colors as mcolors
    import matplotlib.pyplot as plt
    colors = []
    for name in ("tab20", "tab20b", "tab20c"):
        cmap = plt.get_cmap(name)
        colors.extend(mcolors.to_hex(cmap(i)) for i in range(cmap.N))
        if len(colors) >= n:
            break
    if len(colors) < n:
        hues = np.linspace(0, 1, n - len(colors), endpoint=False)
        colors.extend(mcolors.to_hex(mcolors.hsv_to_rgb([h, 0.65, 0.85])) for h in hues)
    return colors[:n]


def make_color_getter(classes, palette, fallback):
    """Fixed palette color; classes outside the palette get a deterministic automatic color."""
    uncovered = sorted(c for c in classes if c not in palette)
    auto = dict(zip(uncovered, qualitative_colors(len(uncovered))))

    def get_color(cls):
        if cls in palette:
            return palette[cls]
        return auto.get(cls, fallback)
    return get_color


def classes_by_mean(df, label_col, x_col):
    """Class order = decreasing mean of the x coordinate."""
    return df.groupby(label_col)[x_col].mean().sort_values(ascending=False).index.tolist()


def data_limits(df, x_col, y_col, padding_frac):
    x_min, x_max = df[x_col].min(), df[x_col].max()
    y_min, y_max = df[y_col].min(), df[y_col].max()
    xp, yp = (x_max - x_min) * padding_frac, (y_max - y_min) * padding_frac
    return (x_min - xp, x_max + xp), (y_min - yp, y_max + yp)


def scatter_by_source(ax, sub, x_col, y_col, color, size, alpha, edge_lw, edge_color, zorder,
                      label=None, marker="o", afdb_marker="^"):
    """PDB = `marker`, AlphaFold (source == 'af') = `afdb_marker`."""
    if "source" not in sub.columns:
        groups = [(marker, sub)]
    else:
        groups = [(marker, sub[sub["source"] != "af"]), (afdb_marker, sub[sub["source"] == "af"])]
    for mk, g in groups:
        if g.empty:
            continue
        ax.scatter(g[x_col], g[y_col], s=size, c=color, alpha=alpha, marker=mk,
                   linewidths=edge_lw, edgecolors=edge_color, rasterized=True, zorder=zorder,
                   label=label if mk == marker else None)


def draw_axes_style(ax, xlim, ylim, axis_style, arrow_frac, fontsize, frame_alpha,
                    xlabel, ylabel, arrow_corner="left"):
    """'box' = full frame; 'arrow' = small arrows in the lower corner."""
    if axis_style == "box":
        for spine in ax.spines.values():
            spine.set_visible(True)
            spine.set_linewidth(0.8)
            spine.set_color("black")
            spine.set_alpha(frame_alpha)
        ax.set_xlabel(xlabel, labelpad=4, fontsize=fontsize)
        ax.set_ylabel(ylabel, labelpad=4, fontsize=fontsize)
        return
    for spine in ax.spines.values():
        spine.set_visible(False)
    y0 = ylim[0]
    lx = (xlim[1] - xlim[0]) * arrow_frac
    ly = (ylim[1] - ylim[0]) * arrow_frac
    if arrow_corner == "right":
        x0, x_dir = xlim[1], -1
        y_label_x, y_label_ha = x0 + (xlim[1] - xlim[0]) * 0.02, "left"
    else:
        x0, x_dir = xlim[0], 1
        y_label_x, y_label_ha = x0 - (xlim[1] - xlim[0]) * 0.02, "right"
    arrow = dict(arrowstyle="-|>", color="black", lw=1.2, shrinkA=0, shrinkB=0)
    ax.annotate("", xy=(x0 + x_dir * lx, y0), xytext=(x0, y0), arrowprops=arrow, annotation_clip=False)
    ax.annotate("", xy=(x0, y0 + ly), xytext=(x0, y0), arrowprops=arrow, annotation_clip=False)
    ax.text(x0 + x_dir * lx / 2, y0 - (ylim[1] - ylim[0]) * 0.03, xlabel,
            fontsize=fontsize, ha="center", va="top")
    ax.text(y_label_x, y0 + ly / 2, ylabel, fontsize=fontsize, ha=y_label_ha, va="center", rotation=90)
