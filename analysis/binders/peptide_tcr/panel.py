"""Panel: TCR contact frequency per peptide position, one bar chart per peptide
length (8..13), stacked vertically and CENTERED (the center of every peptide
falls in the same column), to highlight the central region.

frequency(L, i) = 100 x (n structures of length L with residue Pi in contact
with the TCR) / (n structures of length L).
Contact criterion: see contacts.py (>= 2 atoms within 4 A).
The Wilson 95% CI is saved in the frequency CSV (lo, hi).

Input:  results/peptide_tcr/peptide_tcr_contacts.csv
Output: results/peptide_tcr/fig_peptide_tcr_contact_panel{,_alpha_beta}.{png,pdf,svg}"""
import numpy as np
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.patches import Patch

from analysis.common import paths

OUTDIR = paths.RESULTS / "peptide_tcr"
IN_CSV = OUTDIR / "peptide_tcr_contacts.csv"
OUT = str(OUTDIR / "fig_peptide_tcr_contact_panel")

RC = {
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"],
    "font.size": 9,
    "axes.linewidth": 0.6,
    "svg.fonttype": "none",
    "pdf.fonttype": 42,
}

INK = "#2b2b2b"
MUTED = "#8a8a8a"
GRID = "#e9e9e9"
# truncated YlOrRd: same color family as the 3D B-factor maps
CMAP = LinearSegmentedColormap.from_list(
    "ylorrd_trunc", mpl.colormaps["YlOrRd"](np.linspace(0.12, 0.95, 256)))
NORM = Normalize(0, 100)
ALPHA_C, BOTH_C, BETA_C = "#3b75af", "#8e6bb5", "#d1495b"


def wilson(k, n, z=1.96):
    if n == 0:
        return np.nan, np.nan
    p = k / n
    d = 1 + z**2 / n
    c = (p + z**2 / (2 * n)) / d
    h = z * np.sqrt(p * (1 - p) / n + z**2 / (4 * n**2)) / d
    return 100 * max(c - h, 0), 100 * min(c + h, 1)


def summarize(df):
    """One row per (length, position), with counts per structure."""
    rows = []
    for (L, i), g in df.groupby(["peptide_len", "position"]):
        n = g.pdb_id.nunique()
        a = g.contact_alpha & g.contact
        bb = g.contact_beta & g.contact
        k = int(g.contact.sum())
        lo, hi = wilson(k, n)
        rows.append(dict(L=L, pos=i, n=n, k=k, freq=100 * k / n, lo=lo, hi=hi,
                         only_a=100 * (a & ~bb).sum() / n,
                         both=100 * (a & bb).sum() / n,
                         only_b=100 * (bb & ~a).sum() / n))
    return pd.DataFrame(rows)


def draw(summary, per_struct, mode, out):
    lengths = sorted(summary.L.unique())
    Lmax = max(lengths)
    center = (Lmax + 1) / 2

    fig, axes = plt.subplots(len(lengths), 1, figsize=(7.2, 1.42 * len(lengths) + 0.9),
                             sharex=True, gridspec_kw=dict(hspace=0.42))
    fig.subplots_adjust(left=0.15, right=0.84 if mode == "freq" else 0.97,
                        top=0.885, bottom=0.07)

    for ax, L in zip(axes, lengths):
        s = summary[summary.L == L].sort_values("pos")
        off = (Lmax - L) / 2
        x = s.pos.values + off
        n = int(s.n.iloc[0])

        # soft band behind the central region (5 central columns)
        ax.axvspan(center - 2.5, center + 2.5, color="#fbf3ea", zorder=0, lw=0)
        ax.axvline(center, color="#d9c6b0", lw=0.7, ls=(0, (3, 3)), zorder=0.5)
        for yv in (25, 50, 75):
            ax.axhline(yv, color=GRID, lw=0.6, zorder=0.6)

        if mode == "freq":
            ax.bar(x, s.freq, width=0.74, color=CMAP(NORM(s.freq)),
                   edgecolor="white", linewidth=0.6, zorder=2)
            for xi, f in zip(x, s.freq):
                ax.text(xi, f + 4, f"{f:.0f}",
                        ha="center", va="bottom", fontsize=6.6,
                        color=INK if f >= 50 else MUTED, zorder=4,
                        fontweight="bold" if f >= 75 else "normal")
        else:
            bottom = np.zeros(len(s))
            for col, c in (("only_a", ALPHA_C), ("both", BOTH_C), ("only_b", BETA_C)):
                ax.bar(x, s[col], bottom=bottom, width=0.74, color=c,
                       edgecolor="white", linewidth=0.5, zorder=2)
                bottom += s[col].values
            for xi, f in zip(x, s.freq):
                ax.text(xi, f + 4, f"{f:.0f}", ha="center", va="bottom",
                        fontsize=6.6, color=INK if f >= 50 else MUTED, zorder=4)

        # P1..PΩ labels right below each bar
        for xi, p in zip(x, s.pos):
            lab = "PΩ" if p == L else f"P{p}"
            anchor = p in (2, L)
            ax.text(xi, -9, lab, ha="center", va="top", fontsize=6.6,
                    color="#b07b3c" if anchor else MUTED,
                    fontweight="bold" if anchor else "normal",
                    transform=ax.transData, clip_on=False)

        # panel title on the left
        ax.text(-0.155, 0.62, f"{L}-mer", transform=ax.transAxes, ha="left",
                va="center", fontsize=12, fontweight="bold", color=INK)
        mean_res = per_struct[per_struct.L == L].n_contact.mean()
        ax.text(-0.155, 0.30, f"n = {n}", transform=ax.transAxes, ha="left",
                va="center", fontsize=8, color=MUTED)
        ax.text(-0.155, 0.08, f"{mean_res:.1f} res/TCR", transform=ax.transAxes,
                ha="left", va="center", fontsize=7, color=MUTED)

        ax.set_ylim(0, 112)
        ax.set_yticks([0, 50, 100])
        ax.set_yticklabels(["0", "50", "100%"])
        ax.tick_params(axis="y", length=2, labelsize=7, colors=MUTED)
        ax.tick_params(axis="x", length=0, labelbottom=False)
        for sp in ("top", "right", "bottom"):
            ax.spines[sp].set_visible(False)
        ax.spines["left"].set_color("#bdbdbd")
        ax.spines["left"].set_bounds(0, 100)
        if n == 1:
            ax.text(0.995, 0.92, "n = 1: footprint of a single structure",
                    transform=ax.transAxes, ha="right", va="top",
                    fontsize=6.5, style="italic", color=MUTED)

    axes[0].set_xlim(0.4, Lmax + 0.6)

    fig.text(0.15, 0.968, "TCR–peptide contacts per position",
             fontsize=13, fontweight="bold", color=INK, ha="left")
    sub = (f"% of structures in which each position contacts the TCR · {per_struct.pdb_id.nunique()} "
           "TCR:pMHC complexes\ncentered peptides · contact = ≥ 2 atoms within 4 Å")
    fig.text(0.15, 0.954, sub, fontsize=7.4, color=MUTED, ha="left", va="top", linespacing=1.5)
    fig.text(0.15, 0.02, "P2 and PΩ (highlighted): canonical MHC-I anchors · "
             "light band = 5 central positions",
             fontsize=6.6, color=MUTED, ha="left")

    if mode == "freq":
        cax = fig.add_axes([0.875, 0.36, 0.016, 0.3])
        cb = fig.colorbar(mpl.cm.ScalarMappable(NORM, CMAP), cax=cax)
        cb.outline.set_visible(False)
        cb.set_ticks([0, 50, 100])
        cb.ax.tick_params(labelsize=7, length=2, colors=MUTED)
        cb.set_label("% of structures", fontsize=7.5, color=INK)
    else:
        fig.legend(handles=[Patch(color=ALPHA_C, label="TCRα only"),
                            Patch(color=BOTH_C, label="α e β"),
                            Patch(color=BETA_C, label="TCRβ only")],
                   loc="upper left", bbox_to_anchor=(0.14, 0.926), ncol=3,
                   frameon=False, fontsize=7.5, handlelength=1.0, columnspacing=1.0)

    for ext in ("png", "pdf", "svg"):
        fig.savefig(f"{out}.{ext}", dpi=400 if ext == "png" else None,
                    facecolor="white")
    plt.close(fig)
    print("saved:", out)


def main():
    plt.rcParams.update(RC)
    df = pd.read_csv(IN_CSV)
    summary = summarize(df)
    per_struct = (df.groupby(["pdb_id", "peptide_len"]).contact.sum()
                  .rename("n_contact").reset_index().rename(columns={"peptide_len": "L"}))
    draw(summary, per_struct, "freq", OUT)
    draw(summary, per_struct, "alpha_beta", OUT + "_alpha_beta")
    summary.to_csv(OUTDIR / "peptide_tcr_contact_frequency.csv", index=False)


if __name__ == "__main__":
    main()
