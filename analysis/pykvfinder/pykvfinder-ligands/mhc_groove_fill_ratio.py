"""
MHC Groove Fill Ratio Analysis
Compares the groove cavity WITHOUT peptide/ligand (mhc_only) with the SAME
structure WITH peptide/ligand present (mhc_all), calculating how much the
groove is "filled" by the content.

When multiple cavity_id pass the spatial filter in the same structure,
they are aggregated by sum (fragmented pocket treated as a whole):
  - volume, area           -> sum
  - max_depth               -> maximum across cavities
  - avg_depth, avg_hydropathy -> volume-weighted average across cavities
  - min_dist_to_peptide_ca  -> minimum across cavities
  - cavity_id               -> concatenated (e.g. "KAA,KAB") for traceability

Metrics computed per structure (only vs all):
  - fill_ratio        = volume_all / volume_only
  - volume_buried     = volume_only - volume_all
  - area_ratio        = area_all / area_only
  - depth_ratio       = max_depth_all / max_depth_only
  - delta_avg_depth   = avg_depth_all - avg_depth_only
  - delta_hydropathy  = avg_hydropathy_all - avg_hydropathy_only
  - cavity_disappeared: True when there is no cavity in mhc_all (the peptide
    occupies ~100% of the groove) -> fill_ratio is NaN in these cases (not 0/inf)

Usage:
    python mhc_groove_fill_ratio.py \\
        --cavities-only  kvfinder_mhc_only/groove_cavities_summary.csv \\
        --cavities-all   kvfinder_mhc_all/groove_cavities_summary.csv \\
        --annotations    pdb_mhc_annotations_filtered.csv \\
        [--cavities-only-afdb  afdb_only_summary.csv] \\
        [--cavities-all-afdb   afdb_all_summary.csv] \\
        [--annotations-afdb    afdb_filter1_annotation.csv] \\
        [--output-prefix output/mhc_fill_ratio] \\
        [--no-html] \\
        [--no-static]
"""

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
import matplotlib.patches as mpatches
import matplotlib.lines as mlines
import plotly.graph_objects as go
from matplotlib.offsetbox import AnchoredOffsetbox, DrawingArea, HPacker, TextArea, VPacker


# ── Estilo global (Nature-style, igual ao violin.py / visualize-v3.py) ───────

BASE_FONT_SIZE = 14  # NOVO: aumentado de 9 -> 12 -> 14 (decisao do usuario, 2026-09-09)


def apply_nature_style(base_font_size=BASE_FONT_SIZE):
    # NOVO: rcParams alinhados a plot_scatter_universal.py (ver CLAUDE.md,
    # "Convenção visual única para todo plot...").
    plt.rcParams.update({
        "figure.dpi": 120,
        "savefig.dpi": 300,
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"],
        "font.size": base_font_size,
        "axes.titlesize": base_font_size + 1,
        "axes.titleweight": "bold",
        "axes.labelsize": base_font_size,
        "xtick.labelsize": base_font_size - 1,
        "ytick.labelsize": base_font_size - 1,
        "legend.fontsize": base_font_size - 1,
        "legend.frameon": False,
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
        "svg.fonttype": "none",
        "figure.facecolor": "white",
        "axes.facecolor": "white",
    })


# NOVO: legenda manual via offsetbox, mesma técnica de plot_scatter_universal.py
# (quadrados de cor, sem moldura).
def build_manual_legend(ax, sections, swatch_size=11, font_size=None, item_sep=5,
                         loc="upper left", bbox_to_anchor=(1.02, 1.0)):
    fontsize = font_size or plt.rcParams["font.size"]
    rows = []
    for title, entries in sections:
        title_box = TextArea(title, textprops=dict(fontsize=fontsize, fontweight="bold"))
        rows.append(HPacker(children=[title_box], align="left", pad=0, sep=0))
        for entry in entries:
            da = DrawingArea(swatch_size, swatch_size, 0, 0)
            rect = mpatches.Rectangle((0, 0), swatch_size, swatch_size,
                                       facecolor=entry["fill"], edgecolor=entry["edge"], linewidth=1.2)
            da.add_artist(rect)
            text_box = TextArea(entry["label"], textprops=dict(fontsize=fontsize))
            rows.append(HPacker(children=[da, text_box], align="center", pad=0, sep=item_sep))
    vbox = VPacker(children=rows, align="left", pad=0, sep=4)
    anchored = AnchoredOffsetbox(loc=loc, child=vbox, pad=0, frameon=False,
                                  bbox_to_anchor=bbox_to_anchor, bbox_transform=ax.transAxes, borderpad=0)
    ax.add_artist(anchored)
    return anchored


# ── CLI ──────────────────────────────────────────────────────────────────────

def parse_args():
    parser = argparse.ArgumentParser(
        description="MHC groove fill ratio: mhc_only (empty) vs mhc_all (with peptide/ligand).",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    # PDB (required)
    parser.add_argument("--cavities-only", required=True, metavar="CSV",
        help="groove_cavities_summary.csv from the mhc_only folder (PDB, empty groove).")
    parser.add_argument("--cavities-all", required=True, metavar="CSV",
        help="groove_cavities_summary.csv from the mhc_all folder (PDB, with peptide/ligand).")
    parser.add_argument("--annotations", "-a", required=True, metavar="CSV",
        help="pdb_mhc_annotations_filtered.csv (columns: pdb_id, mapped_class, "
             "mapped_superclass, binder, ligand, gene_name).")
    # AFDB (optional, trio: all three required together)
    parser.add_argument("--cavities-only-afdb", metavar="CSV", default=None,
        help="groove_cavities_summary.csv AFDB (mhc_only). Optional.")
    parser.add_argument("--cavities-all-afdb", metavar="CSV", default=None,
        help="groove_cavities_summary.csv AFDB (mhc_all). Optional.")
    parser.add_argument("--annotations-afdb", metavar="CSV", default=None,
        help="afdb_filter1_annotation.csv. Optional.")
    # General options
    parser.add_argument("--exclude-fill-ratio-one", action="store_true",
        help="Remove structures with fill_ratio == 1 (no volume change between "
             "mhc_only and mhc_all) before analyses and plots.")
    parser.add_argument("--output-prefix", "-o", default="output/mhc_fill_ratio", metavar="PREFIX",
        help="Prefix for the output files.")
    parser.add_argument("--no-html", action="store_true",
        help="Skip generating the interactive HTML (Plotly).")
    parser.add_argument("--no-static", action="store_true",
        help="Skip generating static files (PNG/PDF).")
    # NOVO: exclusão de outliers confirmados manualmente (mesmo padrão de violin.py)
    parser.add_argument("--exclude_ids", default=None,
        help="Comma-separated pdb_id list to drop before analyses/plots.")
    # NOVO: exclusão de classes inteiras (mesmo padrão de violin.py)
    parser.add_argument("--exclude_class", default=None,
        help="Comma-separated mapped_class list to drop before analyses/plots (e.g. 'CD SC,CD chimera').")
    return parser.parse_args()


# ── Palettes (same as the scatter script, for visual consistency) ──────────

# NOVO: paleta alinhada a plot_scatter_universal.py::COLOR_CLASS (chave é
# "OMCP", não "CD chimera" -- ver CLAUDE.md).
COLOR_CLASS = {
    "HLA Class Ia":     "#2878C8",
    "HLA Class Ib":     "#6BAEE0",
    "HLA Class Ia SC":  "#AAD0F0",
    "CD1":              "#C84820",
    "CD SC":            "#E07860",
    "OMCP":             "#F0A890",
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
FALLBACK_COLOR = "#888888"

# NOVO: ordem canônica de classe/família MHC (ver CLAUDE.md, "Convenção
# visual única para todo plot..."). Substitui o ORDERED_CLASSES antigo
# (mesma lista mas com MR1/MR1 SC trocados de posição).
CLASS_ORDER_CANONICAL = [
    "HLA Class Ia", "HLA Class Ia SC",
    "HLA Class Ib",
    "MR1", "MR1 SC",
    "CD1", "CD SC", "CD chimera",
    "EPCR",
    "ZAG",
    "HFE",
    "FcRn",
    "MIC",
    "ULBP",
    "UL18",
    "OMCP",
    "2L",
]


def order_classes_canonical(classes) -> list:
    present = set(classes)
    ordered = [c for c in CLASS_ORDER_CANONICAL if c in present]
    ordered += sorted(present - set(ordered))
    return ordered

COLOR_STATUS = {
    "binder + ligand":  "#E06010",
    "binder only":      "#2878C8",
    "ligand only":      "#158060",
    "no contacts":      "#808078",
    "unknown":          "#C0C0B8",
}

SOURCE_STYLE = {
    "PDB":  ("o", "circle",      "PDB"),
    "AFDB": ("^", "triangle-up", "AFDB"),
}

# NOVO: derivada de CLASS_ORDER_CANONICAL (invertida -- violino horizontal
# desenha da base pro topo, ver CLAUDE.md). Preenchimento e cor solida opaca
# da classe (COLOR_CLASS) com borda preta, igual ao PNG de referência de
# helices/legacy_dssp/plots/output/ (ver CLAUDE.md, "Estilo de violin plot").
ORDERED_CLASSES = list(reversed(CLASS_ORDER_CANONICAL))


# ── Binding status (same logic as the scatter script) ────────────────────────

def classify_binding(row) -> str:
    b = str(row.get("binder", "")).strip().lower()
    l = str(row.get("ligand", "")).strip().lower()
    if b == "yes" and l == "yes":
        return "binder + ligand"
    if b == "yes" and l == "no":
        return "binder only"
    if b == "no" and l == "yes":
        return "ligand only"
    if b == "no" and l == "no":
        return "no contacts"
    return "unknown"


# ── ID extraction (handles both naming schemes: _mhc_all_aligned / _mhc_groove_aligned) ──

def extract_pdb_id(structure_col: pd.Series) -> pd.Series:
    """Extract the pdb_id regardless of suffix (_mhc_all_aligned or _mhc_groove_aligned)."""
    return structure_col.str.extract(r"^([^_]+)")[0].str.upper()


def extract_afdb_id(structure_col: pd.Series) -> pd.Series:
    """Extract UniProt ID from AFDB names (AF_XXXXX_... or AF-XXXXX-...)."""
    return structure_col.str.upper().str.extract(r"AF[_-]([A-Z0-9]+)[_-]")[0]


# ── Aggregation per structure (sum of fragmented cavities) ───────────────────

def aggregate_cavities(df: pd.DataFrame, id_col: str) -> pd.DataFrame:
    """
    Aggregate multiple cavity_id from the same structure into one row:
      volume, area           -> sum
      max_depth               -> maximum
      avg_depth, avg_hydropathy -> volume-weighted average
      min_dist_to_peptide_ca  -> minimum
      cavity_id               -> concatenated
    """
    def _weighted_avg(sub, col):
        w = sub["volume"]
        if w.sum() == 0:
            return np.nan
        return np.average(sub[col], weights=w)

    rows = []
    for key, sub in df.groupby(id_col, dropna=False):
        rows.append({
            id_col: key,
            "volume": sub["volume"].sum(),
            "area": sub["area"].sum(),
            "max_depth": sub["max_depth"].max(),
            "avg_depth": _weighted_avg(sub, "avg_depth"),
            "avg_hydropathy": _weighted_avg(sub, "avg_hydropathy"),
            "min_dist_to_peptide_ca": sub["min_dist_to_peptide_ca"].min(),
            "n_cavities": len(sub),
            "cavity_ids": ",".join(sub["cavity_id"].astype(str)),
        })
    return pd.DataFrame(rows)


# ── Loading ───────────────────────────────────────────────────────────────────

def load_pdb_side(cavities_path: str, side_label: str) -> pd.DataFrame:
    cav = pd.read_csv(cavities_path)
    cav["pdb_id"] = extract_pdb_id(cav["structure"])
    agg = aggregate_cavities(cav, "pdb_id")
    agg = agg.add_suffix(f"_{side_label}").rename(columns={f"pdb_id_{side_label}": "pdb_id"})
    return agg


def load_afdb_side(cavities_path: str, side_label: str) -> pd.DataFrame:
    cav = pd.read_csv(cavities_path)
    cav["pdb_id"] = extract_afdb_id(cav["structure"])
    agg = aggregate_cavities(cav, "pdb_id")
    agg = agg.add_suffix(f"_{side_label}").rename(columns={f"pdb_id_{side_label}": "pdb_id"})
    return agg


def load_annotations_pdb(path: str) -> pd.DataFrame:
    ann = pd.read_csv(path)
    ann["pdb_id"] = ann["pdb_id"].str.upper()
    ann["binding_status"] = ann.apply(classify_binding, axis=1)
    cols = ["pdb_id", "mapped_class", "mapped_superclass", "binding_status"]
    if "gene_name" in ann.columns:
        cols.append("gene_name")
    return ann[cols]


def load_annotations_afdb(path: str) -> pd.DataFrame:
    ann = pd.read_csv(path)
    id_col = "pdb_id" if "pdb_id" in ann.columns else ann.columns[0]
    ann = ann.rename(columns={id_col: "pdb_id"})
    ann["pdb_id"] = (
        ann["pdb_id"].str.upper().str.extract(r"AF[_-]([A-Z0-9]+)[_-]")[0]
        .fillna(ann["pdb_id"].str.upper())
    )
    cols = ["pdb_id", "mapped_class", "mapped_superclass"]
    if "gene_name" in ann.columns:
        cols.append("gene_name")
    ann = ann[cols].copy()
    ann["binding_status"] = "no contacts"
    return ann


# ── Fill ratio metric calculations ────────────────────────────────────────────

def compute_fill_metrics(merged: pd.DataFrame) -> pd.DataFrame:
    df = merged.copy()

    df["cavity_disappeared"] = df["volume_all"].isna() | (df["volume_all"] == 0)

    with np.errstate(divide="ignore", invalid="ignore"):
        df["fill_ratio"] = np.where(
            df["cavity_disappeared"], np.nan, df["volume_all"] / df["volume_only"]
        )
        df["area_ratio"] = np.where(
            df["cavity_disappeared"], np.nan, df["area_all"] / df["area_only"]
        )
        df["depth_ratio"] = np.where(
            df["cavity_disappeared"], np.nan, df["max_depth_all"] / df["max_depth_only"]
        )

    df["volume_buried"] = df["volume_only"] - df["volume_all"].fillna(0)
    df["delta_avg_depth"] = df["avg_depth_all"] - df["avg_depth_only"]
    df["delta_max_depth"] = df["max_depth_all"] - df["max_depth_only"]
    df["delta_hydropathy"] = df["avg_hydropathy_all"] - df["avg_hydropathy_only"]

    return df


# NOVO: ordem canonica e paleta por proteina (gene_name), copiadas de
# mhc_groove_cavity_characterization.py (decisao do usuario, 2026-11-19).
GENE_ORDER_CANONICAL = [
    "HLA-A", "HLA-B", "HLA-C", "HLA-E", "HLA-F", "HLA-G",
    "MR1", "CD1a", "CD1b", "CD1c", "CD1d", "CD1e",
    "EPCR", "ZAG", "HFE", "FcRn", "MICA", "MICB", "ULBP", "UL18", "OMCP", "2L",
]


def order_genes_canonical(genes) -> list:
    present = set(genes)
    has_unknown = "unknown" in present
    present.discard("unknown")
    ordered = [g for g in GENE_ORDER_CANONICAL if g in present]
    ordered += sorted(present - set(ordered))
    if has_unknown:
        ordered.append("unknown")
    return ordered


def build_gene_palette(genes_ordered: list) -> dict:
    # tab20 igual ao de mhc_groove_cavity_characterization.py; ULBP/CD1e (ausentes
    # nos plots de cavidade vazia) recebem cores extras de tab20b pra nao deslocar as demais.
    genes = [g for g in genes_ordered if g != "unknown"]
    extras = [g for g in genes if g in ("ULBP", "CD1e")] if len(genes) > 20 else []
    main = [g for g in genes if g not in extras]
    cmap = plt.get_cmap("tab20", max(len(main), 1))
    palette = {g: mcolors.to_hex(cmap(i)) for i, g in enumerate(main)}
    cmap_b = plt.get_cmap("tab20b")
    for k, g in enumerate(extras):
        palette[g] = mcolors.to_hex(cmap_b(k * 4))
    palette["unknown"] = "#C0C0B8"
    return palette


def _grouping(df, sub_for_order, by):
    if by == "gene":
        order = order_genes_canonical(sub_for_order["gene_name"].dropna().unique())
        return "gene_name", build_gene_palette(order), order, "Protein", "Protein", "_by_gene"
    return None


# ── Plots ──────────────────────────────────────────────────────────────────

# NOVO: figura quadrada + bbox de eixos com espaço reservado pra legenda à
# direita, mesmo layout de plot_scatter_universal.py.
FIG_W = 7
FIG_H = 5.42  # NOVO: reduzido de 6.25 pra bater a altura dos violin plots (decisao do usuario, 2026-09-09)
AXES_BBOX_LEGEND_OUT = (0.07, 0.13, 0.64, 0.82)


def plot_scatter_only_vs_all(df: pd.DataFrame, output_prefix: str, static=True, html=True, by="class"):
    """Scatter volume_only (x) vs volume_all (y), with y=x line. Color = mapped_class."""
    if by == "gene":
        group_col, palette, classes_ordered, legend_title, _, name_suffix = _grouping(df, df, by)
    else:
        group_col, palette, legend_title, name_suffix = "mapped_class", COLOR_CLASS, "MHC Family/Group", ""
        classes_ordered = order_classes_canonical(df["mapped_class"].dropna().unique())
    max_vol = np.nanmax([df["volume_only"].max(), df["volume_all"].fillna(0).max()]) * 1.05

    if static:
        fig = plt.figure(figsize=(FIG_W, FIG_H))
        ax = fig.add_axes(AXES_BBOX_LEGEND_OUT)
        for cls in classes_ordered:
            color = palette.get(cls, FALLBACK_COLOR)
            for source, (mmarker, _, _) in SOURCE_STYLE.items():
                sub = df[(df[group_col] == cls) & (df["source"] == source)]
                if sub.empty:
                    continue
                y_vals = sub["volume_all"].fillna(0)
                if source == "AFDB":
                    ax.scatter(sub["volume_only"], y_vals, facecolors="white",
                               edgecolors=color, marker=mmarker, s=35, linewidths=0.8, zorder=3)
                else:
                    ax.scatter(sub["volume_only"], y_vals, c=color, marker=mmarker,
                               s=32, alpha=1.0, linewidths=0, zorder=3)

        ax.plot([0, max_vol], [0, max_vol], color="#aaaaaa", lw=1, ls="--", zorder=1,
                label="y = x (no filling)")
        ax.set_xlabel("empty groove volume — mhc_only (Å³)")
        ax.set_ylabel("occupied groove volume — mhc_all (Å³)")
        # NOVO: título loc="left", mesmo padrão de plot_scatter_universal.py.
        ax.set_title("Groove filling: mhc_only vs mhc_all", pad=10, loc="left")
        ax.set_xlim(0, max_vol)
        ax.set_ylim(0, max_vol)

        legend_entries = [
            {
                "label": c,  # NOVO: removido "(n=...)" da legenda (decisao do usuario, 2026-09-09)
                "fill": palette.get(c, FALLBACK_COLOR),
                "edge": palette.get(c, FALLBACK_COLOR),
            }
            for c in classes_ordered
        ]
        leg1 = build_manual_legend(ax, [(legend_title, legend_entries)],
                                    font_size=8, loc="upper left", bbox_to_anchor=(1.02, 1.0))

        sources_present = df["source"].unique()
        legend_source = []
        if by == "gene" and len(sources_present) < 2:
            sources_present = []  # NOVO: legenda Source so quando ha mais de uma fonte (evita colisao com a legenda longa de proteinas)
        for src, (mmarker, _, label) in SOURCE_STYLE.items():
            if src not in sources_present:
                continue
            if src == "AFDB":
                h = mlines.Line2D([], [], color="#555555", marker=mmarker, linestyle="None",
                                   markersize=7, markerfacecolor="white", markeredgewidth=1.0, label=label)
            else:
                h = mlines.Line2D([], [], color="#555555", marker=mmarker, linestyle="None",
                                   markersize=6, label=label)
            legend_source.append(h)
        # NOVO: sem moldura (legend.frameon=False via rcParams), mesmo estilo do universal.
        if legend_source:
            leg2 = ax.legend(handles=legend_source, bbox_to_anchor=(1.02, 0.0), loc="lower left",
                              fontsize=8, title="Source", title_fontsize=8)
            ax.add_artist(leg2)
        else:
            leg2 = None

        out = f"{output_prefix}_only_vs_all{name_suffix}"
        plt.savefig(f"{out}.png", dpi=300, bbox_inches="tight", bbox_extra_artists=[a for a in (leg1, leg2) if a is not None])
        plt.savefig(f"{out}.pdf", bbox_inches="tight", bbox_extra_artists=[a for a in (leg1, leg2) if a is not None])
        plt.close()
        print(f"Figures saved: {out}.png / .pdf")

    if html:
        fig = go.Figure()
        for cls in classes_ordered:
            color = palette.get(cls, FALLBACK_COLOR)
            for source, (_, plotly_sym, _) in SOURCE_STYLE.items():
                sub = df[(df[group_col] == cls) & (df["source"] == source)]
                if sub.empty:
                    continue
                marker_cfg = (
                    dict(color="white", size=8, symbol=plotly_sym, line=dict(width=1.2, color=color))
                    if source == "AFDB"
                    else dict(color=color, size=8, symbol=plotly_sym)
                )
                fig.add_trace(go.Scatter(
                    x=sub["volume_only"], y=sub["volume_all"].fillna(0),
                    mode="markers", name=f"{cls} ({source})",
                    marker=marker_cfg,
                    customdata=sub[["pdb_id", "fill_ratio", "cavity_disappeared", "binding_status"]].values,
                    hovertemplate=(
                        "<b>%{customdata[0]}</b><br>"
                        "Volume only: %{x:.1f} Å³<br>"
                        "Volume all: %{y:.1f} Å³<br>"
                        "Fill ratio: %{customdata[1]:.3f}<br>"
                        "Cavity disappeared: %{customdata[2]}<br>"
                        "Binding: %{customdata[3]}<extra></extra>"
                    ),
                ))
        fig.add_trace(go.Scatter(x=[0, max_vol], y=[0, max_vol], mode="lines",
                                   line=dict(color="#aaaaaa", dash="dash"), name="y = x", hoverinfo="skip"))
        fig.update_layout(
            title="Groove filling: mhc_only vs mhc_all",
            xaxis_title="empty groove volume — mhc_only (Å³)",
            yaxis_title="occupied groove volume — mhc_all (Å³)",
            width=1000, height=850, plot_bgcolor="white", paper_bgcolor="white",
        )
        out = f"{output_prefix}_only_vs_all{name_suffix}.html"
        fig.write_html(out)
        print(f"Interactive HTML saved: {out}")


def plot_fill_ratio_violin(df: pd.DataFrame, output_prefix: str, static=True, html=True, by="class"):
    """Violin plot of fill_ratio by class (static via matplotlib, interactive via Plotly)."""
    sub = df.dropna(subset=["fill_ratio"])
    # NOVO: mesma ordem fixa/biologica de helices/legacy_dssp/plots/violin.py (so as classes
    # presentes no dataset, na ordem de ORDERED_CLASSES), em vez de por frequencia.
    if by == "gene":
        group_col, palette, classes_ordered, _, ylab, name_suffix = _grouping(df, sub, by)
    else:
        group_col, palette, ylab, name_suffix = "mapped_class", COLOR_CLASS, "Family/Group", ""
        classes_ordered = [c for c in ORDERED_CLASSES if c in sub["mapped_class"].dropna().unique()]
    if not classes_ordered:
        print("Warning: no valid fill_ratio data for the violin plot.")
        return

    if static:
        # NOVO: violin horizontal (classe no eixo Y, valor no eixo X), mesmo
        # padrao de helices/legacy_dssp/plots/violin.py::plot_generic_violin/draw_violin.
        # NOVO: piso de altura levantado de 4.5 -> 5.04 -> 5.36 (== altura
        # dos violin plots de helice em helices/current/violins/, 13
        # classes: 0.32*13+1.2) para que completo e excl1 saiam com a mesma
        # altura entre si E consistente com os demais grupos de violin plot
        # do projeto -- decisao do usuario, 2026-09-09.
        fig_height = max(5.36, 0.32 * len(classes_ordered) + 1.2)
        fig, ax = plt.subplots(figsize=(5.5, fig_height))  # NOVO: largura reduzida de 7 (decisao do usuario, 2026-09-09)
        positions = range(len(classes_ordered))
        for pos, cls in zip(positions, classes_ordered):
            vals = sub.loc[sub[group_col] == cls, "fill_ratio"].values
            fill = palette.get(cls, FALLBACK_COLOR)
            vp = ax.violinplot(vals, positions=[pos], vert=False,
                                widths=0.8, showmedians=True, showextrema=True)
            for body in vp["bodies"]:
                body.set_facecolor(fill)
                body.set_edgecolor("black")
                body.set_linewidth(0.9)
                body.set_alpha(1.0)
            for key in ("cmedians", "cmins", "cmaxes", "cbars"):
                if key in vp:
                    vp[key].set_color("black")
                    vp[key].set_linewidth(1.0)
            # NOVO: tracos pontilhados de Q1/Q3, mesmo padrao de draw_violin (violin_universal.py).
            if len(vals) >= 2:
                q1, q3 = np.percentile(vals, [25, 75])
                for q in (q1, q3):
                    ax.plot([q, q], [pos - 0.15, pos + 0.15],
                            color="black", linestyle=":", linewidth=1.0, alpha=0.8)

        ax.set_ylim(-0.6, len(classes_ordered) - 1 + 0.6)
        ax.set_yticks(list(positions))
        ax.set_yticklabels(classes_ordered, fontsize=BASE_FONT_SIZE - 1)
        ax.set_ylabel(ylab, fontsize=BASE_FONT_SIZE + 1)
        ax.set_xlabel("Residual cavity ratio", fontsize=BASE_FONT_SIZE + 1)  # NOVO: renomeado (decisao do usuario, 2026-09-09)
        ax.axvline(1.0, color="#aaaaaa", lw=1, ls="--")
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        fig.suptitle("Residual cavity ratio", fontsize=BASE_FONT_SIZE + 4,
                     fontweight="bold", y=1.02)
        plt.tight_layout()
        out = f"{output_prefix}_fill_ratio_violin{name_suffix}"
        plt.savefig(f"{out}.png", dpi=300, bbox_inches="tight")
        plt.savefig(f"{out}.pdf", bbox_inches="tight")
        plt.close()
        print(f"Figures saved: {out}.png / .pdf")

    if html:
        fig = go.Figure()
        for cls in classes_ordered:
            grp = sub[sub[group_col] == cls]
            color = palette.get(cls, FALLBACK_COLOR)
            fig.add_trace(go.Violin(
                y=grp["fill_ratio"],
                name=cls,
                line_color=color,
                fillcolor=color,
                opacity=0.5,
                width=1.6,                 # wider violin body
                points="all",              # show ALL points, not just outliers
                jitter=0.4,
                pointpos=0,
                marker=dict(size=5, color="#333333", opacity=0.7),
                box_visible=True,
                meanline_visible=True,
                customdata=grp[["pdb_id", "source", "binding_status",
                                 "volume_only", "volume_all"]].values,
                hovertemplate=(
                    "<b>%{customdata[0]}</b> (%{customdata[1]})<br>"
                    "fill_ratio: %{y:.4f}<br>"
                    "volume_only: %{customdata[3]:.1f} Å³<br>"
                    "volume_all: %{customdata[4]:.1f} Å³<br>"
                    "binding: %{customdata[2]}<extra></extra>"
                ),
            ))
        fig.add_hline(y=1.0, line_dash="dash", line_color="#aaaaaa", line_width=0.8)
        fig.update_layout(
            title="Residual cavity ratio",  # NOVO: renomeado (decisao do usuario, 2026-09-09)
            yaxis_title="Residual cavity ratio",
            violinmode="group",
            violingap=0.05,
            violingroupgap=0,
            width=max(700, len(classes_ordered) * 140), height=650,
            plot_bgcolor="white", paper_bgcolor="white",
            showlegend=False,
        )
        out = f"{output_prefix}_fill_ratio_violin{name_suffix}.html"
        fig.write_html(out)
        print(f"Interactive HTML saved: {out}")


# ── Wide summary table (same format used in visualize-v3.py) ────────────────

METRIC_PREFIXES = {
    "fill_ratio":       "fr",
    "volume_buried":    "vb",
    "area_ratio":       "ar",
    "depth_ratio":      "dr",
    "delta_avg_depth":  "dad",
    "delta_hydropathy": "dh",
}


def build_wide_stats(df: pd.DataFrame, metrics: dict = METRIC_PREFIXES) -> pd.DataFrame:
    """
    One row per (mapped_class, source), with `n` (total structures in the
    group) followed by, for each metric, its own {prefix}_mean, _std, _min,
    _min_pdb, _max, _max_pdb — computed only over the non-NaN rows for that
    metric (so `n` may exceed the number of values behind a given metric's
    mean/min/max, e.g. for ratio metrics that are NaN when
    cavity_disappeared is True).
    """
    rows = []
    for (cls, source), g in df.groupby(["mapped_class", "source"], dropna=False):
        row = {"mapped_class": cls, "source": source, "n": len(g)}
        for metric, prefix in metrics.items():
            sub = g.dropna(subset=[metric])
            if sub.empty:
                row[f"{prefix}_mean"] = np.nan
                row[f"{prefix}_std"] = np.nan
                row[f"{prefix}_min"] = np.nan
                row[f"{prefix}_min_pdb"] = None
                row[f"{prefix}_max"] = np.nan
                row[f"{prefix}_max_pdb"] = None
            else:
                idx_min = sub[metric].idxmin()
                idx_max = sub[metric].idxmax()
                row[f"{prefix}_mean"] = sub[metric].mean()
                row[f"{prefix}_std"] = sub[metric].std()
                row[f"{prefix}_min"] = sub.loc[idx_min, metric]
                row[f"{prefix}_min_pdb"] = sub.loc[idx_min, "pdb_id"]
                row[f"{prefix}_max"] = sub.loc[idx_max, metric]
                row[f"{prefix}_max_pdb"] = sub.loc[idx_max, "pdb_id"]
        rows.append(row)

    out = pd.DataFrame(rows).set_index(["mapped_class", "source"])
    num_cols = [c for c in out.columns if not c.endswith("_pdb") and c != "n"]
    out[num_cols] = out[num_cols].round(3)
    return out


# ── Tabular outputs ─────────────────────────────────────────────────────────────

# Metrics that get per-class n/mean/std/median/min/max stats, each with the
# pdb_id responsible for the min and the max.
METRIC_LABELS = {
    "fill_ratio":       "fill_ratio (volume_all / volume_only)",
    "volume_buried":    "volume_buried (Å³)",
    "area_ratio":       "area_ratio (area_all / area_only)",
    "depth_ratio":      "depth_ratio (max_depth_all / max_depth_only)",
    "delta_avg_depth":  "delta_avg_depth (Å)",
    "delta_hydropathy": "delta_hydropathy",
}


def compute_metric_stats(df: pd.DataFrame, metric: str) -> pd.DataFrame:
    """
    Per-mapped_class stats for `metric`: n, mean, std, median, min, min_pdb,
    max, max_pdb. Rows with NaN in `metric` or `mapped_class` are dropped
    before grouping. In case of a tie for min/max, the first pdb_id found
    (order of appearance in `df`) is reported, consistent with pandas'
    idxmin/idxmax behavior.
    """
    sub = df.dropna(subset=[metric, "mapped_class"])
    if sub.empty:
        return pd.DataFrame()

    base = (
        sub.groupby("mapped_class")[metric]
        .agg(n="count", mean="mean", std="std", median="median", min="min", max="max")
        .round(3)
    )

    def _extremes(group: pd.DataFrame) -> pd.Series:
        idx_min = group[metric].idxmin()
        idx_max = group[metric].idxmax()
        return pd.Series({
            "min_pdb": group.loc[idx_min, "pdb_id"],
            "max_pdb": group.loc[idx_max, "pdb_id"],
        })

    extremes = sub.groupby("mapped_class").apply(_extremes)
    stats = base.join(extremes)
    return stats[["n", "mean", "std", "median", "min", "min_pdb", "max", "max_pdb"]]


def save_outputs(df: pd.DataFrame, output_prefix: str):
    cols = [
        "pdb_id", "source", "mapped_class", "mapped_superclass", "gene_name", "binding_status",
        "volume_only", "volume_all", "fill_ratio", "volume_buried", "cavity_disappeared",
        "area_only", "area_all", "area_ratio",
        "max_depth_only", "max_depth_all", "depth_ratio", "delta_max_depth",
        "avg_depth_only", "avg_depth_all", "delta_avg_depth",
        "avg_hydropathy_only", "avg_hydropathy_all", "delta_hydropathy",
        "n_cavities_only", "n_cavities_all", "cavity_ids_only", "cavity_ids_all",
    ]
    cols = [c for c in cols if c in df.columns]
    out_df = df[cols].sort_values(["source", "mapped_class", "pdb_id"])

    csv_path = f"{output_prefix}_measurements.csv"
    out_df.to_csv(csv_path, index=False)
    print(f"Measurements saved (CSV): {csv_path}")

    n_disappeared = int(df["cavity_disappeared"].sum())
    metric_stats = {
        metric: compute_metric_stats(df, metric)
        for metric in METRIC_LABELS
    }

    txt_path = f"{output_prefix}_measurements.txt"
    with open(txt_path, "w") as f:
        f.write("# MHC Groove Fill Ratio — mhc_only vs mhc_all\n")
        f.write("# fill_ratio = volume_all / volume_only (NaN when the cavity disappears in mhc_all)\n")
        f.write("# volume_buried = volume_only - volume_all (treating a missing cavity as volume 0)\n")
        f.write(f"# Structures with a fully occupied cavity (disappeared in mhc_all): {n_disappeared}\n")
        f.write("#\n")
        f.write(out_df.to_string(index=False))
        for metric, label in METRIC_LABELS.items():
            stats = metric_stats[metric]
            f.write(f"\n\n# ── {label} by class ──\n")
            if stats.empty:
                f.write("(no valid data)\n")
            else:
                f.write(stats.to_string())
    print(f"Measurements saved (TXT): {txt_path}")


# ── Main ─────────────────────────────────────────────────────────────────────

def main():
    args = parse_args()

    apply_nature_style()

    required = [("--cavities-only", args.cavities_only), ("--cavities-all", args.cavities_all),
                ("--annotations", args.annotations)]
    for label, path in required:
        if not Path(path).is_file():
            print(f"Error: file not found for {label}: {path}", file=sys.stderr)
            sys.exit(1)

    # NOVO: garante que a pasta de saída (ex: output/) exista
    output_dir = Path(args.output_prefix).parent
    if str(output_dir) not in ("", "."):
        output_dir.mkdir(parents=True, exist_ok=True)

    has_afdb = any([args.cavities_only_afdb, args.cavities_all_afdb, args.annotations_afdb])
    if has_afdb:
        afdb_required = [("--cavities-only-afdb", args.cavities_only_afdb),
                          ("--cavities-all-afdb", args.cavities_all_afdb),
                          ("--annotations-afdb", args.annotations_afdb)]
        if any(p is None for _, p in afdb_required):
            print("Error: --cavities-only-afdb, --cavities-all-afdb, and --annotations-afdb "
                  "must all be provided together.", file=sys.stderr)
            sys.exit(1)
        for label, path in afdb_required:
            if not Path(path).is_file():
                print(f"Error: file not found for {label}: {path}", file=sys.stderr)
                sys.exit(1)

    # PDB
    print(f"Loading mhc_only (PDB): {args.cavities_only}")
    only_pdb = load_pdb_side(args.cavities_only, "only")
    print(f"Loading mhc_all  (PDB): {args.cavities_all}")
    all_pdb = load_pdb_side(args.cavities_all, "all")
    print(f"Loading annotations (PDB): {args.annotations}")
    ann_pdb = load_annotations_pdb(args.annotations)

    merged_pdb = only_pdb.merge(all_pdb, on="pdb_id", how="left")
    n_no_pair = merged_pdb["volume_all"].isna().sum()
    print(f"[PDB] structures in mhc_only with no counterpart in mhc_all: {n_no_pair} "
          f"(treated as cavity_disappeared=True when missing)")

    merged_pdb = merged_pdb.merge(ann_pdb, on="pdb_id", how="left")
    merged_pdb["binding_status"] = merged_pdb["binding_status"].fillna("unknown")
    if "gene_name" not in merged_pdb.columns:
        merged_pdb["gene_name"] = "unknown"
    else:
        merged_pdb["gene_name"] = merged_pdb["gene_name"].fillna("unknown")
    merged_pdb["source"] = "PDB"

    frames = [merged_pdb]

    if has_afdb:
        print(f"Loading mhc_only (AFDB): {args.cavities_only_afdb}")
        only_afdb = load_afdb_side(args.cavities_only_afdb, "only")
        print(f"Loading mhc_all  (AFDB): {args.cavities_all_afdb}")
        all_afdb = load_afdb_side(args.cavities_all_afdb, "all")
        print(f"Loading annotations (AFDB): {args.annotations_afdb}")
        ann_afdb = load_annotations_afdb(args.annotations_afdb)

        merged_afdb = only_afdb.merge(all_afdb, on="pdb_id", how="left")
        merged_afdb = merged_afdb.merge(ann_afdb, on="pdb_id", how="left")
        if "gene_name" not in merged_afdb.columns:
            merged_afdb["gene_name"] = "unknown"
        else:
            merged_afdb["gene_name"] = merged_afdb["gene_name"].fillna("unknown")
        merged_afdb["binding_status"] = merged_afdb["binding_status"].fillna("no contacts")
        merged_afdb["source"] = "AFDB"
        frames.append(merged_afdb)

    merged_all = pd.concat(frames, ignore_index=True)
    df = compute_fill_metrics(merged_all)

    # NOVO: exclusão de outliers confirmados manualmente (ver
    # helices/helix_outlier_excluded_pdbs.csv no CLAUDE.md)
    if args.exclude_ids:
        ids_to_drop = {i.strip().upper() for i in args.exclude_ids.split(",")}
        mask = df["pdb_id"].isin(ids_to_drop)
        if mask.any():
            print(f"Excluding {mask.sum()} row(s) matching --exclude_ids: {sorted(ids_to_drop & set(df.loc[mask, 'pdb_id']))}")
        df = df[~mask]

    # NOVO: exclusão de classes inteiras (decisão do supervisor, ver CLAUDE.md)
    if args.exclude_class:
        classes_to_drop = {c.strip() for c in args.exclude_class.split(",")}
        mask = df["mapped_class"].isin(classes_to_drop)
        if mask.any():
            print(f"Excluding {mask.sum()} row(s) matching --exclude_class: {sorted(classes_to_drop)}")
        df = df[~mask]

    if args.exclude_fill_ratio_one:
        n_before = len(df)
        df = df[df["fill_ratio"] != 1].copy()
        print(f"[--exclude-fill-ratio-one] removed {n_before - len(df)} structures with fill_ratio == 1")

    print(f"\nTotal structures: {len(df)}")
    print(f"Fully occupied cavities in mhc_all: {int(df['cavity_disappeared'].sum())}")
    print(f"\nfill_ratio — describe():\n{df['fill_ratio'].describe().round(3).to_string()}")

    wide_stats = build_wide_stats(df)
    print(f"\nSummary by class and source:\n{wide_stats.to_string()}")

    if not args.no_static or not args.no_html:
        plot_scatter_only_vs_all(df, args.output_prefix,
                                  static=not args.no_static, html=not args.no_html)
        plot_fill_ratio_violin(df, args.output_prefix,
                                static=not args.no_static, html=not args.no_html)
        # NOVO: versoes por proteina (gene_name)
        plot_scatter_only_vs_all(df, args.output_prefix,
                                  static=not args.no_static, html=not args.no_html, by="gene")
        plot_fill_ratio_violin(df, args.output_prefix,
                                static=not args.no_static, html=not args.no_html, by="gene")

    save_outputs(df, args.output_prefix)


if __name__ == "__main__":
    main()
