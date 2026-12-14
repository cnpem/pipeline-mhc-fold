"""
MHC Groove Cavity Characterization (mhc_only) — v6

Portado de version3_09-07-2026/plots/mhc_groove_analysis.py, mantendo só a
Parte 1 (caracterização de cavidade do groove vazio, mhc_only). A Parte 2
(fill ratio mhc_only vs mhc_all) foi portada separadamente para
pykvfinder-ligands/mhc_groove_fill_ratio.py, já com resultados de mhc_all
rodados (ver pykvfinder-ligands/kvfinder_results_all/).

Gera:
  - _depth_vs_volume_by_class:  volume vs avg_depth, cor = mapped_class
  - _depth_vs_volume_by_status: volume vs avg_depth, cor = binding_status
  - _depth_vs_volume_by_gene:   volume vs avg_depth, cor = gene_name
  - _volume_vs_helix:  volume vs Inter-Helix Mean Nearest-Neighbor Distance
    (opcional, requer --helices)

Suporta apenas PDB (sem AFDB, ao contrário do script original).

Uso:
    python mhc_groove_cavity_characterization.py \\
        --cavities   kvfinder_results/mhc_only_groove_cavities_summary.csv \\
        --annotations /home/rocio.maidana/Documents/pMHCfold/version6/pdb_data/filter/step9/pdb/step9_annotations.csv \\
        [--helices get_mhc_helices_output.csv] \\
        [--output-prefix output/mhc_groove_cavity] \\
        [--outlier-threshold 2500] \\
        [--no-html] \\
        [--no-static] \\
        [--no-gene-plot]
"""

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import matplotlib.lines as mlines
import matplotlib.colors as mcolors
import plotly.graph_objects as go
from matplotlib.offsetbox import AnchoredOffsetbox, DrawingArea, HPacker, TextArea, VPacker


# ── Estilo global (Nature-style, igual ao violin.py) ─────────────────────────

BASE_FONT_SIZE = 14  # NOVO: aumentado de 9 (decisao do usuario, 2026-09-09, consistente com os violin plots)


def apply_nature_style(base_font_size=BASE_FONT_SIZE):
    # NOVO: rcParams alinhados a plot_scatter_universal.py (fonte, legenda sem
    # moldura, PDF com texto editável) para manter o mesmo estilo visual entre
    # os dois scripts de scatter do projeto.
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


# ── CLI ──────────────────────────────────────────────────────────────────────

def parse_args():
    parser = argparse.ArgumentParser(
        description="MHC groove cavity characterization (mhc_only, PDB).",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("--cavities", required=True, metavar="CSV",
        help="groove_cavities_summary.csv da pasta mhc_only (groove vazio).")
    parser.add_argument("--annotations", "-a", required=True, metavar="CSV",
        help="CSV de anotações (colunas: pdb_id, mapped_class, mapped_superclass, "
             "binder, ligand, gene_name) — ex: step9_annotations.csv.")
    parser.add_argument("--helices", metavar="CSV", default=None,
        help="Output do get_mhc_helices_v*.py, com colunas 'file', 'status', "
             "'helix_mean_nn_ca_dist'. Se fornecido, gera o scatterplot "
             "volume vs helix_mean_nn_ca_dist.")
    parser.add_argument("--output-prefix", "-o", default="output/mhc_groove_cavity", metavar="PREFIX",
        help="Prefixo para os arquivos de saída (default: pasta output/).")
    parser.add_argument("--outlier-threshold", type=float, default=2500.0, metavar="FLOAT",
        help="Volume (Å³) acima do qual o ponto é outlier nos plots.")
    parser.add_argument("--no-html", action="store_true",
        help="Pular geração dos HTMLs interativos (Plotly).")
    parser.add_argument("--no-static", action="store_true",
        help="Pular geração dos arquivos estáticos (PNG).")
    parser.add_argument("--no-gene-plot", action="store_true",
        help="Pular geração do plot colorido por gene_name.")
    # NOVO: exclusão de outliers confirmados manualmente (mesmo padrão de violin.py)
    parser.add_argument("--exclude_ids", default=None,
        help="Lista de pdb_id separados por vírgula a excluir antes dos plots/estatísticas.")
    # NOVO: exclusão de classes inteiras (mesmo padrão de violin.py)
    parser.add_argument("--exclude_class", default=None,
        help="Lista de mapped_class separados por vírgula a excluir antes dos plots/estatísticas "
             "(ex: 'CD SC,CD chimera').")
    return parser.parse_args()


# NOVO: ordem canônica de classe/família MHC para legenda e z-order dos
# scatters (ver CLAUDE.md, "Convenções de código" -> "Ordem canônica de
# classe/família MHC em plots"). Classes presentes no CSV que não estejam
# nesta lista são acrescentadas em ordem alfabética ao final (mesmo padrão
# de fallback usado em plot_scatter_universal.py::order_classes).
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


# NOVO: ordem canônica por gene individual (mesma lista de
# plot_scatter_universal.py::GENE_ORDER), usada no plot by_gene em vez da
# ordem por frequência. "unknown" sempre fica por último.
GENE_ORDER_CANONICAL = [
    "HLA-A", "HLA-B", "HLA-C", "HLA-E", "HLA-F", "HLA-G",
    "MR1",
    "CD1a", "CD1b", "CD1c", "CD1d", "CD1e",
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


def order_genes_canonical(genes) -> list:
    present = set(genes)
    has_unknown = "unknown" in present
    present.discard("unknown")
    ordered = [g for g in GENE_ORDER_CANONICAL if g in present]
    ordered += sorted(present - set(ordered))
    if has_unknown:
        ordered.append("unknown")
    return ordered


# ── Paletas ──────────────────────────────────────────────────────────────────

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

COLOR_STATUS = {
    "binder + ligand":  "#E06010",
    "binder only":      "#2878C8",
    "ligand only":      "#158060",
    "no contacts":      "#808078",
    "unknown":          "#C0C0B8",
}

COLOR_GENE_UNKNOWN = "#C0C0B8"

SOURCE = "PDB"
SOURCE_MARKER = "o"
SOURCE_PLOTLY_SYMBOL = "circle"

# NOVO: figura quadrada + bbox de eixos com espaço reservado pra legenda à
# direita, mesmo layout de plot_scatter_universal.py (mantém apenas a forma;
# título dos eixos/legenda continuam os originais deste script).
FIG_W = 7
FIG_H = 5.42  # NOVO: reduzido de 6.25 pra bater a altura dos violin plots (decisao do usuario, 2026-09-09)
AXES_BBOX_LEGEND_OUT = (0.07, 0.13, 0.64, 0.82)

SUPTITLE_FONTSIZE = BASE_FONT_SIZE + 4
AXIS_LABEL_FONTSIZE = BASE_FONT_SIZE + 1


def build_gene_palette(genes_ordered: list) -> dict:
    """
    Gera cores dinamicamente para uma lista de genes (já ordenada, ex: por
    frequência). Usa tab20 até 20 genes; acima disso usa gist_ncar.
    "unknown" sempre recebe cinza fixo.
    """
    genes = [g for g in genes_ordered if g != "unknown"]
    n = max(len(genes), 1)
    cmap_name = "tab20" if n <= 20 else "gist_ncar"
    cmap = plt.get_cmap(cmap_name, n)
    palette = {g: mcolors.to_hex(cmap(i)) for i, g in enumerate(genes)}
    palette["unknown"] = COLOR_GENE_UNKNOWN
    return palette


# ── Binding status ────────────────────────────────────────────────────────────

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


# ── Extração de ID ────────────────────────────────────────────────────────────

def extract_pdb_id(structure_col: pd.Series) -> pd.Series:
    """Token antes do primeiro underscore, maiúsculo (funciona para
    _mhc_groove_aligned, _mhc_groove.pdb etc.)."""
    return structure_col.str.extract(r"^([^_]+)")[0].str.upper()


# ── Agregação de cavidades por estrutura ─────────────────────────────────────

def aggregate_cavities(df: pd.DataFrame, id_col: str) -> pd.DataFrame:
    """
    Agrega múltiplos cavity_id da mesma estrutura numa linha só:
      volume, area              -> soma
      max_depth                  -> máximo
      avg_depth, avg_hydropathy  -> média ponderada por volume
      min_dist_to_peptide_ca     -> mínimo
      cavity_id                  -> concatenado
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


def load_cavities(cavities_path: str) -> pd.DataFrame:
    cav = pd.read_csv(cavities_path)
    cav["pdb_id"] = extract_pdb_id(cav["structure"])
    agg = aggregate_cavities(cav, "pdb_id")
    return agg


def load_annotations(path: str) -> pd.DataFrame:
    ann = pd.read_csv(path)
    ann["pdb_id"] = ann["pdb_id"].str.upper()
    ann["binding_status"] = ann.apply(classify_binding, axis=1)
    cols = ["pdb_id", "mapped_class", "mapped_superclass", "binding_status"]
    if "gene_name" in ann.columns:
        cols.append("gene_name")
    return ann[cols]


def load_helices(path: str) -> pd.DataFrame:
    """
    Carrega o CSV de saída do get_mhc_helices_v*.py.
    - Descarta linhas com status != 'OK'.
    - pdb_id extraído da coluna 'file' (mesma convenção usada em 'structure').
    - Se um pdb_id tiver mais de uma linha válida (ex: múltiplas cadeias),
      helix_mean_nn_ca_dist é a média entre elas.
    """
    hx = pd.read_csv(path)
    if "status" in hx.columns:
        n_before = len(hx)
        hx = hx[hx["status"] == "OK"].copy()
        print(f"[helices] mantidas {len(hx)}/{n_before} linhas com status == 'OK'")
    hx["pdb_id"] = extract_pdb_id(hx["file"])
    agg = (
        hx.groupby("pdb_id", as_index=False)["helix_mean_nn_ca_dist"]
        .mean()
    )
    return agg


# ══════════════════════════════════════════════════════════════════════════
# Caracterização de cavidade (mhc_only), volume vs avg_depth
# ══════════════════════════════════════════════════════════════════════════

def compute_cavity_stats(agg: pd.DataFrame) -> pd.DataFrame:
    base = (
        agg.groupby("mapped_class")
        .agg(
            n=("volume", "count"),
            vol_mean=("volume", "mean"),
            vol_std=("volume", "std"),
            vol_min=("volume", "min"),
            vol_max=("volume", "max"),
            area_mean=("area", "mean"),
            area_std=("area", "std"),
            area_min=("area", "min"),
            area_max=("area", "max"),
            dep_mean=("avg_depth", "mean"),
            dep_std=("avg_depth", "std"),
            dep_min=("avg_depth", "min"),
            dep_max=("avg_depth", "max"),
        )
        .round(1)
    )

    def _extremes(group: pd.DataFrame) -> pd.Series:
        out = {}
        for col, prefix in [("volume", "vol"), ("area", "area"), ("avg_depth", "dep")]:
            idx_min = group[col].idxmin()
            idx_max = group[col].idxmax()
            out[f"{prefix}_min_pdb"] = group.loc[idx_min, "pdb_id"]
            out[f"{prefix}_max_pdb"] = group.loc[idx_max, "pdb_id"]
        return pd.Series(out)

    extremes = agg.groupby("mapped_class").apply(_extremes)

    stats = base.join(extremes)
    stats = stats[[
        "n",
        "vol_mean", "vol_std", "vol_min", "vol_min_pdb", "vol_max", "vol_max_pdb",
        "area_mean", "area_std", "area_min", "area_min_pdb", "area_max", "area_max_pdb",
        "dep_mean", "dep_std", "dep_min", "dep_min_pdb", "dep_max", "dep_max_pdb",
    ]]
    return stats.sort_values("mapped_class")


# NOVO: legenda manual via offsetbox, mesma técnica de plot_scatter_universal.py
# (quadrados de cor, sem moldura) -- substitui o ax.legend()/mpatches.Patch antigo.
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


def _annotate_outliers(ax, df_out, color_fn, x_col, y_col):
    for _, row in df_out.iterrows():
        color = color_fn(row)
        ax.scatter(
            row[x_col], row[y_col],
            c=color, marker=SOURCE_MARKER,
            s=90, alpha=0.9, linewidths=0.8,
            edgecolors="white", zorder=4,
        )
        ax.annotate(
            row["pdb_id"],
            (row[x_col], row[y_col]),
            xytext=(4, 4), textcoords="offset points",
            fontsize=7, color="#555555",
        )


def _plot_static_generic(agg, outlier_threshold, output_prefix, *, group_col,
                          palette, group_order, title_suffix, legend_title,
                          out_suffix, x_col="avg_depth", y_col="volume",
                          xlabel="Mean Depth (Å)", ylabel="Cavity Volume (Å³)",
                          xlim=(0, 12), ylim=(0, 2500),
                          outlier_col="volume",
                          title_prefix="MHC Groove Cavity Characterization (mhc_only)"):
    df_plot = agg[agg[outlier_col] <= outlier_threshold]
    df_out  = agg[agg[outlier_col] >  outlier_threshold]

    fig = plt.figure(figsize=(FIG_W, FIG_H))
    ax = fig.add_axes(AXES_BBOX_LEGEND_OUT)

    for grp in group_order:
        color = palette.get(grp, "#888888")
        sub = df_plot[df_plot[group_col] == grp]
        if sub.empty:
            continue
        ax.scatter(sub[x_col], sub[y_col],
                   c=color, marker=SOURCE_MARKER,
                   s=32, alpha=1.0, linewidths=0,
                   zorder=3)

    _annotate_outliers(ax, df_out, lambda r: palette.get(r[group_col], "#888888"), x_col, y_col)

    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    # NOVO: título loc="left", mesmo padrão de plot_scatter_universal.py
    # (tamanho/peso já vêm de axes.titlesize/axes.titleweight via rcParams).
    ax.set_title(f"{title_prefix} — {title_suffix}", pad=10, loc="left")
    if xlim is not None:
        ax.set_xlim(*xlim)
    if ylim is not None:
        ax.set_ylim(*ylim)

    legend_entries = [
        {
            "label": grp,  # NOVO: removido "(n=...)" da legenda (decisao do usuario, 2026-09-09)
            "fill": palette.get(grp, "#888888"),
            "edge": palette.get(grp, "#888888"),
        }
        for grp in group_order
    ]
    leg1 = build_manual_legend(ax, [(legend_title, legend_entries)],
                                font_size=8, loc="upper left", bbox_to_anchor=(1.02, 1.0))

    out = f"{output_prefix}_{out_suffix}"
    plt.savefig(f"{out}.png", dpi=300, bbox_inches="tight",
                bbox_extra_artists=(leg1,))
    plt.close()
    print(f"Figura salva: {out}.png")


def plot_static_by_class(agg: pd.DataFrame, outlier_threshold: float, output_prefix: str) -> None:
    classes_ordered = order_classes_canonical(agg["mapped_class"].dropna().unique())
    _plot_static_generic(
        agg, outlier_threshold, output_prefix,
        group_col="mapped_class", palette=COLOR_CLASS, group_order=classes_ordered,
        title_suffix="by family", legend_title="MHC Family/Group", out_suffix="depth_vs_volume_by_class",
    )


def plot_static_by_status(agg: pd.DataFrame, outlier_threshold: float, output_prefix: str) -> None:
    statuses_ordered = [s for s in COLOR_STATUS if s in agg["binding_status"].values]
    _plot_static_generic(
        agg, outlier_threshold, output_prefix,
        group_col="binding_status", palette=COLOR_STATUS, group_order=statuses_ordered,
        title_suffix="by binding status", legend_title="Binding status", out_suffix="depth_vs_volume_by_status",
    )


def plot_static_by_gene(agg: pd.DataFrame, outlier_threshold: float, output_prefix: str) -> None:
    genes_ordered = order_genes_canonical(agg["gene_name"].dropna().unique())
    palette = build_gene_palette(genes_ordered)
    _plot_static_generic(
        agg, outlier_threshold, output_prefix,
        group_col="gene_name", palette=palette, group_order=genes_ordered,
        title_suffix="by protein", legend_title="Protein", out_suffix="depth_vs_volume_by_gene",
    )


def _plot_html_generic(agg, outlier_threshold, output_prefix, *, group_col,
                        palette, group_order, title_suffix, legend_title,
                        out_suffix, x_col="avg_depth", y_col="volume",
                        xaxis_title="mean depth (Å)", yaxis_title="cavity volume (Å³)",
                        xrange=(0, 12), outlier_col="volume",
                        hover_x_label="Profundidade média", hover_x_unit="Å", hover_x_fmt=".2f",
                        title_prefix="MHC groove cavity characterization (mhc_only)"):
    agg = agg.copy()
    agg["is_outlier"] = agg[outlier_col] > outlier_threshold

    fig = go.Figure()

    for grp in group_order:
        color = palette.get(grp, "#888888")
        sub = agg[agg[group_col] == grp]
        if sub.empty:
            continue

        normal   = sub[~sub["is_outlier"]]
        outliers = sub[sub["is_outlier"]]

        for df_sub, is_out in [(normal, False), (outliers, True)]:
            if df_sub.empty:
                continue

            marker_cfg = dict(
                color=color, size=10 if is_out else 7,
                symbol=SOURCE_PLOTLY_SYMBOL,
                line=dict(width=0.8 if is_out else 0, color="white"),
            )

            fig.add_trace(go.Scatter(
                x=df_sub[x_col],
                y=df_sub[y_col],
                mode="markers",
                name=grp,
                legendgroup=f"grp_{grp}",
                showlegend=not is_out,
                marker=marker_cfg,
                customdata=df_sub[[
                    "pdb_id", "mapped_class", "mapped_superclass",
                    "n_cavities", "binding_status", "gene_name"
                ]].values,
                hovertemplate=(
                    "<b>%{customdata[0]}</b><br>"
                    "Classe: %{customdata[1]}<br>"
                    "Superclasse: %{customdata[2]}<br>"
                    "Protein: %{customdata[5]}<br>"
                    "Volume: %{y:.1f} Å³<br>"
                    f"{hover_x_label}: " + "%{x:" + hover_x_fmt + "} " + f"{hover_x_unit}<br>"
                    "Nº cavidades: %{customdata[3]}<br>"
                    "Binding status: %{customdata[4]}<extra></extra>"
                ),
            ))

    fig.update_layout(
        title=f"{title_prefix} — {title_suffix}",
        xaxis_title=xaxis_title,
        yaxis_title=yaxis_title,
        xaxis=dict(range=list(xrange)) if xrange is not None else {},
        yaxis=dict(range=[0, agg[y_col].max() * 1.05]),
        legend=dict(
            title=legend_title, x=1.01, y=1, xanchor="left", yanchor="top",
            bgcolor="rgba(255,255,255,0.9)", bordercolor="#dddddd", borderwidth=1,
            groupclick="toggleitem",
        ),
        width=1150, height=720,
        plot_bgcolor="white", paper_bgcolor="white",
    )
    fig.update_xaxes(showgrid=True, gridcolor="#eeeeee", gridwidth=0.5)
    fig.update_yaxes(showgrid=True, gridcolor="#eeeeee", gridwidth=0.5)

    out = f"{output_prefix}_{out_suffix}.html"
    fig.write_html(out)
    print(f"HTML interativo salvo: {out}")


def plot_html_by_class(agg: pd.DataFrame, outlier_threshold: float, output_prefix: str) -> None:
    classes_ordered = order_classes_canonical(agg["mapped_class"].dropna().unique())
    _plot_html_generic(
        agg, outlier_threshold, output_prefix,
        group_col="mapped_class", palette=COLOR_CLASS, group_order=classes_ordered,
        title_suffix="by family", legend_title="MHC Family/Group", out_suffix="depth_vs_volume_by_class",
    )


def plot_html_by_status(agg: pd.DataFrame, outlier_threshold: float, output_prefix: str) -> None:
    statuses_ordered = [s for s in COLOR_STATUS if s in agg["binding_status"].values]
    _plot_html_generic(
        agg, outlier_threshold, output_prefix,
        group_col="binding_status", palette=COLOR_STATUS, group_order=statuses_ordered,
        title_suffix="by binding status", legend_title="Binding status", out_suffix="depth_vs_volume_by_status",
    )


def plot_html_by_gene(agg: pd.DataFrame, outlier_threshold: float, output_prefix: str) -> None:
    genes_ordered = order_genes_canonical(agg["gene_name"].dropna().unique())
    palette = build_gene_palette(genes_ordered)
    _plot_html_generic(
        agg, outlier_threshold, output_prefix,
        group_col="gene_name", palette=palette, group_order=genes_ordered,
        title_suffix="by protein", legend_title="Protein", out_suffix="depth_vs_volume_by_gene",
    )


def save_cavity_outputs(agg: pd.DataFrame, stats: pd.DataFrame, output_prefix: str) -> None:
    measurements = agg[[
        "pdb_id", "mapped_class", "mapped_superclass", "gene_name",
        "binding_status", "volume", "area", "avg_depth", "n_cavities"
    ]].copy().sort_values(["mapped_class", "pdb_id"])
    measurements.columns = [
        "pdb_id", "mapped_class", "mapped_superclass", "gene_name",
        "binding_status", "volume_A3", "area_A2", "avg_depth_A", "n_cavities"
    ]

    csv_path = f"{output_prefix}_cavity_measurements.csv"
    measurements.to_csv(csv_path, index=False)
    print(f"Medições de cavidade salvas (CSV): {csv_path}")

    txt_path = f"{output_prefix}_cavity_measurements.txt"
    with open(txt_path, "w") as f:
        f.write("# MHC Groove Cavity Measurements (mhc_only — groove vazio)\n")
        f.write("# volume_A3: soma do volume das cavidades (Å³)\n")
        f.write("# area_A2: soma da área das cavidades (Å²)\n")
        f.write("# avg_depth_A: média ponderada por volume da profundidade das cavidades (Å)\n")
        f.write("# n_cavities: número de cavidades detectadas\n")
        f.write("# gene_name: gene associado à estrutura ('unknown' se não anotado)\n")
        f.write("# binding_status: binder + ligand | binder only | ligand only | no contacts | unknown\n")
        f.write("#\n")
        f.write(measurements.to_string(index=False))
        f.write("\n\n")
        f.write("# ── Estatísticas por classe ──\n")
        f.write(stats.to_string())
        f.write("\n")
    print(f"Medições de cavidade salvas (TXT): {txt_path}")


def plot_volume_vs_helix(df: pd.DataFrame, outlier_threshold: float, output_prefix: str,
                          static=True, html=True):
    """
    Scatter Inter-Helix Mean Nearest-Neighbor Distance (x) vs Total Cavity
    Volume, groove vazio (y). Mesma estética do plot de profundidade vs
    volume (_plot_static_generic / _plot_html_generic): outliers de volume
    destacados/anotados, mesmo estilo de título/legenda/grade. Só estruturas
    com helix_mean_nn_ca_dist não nulo são plotadas.
    """
    sub = df.dropna(subset=["helix_mean_nn_ca_dist", "volume"])
    if sub.empty:
        print("Aviso: nenhuma estrutura com helix_mean_nn_ca_dist disponível; "
              "pulando o plot volume vs helix_mean_nn_ca_dist.")
        return

    classes_ordered = order_classes_canonical(sub["mapped_class"].dropna().unique())

    # NOVO: também por proteína (gene_name), como depth_vs_helix
    genes_ordered = order_genes_canonical(sub["gene_name"].dropna().unique())
    gene_palette = build_gene_palette(genes_ordered)

    for group_col, palette, group_order, legend_title, out_suffix in [
        ("mapped_class", COLOR_CLASS, classes_ordered, "MHC Family/Group", "volume_vs_helix_by_class"),
        ("gene_name", gene_palette, genes_ordered, "Protein", "volume_vs_helix_by_gene"),
    ]:
        if static:
            _plot_static_generic(
                sub, outlier_threshold, output_prefix,
                group_col=group_col, palette=palette, group_order=group_order,
                title_suffix="volume vs inter-helix distance", legend_title=legend_title,
                out_suffix=out_suffix,
                x_col="helix_mean_nn_ca_dist", y_col="volume",
                xlabel="Helix-to-helix distance (Å)",
                ylabel="Cavity Volume (Å³)",
                xlim=None, ylim=(0, 2500),
                outlier_col="volume",
            )

        if html:
            _plot_html_generic(
                sub, outlier_threshold, output_prefix,
                group_col=group_col, palette=palette, group_order=group_order,
                title_suffix="volume vs inter-helix distance", legend_title=legend_title,
                out_suffix=out_suffix,
                x_col="helix_mean_nn_ca_dist", y_col="volume",
                xaxis_title="helix-to-helix distance (Å)",
                yaxis_title="cavity volume (Å³)",
                xrange=None, outlier_col="volume",
                hover_x_label="Helix-to-helix distance", hover_x_unit="Å", hover_x_fmt=".3f",
            )




def plot_depth_vs_helix(df: pd.DataFrame, output_prefix: str, static=True, html=True):
    """
    Scatter Inter-Helix Mean Nearest-Neighbor Distance (x) vs Mean Depth
    (y), groove vazio -- mesma estetica dos outros scatters (volume_vs_helix,
    depth_vs_volume_by_class/gene). Sem anotacao de outlier (nao ha threshold de
    profundidade definido no projeto) -- outlier_threshold bem alto garante
    que nenhum ponto caia no ramo "outlier" de _plot_static_generic/
    _plot_html_generic. Plotado por familia (mapped_class) e por gene.
    """
    sub = df.dropna(subset=["helix_mean_nn_ca_dist", "avg_depth"])
    if sub.empty:
        print("Aviso: nenhuma estrutura com helix_mean_nn_ca_dist disponível; "
              "pulando o plot depth vs helix_mean_nn_ca_dist.")
        return

    NO_OUTLIER_THRESHOLD = 1e9  # avg_depth nunca chega nem perto disso
    classes_ordered = order_classes_canonical(sub["mapped_class"].dropna().unique())
    genes_ordered = order_genes_canonical(sub["gene_name"].dropna().unique())
    gene_palette = build_gene_palette(genes_ordered)

    for group_col, palette, group_order, legend_title, out_suffix in [
        ("mapped_class", COLOR_CLASS, classes_ordered, "MHC Family/Group", "depth_vs_helix_by_class"),
        ("gene_name", gene_palette, genes_ordered, "Protein", "depth_vs_helix_by_gene"),
    ]:
        if static:
            _plot_static_generic(
                sub, NO_OUTLIER_THRESHOLD, output_prefix,
                group_col=group_col, palette=palette, group_order=group_order,
                title_suffix="mean depth vs inter-helix distance", legend_title=legend_title,
                out_suffix=out_suffix,
                x_col="helix_mean_nn_ca_dist", y_col="avg_depth",
                xlabel="Helix-to-helix distance (Å)",
                ylabel="Mean Depth (Å)",
                xlim=None, ylim=None,
                outlier_col="avg_depth",
            )

        if html:
            _plot_html_generic(
                sub, NO_OUTLIER_THRESHOLD, output_prefix,
                group_col=group_col, palette=palette, group_order=group_order,
                title_suffix="mean depth vs inter-helix distance", legend_title=legend_title,
                out_suffix=out_suffix,
                x_col="helix_mean_nn_ca_dist", y_col="avg_depth",
                xaxis_title="helix-to-helix distance (Å)",
                yaxis_title="mean depth (Å)",
                xrange=None, outlier_col="avg_depth",
                hover_x_label="Helix-to-helix distance", hover_x_unit="Å", hover_x_fmt=".3f",
            )


# ── Main ─────────────────────────────────────────────────────────────────────

def main():
    args = parse_args()

    apply_nature_style()

    required = [("--cavities", args.cavities), ("--annotations", args.annotations)]
    for label, path in required:
        if not Path(path).is_file():
            print(f"Erro: arquivo não encontrado para {label}: {path}", file=sys.stderr)
            sys.exit(1)

    if args.helices is not None and not Path(args.helices).is_file():
        print(f"Erro: arquivo não encontrado para --helices: {args.helices}", file=sys.stderr)
        sys.exit(1)

    # NOVO: garante que a pasta de saída (ex: output/) exista
    output_dir = Path(args.output_prefix).parent
    if str(output_dir) not in ("", "."):
        output_dir.mkdir(parents=True, exist_ok=True)

    print(f"Carregando cavidades (mhc_only): {args.cavities}")
    agg = load_cavities(args.cavities)
    print(f"Carregando anotações: {args.annotations}")
    ann = load_annotations(args.annotations)

    df = agg.merge(ann, on="pdb_id", how="left")
    n_no_ann = df["mapped_class"].isna().sum()
    if n_no_ann:
        print(f"Aviso: {n_no_ann} estruturas sem anotação correspondente (mapped_class NaN)")
    df["binding_status"] = df["binding_status"].fillna("unknown")
    if "gene_name" not in df.columns:
        df["gene_name"] = "unknown"
    else:
        df["gene_name"] = df["gene_name"].fillna("unknown")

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

    # Mesmo filtro do script original: descarta linhas sem avg_depth válido
    # ou com volume <= 0.
    cavity_df = df[(df["avg_depth"].notna()) & (df["volume"] > 0)].copy()

    print(f"\nEstruturas com cavidade válida em mhc_only: {len(cavity_df)}")
    print(f"\nPor classe:\n{cavity_df['mapped_class'].value_counts().to_string()}")
    print(f"\nPor binding status:\n{cavity_df['binding_status'].value_counts().to_string()}")
    print(f"\nPor gene:\n{cavity_df['gene_name'].value_counts().to_string()}")

    cavity_out = cavity_df[cavity_df["volume"] > args.outlier_threshold]
    print(f"\nOutliers de volume (>{args.outlier_threshold} Å³): {len(cavity_out)}")
    if not cavity_out.empty:
        print(cavity_out[["pdb_id", "mapped_class",
                          "binding_status", "gene_name", "volume", "avg_depth"]].to_string(index=False))

    cavity_stats = compute_cavity_stats(cavity_df)
    print(f"\nEstatísticas de cavidade (mhc_only) por classe:\n{cavity_stats.to_string()}\n")

    gene_available = (cavity_df["gene_name"] != "unknown").any()
    if not gene_available:
        print("Aviso: gene_name ausente/vazio em todas as linhas — plot depth_vs_volume_by_gene pulado.")

    if not args.no_static:
        plot_static_by_class(cavity_df, args.outlier_threshold, args.output_prefix)
        plot_static_by_status(cavity_df, args.outlier_threshold, args.output_prefix)
        if gene_available and not args.no_gene_plot:
            plot_static_by_gene(cavity_df, args.outlier_threshold, args.output_prefix)

    if not args.no_html:
        plot_html_by_class(cavity_df, args.outlier_threshold, args.output_prefix)
        plot_html_by_status(cavity_df, args.outlier_threshold, args.output_prefix)
        if gene_available and not args.no_gene_plot:
            plot_html_by_gene(cavity_df, args.outlier_threshold, args.output_prefix)

    if args.helices is not None:
        print(f"Carregando hélices: {args.helices}")
        helices = load_helices(args.helices)
        n_matched = cavity_df["pdb_id"].isin(helices["pdb_id"]).sum()
        cavity_df = cavity_df.merge(helices, on="pdb_id", how="left")
        print(f"[helices] helix_mean_nn_ca_dist casado para {n_matched} de {len(cavity_df)} estruturas")
        if not args.no_static or not args.no_html:
            plot_volume_vs_helix(cavity_df, args.outlier_threshold, args.output_prefix,
                                  static=not args.no_static, html=not args.no_html)
            plot_depth_vs_helix(cavity_df, args.output_prefix,
                                 static=not args.no_static, html=not args.no_html)

    save_cavity_outputs(cavity_df, cavity_stats, args.output_prefix)


if __name__ == "__main__":
    main()
