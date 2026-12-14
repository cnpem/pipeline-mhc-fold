#!/usr/bin/env python3
"""
Violin plots por gene (helice + cavidade do groove) com o representante
top1 TM-score de cada gene marcado sobre a distribuicao.

Junta:
  - Helice: ../helices/current/pdb_helix_info_alignment_based.csv (colunas
    helix_pct_total, helix_com_dist, helix_mean_nn_ca_dist), com gene_name
    trazido de ../../pdb_data/filter/step9/pdb/step9_annotations.csv.
  - Cavidade: ../pykvfinder/output/mhc_groove_cavity_cavity_measurements.csv
    (colunas volume_A3, area_A2, avg_depth_A, gene_name ja presente).
  - Representantes: top1_representatives_tm_score.csv (pdb top1 por
    analysis_group = classe ou classe/gene).

Exclusoes padrao (ver CLAUDE.md, regra global 2026-09-02): apenas 9C96,9LLU
e genes SC/chimera (HLA-A_SC,HLA-B_SC,CD1c_chimera,CD1c_SC,CD1d_chimera,
MR1_SC,CD1e_SC). NOVO 2026-09-02: caminho do CSV de helice trocado de
helices/pdb_helix_info_v12.csv (DSSP, pasta legacy_dssp/ apos reorganizacao)
para helices/current/pdb_helix_info_alignment_based.csv, e lista de outliers
reduzida de 8 para 2 (9C96,9LLU) -- ver gotcha "regra global" no CLAUDE.md.
Output em output/violins_with_representatives/ AINDA NAO foi regenerado com
essas duas mudancas -- reflete a rodada antiga (v12 + 8 outliers).

Estilo de violino (preenchimento solido + contorno preto) e paleta/ordem
de gene identicos a pykvfinder/plot_cavity_violins.py (GENE_ORDER_CANONICAL),
duplicados aqui por convencao do projeto (scripts de analise nao
compartilham imports entre si).

Uso:
    python plot_representatives_on_violins.py
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors

SCRIPT_DIR = Path(__file__).resolve().parent
HELIX_CSV = SCRIPT_DIR / "../helices/current/pdb_helix_info_alignment_based.csv"
STEP9_ANNOTATIONS_CSV = SCRIPT_DIR / "../../pdb_data/filter/step9/pdb/step9_annotations.csv"
CAVITY_CSV = SCRIPT_DIR / "../pykvfinder/output/mhc_groove_cavity_cavity_measurements.csv"
TOP1_CSV = SCRIPT_DIR / "top1_representatives_tm_score.csv"
OUTPUT_DIR = SCRIPT_DIR / "output/violins_with_representatives"

# NOVO: 95 IDs redundantes da analise da Giovanna (analysis/redundancy/removal_index.csv)
# somados a 9C96/9LLU (decisao do usuario, 2026-09-09).
DEFAULT_EXCLUDE_IDS = (
    "9C96,9LLU,1A9B,1AKJ,1EXU,1HHI,1HHJ,1HHK,1JHT,1L8J,1OGT,1P7Q,1T1W,1T20,1T21,"
    "1T22,1T7W,1T7X,1T7Y,1T7Z,1YDP,1ZAG,28IL,2C7U,2GUO,2H6P,2VLJ,2VLK,2X4P,2X4R,"
    "3CDG,3FT3,3MRQ,3NFN,3QZW,3UTS,3VXO,3VXU,4L29,4NNX,4O2E,4WU7,5BXF,5HGB,5HGH,"
    "5IB1,5IB3,5IB4,5IB5,5N6B,5WMQ,5WXD,6C97,6EWA,6ID4,6JTP,6K60,6P23,6P27,6P2S,"
    "6QIP,6TDR,6ULK,6UZ1,6UZN,6VB5,6VB6,6VIU,6W51,7F4W,7LGD,7MKB,7N1A,7N6D,7NMF,"
    "7OKT,7OKU,7RTD,7RZD,7RZJ,7S8A,7STG,7WKJ,7WT4,8DVG,8HN4,8SBL,8TQ5,8U9G,8VCL,"
    "8Z07,8ZV9,9C6W,9CX2,9J4S,9J4V,9OC6"
)
DEFAULT_EXCLUDE_GENES_HELIX = "HLA-A_SC,HLA-B_SC,CD1c_chimera,CD1c_SC,CD1d_chimera,MR1_SC,CD1e_SC"

BASE_FONT_SIZE = 14  # NOVO: aumentado de 9 -> 12 -> 14 (decisao do usuario, 2026-09-09)


def apply_nature_style(base_font_size=BASE_FONT_SIZE):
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


SUPTITLE_FONTSIZE = BASE_FONT_SIZE + 4
AXIS_LABEL_FONTSIZE = BASE_FONT_SIZE + 1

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


EDGE_COLOR_VIOLIN = "black"
GENE_UNKNOWN_HEX = "#C0C0B8"
MARKER_COLOR = "#FFD400"  # NOVO: amarelo forte, alto contraste com qualquer cor de violino
STAR_SIZE = 110  # NOVO: reduzido de 170 (pedido do usuario)
CIRCLE_SIZE = 90  # NOVO: circulo para estruturas proximas da media, mesmo porte da estrela

# NOVO: threshold adaptativo por tamanho de amostra do gene -- em genes com
# muita amostra (HLA-A/B/C, MR1, CD1a/b), 0.5 sigma marca tantas estruturas
# que os circulos sobrepostos viram um borrao solido; um threshold mais
# restrito nesses casos preserva a legibilidade sem perder detalhe nos
# genes pequenos (decisao do usuario, 2026-09-01).
def near_mean_z_threshold(n: int) -> float:
    # NOVO: com n=2, o desvio-padrao amostral (ddof=1) faz |z| ficar sempre
    # ~0.707 para os dois pontos, nunca <= 0.5 -- genes com amostra muito
    # pequena (HFE, HLA-F, MICB: n=2) ficavam sem circulo nenhum por
    # construcao geometrica, nao por estarem "longe" da media. Threshold
    # mais frouxo pra n bem pequeno corrige isso.
    if n < 5:
        return 1.0
    if n < 15:
        return 0.5
    if n < 50:
        return 0.35
    return 0.2


def build_gene_fill_edge(genes_ordered: list) -> dict:
    genes = [g for g in genes_ordered if g != "unknown"]
    n = max(len(genes), 1)
    cmap_name = "tab20" if n <= 20 else "gist_ncar"
    cmap = plt.get_cmap(cmap_name, n)
    palette = {}
    for i, g in enumerate(genes):
        hexcode = mcolors.to_hex(cmap(i))
        palette[g] = (hexcode, EDGE_COLOR_VIOLIN)
    palette["unknown"] = (GENE_UNKNOWN_HEX, EDGE_COLOR_VIOLIN)
    return palette


def draw_violin(ax, values, position, face_color, edge_color):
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


def plot_violin_with_representatives(df, column, title, output_dir, *, group_col,
                                      group_order, fill_edge_palette, ylabel, rep_map):
    """rep_map: {gene -> (pdb_id, value)} for genes with a top1 representative and a valid value."""
    present = [g for g in group_order if g in df[group_col].unique()]
    if not present:
        print(f"Sem dados para nenhum grupo de '{group_col}'. Pulando '{title}'.")
        return

    vals = df[column].dropna()
    if vals.empty:
        print(f"Coluna '{column}' sem dados numericos validos.")
        return
    vmin, vmax = vals.min(), vals.max()
    pad = (vmax - vmin) * 0.05
    xlim = (vmin - pad, vmax + pad)

    fig_height = max(4.5, 0.32 * len(present) + 1.2)
    fig, ax = plt.subplots(figsize=(5.5, fig_height))  # NOVO: largura reduzida de 7 (decisao do usuario, 2026-09-09)

    marker_handle = None
    circle_handle = None
    rng = np.random.RandomState(0)  # NOVO: seed fixa para jitter reprodutivel dos circulos
    for i, grp in enumerate(present):
        grp_df = df.loc[df[group_col] == grp]
        grp_vals = grp_df[column].values
        fill, edge = fill_edge_palette.get(grp, ("#888888", EDGE_COLOR_VIOLIN))
        draw_violin(ax, grp_vals, position=i, face_color=fill, edge_color=edge)

        rep_pdb_id = rep_map[grp][0] if grp in rep_map else None

        # NOVO: circulo nas estruturas "perto da media" (|z| <= NEAR_MEAN_Z_THRESHOLD),
        # exceto a que ja e a representativa (essa fica so com a estrela).
        grp_vals_valid = grp_df[column].dropna()
        if len(grp_vals_valid) >= 2:
            mean = grp_vals_valid.mean()
            std = grp_vals_valid.std()
            if std and std > 0:
                z_thresh = near_mean_z_threshold(len(grp_vals_valid))
                near_mean = grp_df.loc[
                    (grp_df[column].notna())
                    & ((grp_df[column] - mean).abs() / std <= z_thresh)
                    & (grp_df["pdb_id"] != rep_pdb_id)
                ]
                for _, row in near_mean.iterrows():
                    y_jitter = i + rng.uniform(-0.18, 0.18)
                    h = ax.scatter([row[column]], [y_jitter], marker="o", s=CIRCLE_SIZE,
                                   facecolor="none", edgecolor="black", linewidth=1.0, zorder=4)
                    if circle_handle is None:
                        circle_handle = h

        if grp in rep_map:
            pdb_id, val = rep_map[grp]
            if val is not None and not (isinstance(val, float) and np.isnan(val)):
                h = ax.scatter([val], [i], marker="*", s=STAR_SIZE, facecolor=MARKER_COLOR,
                                edgecolor="black", linewidth=0.8, zorder=5)
                if marker_handle is None:
                    marker_handle = h
                ax.annotate(pdb_id, (val, i), xytext=(0, 9), textcoords="offset points",
                            ha="center", fontsize=BASE_FONT_SIZE - 2.5, fontweight="bold", zorder=6)

    # NOVO: rotulo do eixo y inclui n (numero de estruturas com valor valido da metrica)
    n_by_group = df.groupby(group_col)[column].apply(lambda s: s.notna().sum())
    present_labels = [f"{grp} (n={n_by_group.get(grp, 0)})" for grp in present]

    ax.set_ylim(-0.6, len(present) - 1 + 0.6)
    ax.set_yticks(range(len(present)))
    ax.set_yticklabels(present_labels, fontsize=BASE_FONT_SIZE - 1)
    ax.set_ylabel(ylabel, fontsize=AXIS_LABEL_FONTSIZE)
    ax.set_xlabel(title, fontsize=AXIS_LABEL_FONTSIZE)
    ax.set_xlim(xlim)
    style_axis_common(ax)

    legend_handles = [h for h in (marker_handle, circle_handle) if h is not None]
    legend_labels = []
    if marker_handle is not None:
        legend_labels.append("Top1 TM-score representative")
    if circle_handle is not None:
        legend_labels.append("Near gene mean (|z| <= 0.2-0.5, by sample size)")
    if legend_handles:
        ax.legend(legend_handles, legend_labels, loc="lower right")

    fig.suptitle(title, fontsize=SUPTITLE_FONTSIZE, fontweight="bold", y=1.02)

    plt.tight_layout()

    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    safe_name = title.replace(" ", "_").replace("/", "-").replace("(", "").replace(")", "")
    out_path = output_dir / f"violin_{safe_name}.png"
    plt.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close()
    print(f"Salvo: {out_path}")


def load_helix_df():
    helix = pd.read_csv(HELIX_CSV, keep_default_na=False, na_filter=False)
    helix["pdb_id"] = helix["file"].str.replace("_mhc_groove.pdb", "", regex=False).str.upper()

    annot = pd.read_csv(STEP9_ANNOTATIONS_CSV, keep_default_na=False, na_filter=False)
    gene_map = annot.drop_duplicates("pdb_id")[["pdb_id", "gene_name"]]
    gene_map["pdb_id"] = gene_map["pdb_id"].str.upper()

    helix = helix.merge(gene_map, on="pdb_id", how="left")

    outlier_ids = {i.strip().upper() for i in DEFAULT_EXCLUDE_IDS.split(",") if i.strip()}
    excl_genes = {g.strip() for g in DEFAULT_EXCLUDE_GENES_HELIX.split(",") if g.strip()}

    helix = helix[helix["status"] == "OK"].copy()
    helix = helix[~helix["pdb_id"].isin(outlier_ids)]
    helix = helix[~helix["gene_name"].isin(excl_genes)]
    helix["gene_name"] = helix["gene_name"].replace("", "unknown")

    for col in ("helix_pct_total", "helix_com_dist", "helix_mean_nn_ca_dist"):
        helix[col] = pd.to_numeric(helix[col], errors="coerce")
    return helix


def load_cavity_df():
    cav = pd.read_csv(CAVITY_CSV, keep_default_na=False, na_filter=False)
    cav["gene_name"] = cav["gene_name"].replace("", "unknown")
    for col in ("volume_A3", "area_A2", "avg_depth_A"):
        cav[col] = pd.to_numeric(cav[col], errors="coerce")
    return cav


def build_rep_map(top1_df, data_df, id_col, value_col):
    """Map gene_name -> (pdb_id, value) using the value the representative
    pdb actually has in data_df (if present)."""
    lookup = data_df.set_index(id_col)[value_col]
    rep_map = {}
    for _, r in top1_df.iterrows():
        gene = r["gene_eff"]
        pdb = r["pdb"]
        val = lookup.get(pdb, None)
        if val is not None:
            rep_map[gene] = (pdb, val)
    return rep_map


def main():
    for p in (HELIX_CSV, STEP9_ANNOTATIONS_CSV, CAVITY_CSV, TOP1_CSV):
        if not p.is_file():
            print(f"Erro: arquivo nao encontrado: {p}", file=sys.stderr)
            sys.exit(1)

    apply_nature_style()

    top1 = pd.read_csv(TOP1_CSV, keep_default_na=False, na_filter=False)
    top1["gene_eff"] = top1.apply(
        lambda r: r["gene_name"] if r["gene_name"] else r["mapped_class"], axis=1
    )

    helix = load_helix_df()
    cav = load_cavity_df()

    genes_topdown = order_genes_canonical(
        set(helix["gene_name"].unique()) | set(cav["gene_name"].unique())
    )
    gene_fill_edge = build_gene_fill_edge(genes_topdown)
    genes_ordered = list(reversed(genes_topdown))

    HELIX_METRICS = [
        ("helix_pct_total", "Helical Residues (%)"),
        ("helix_com_dist", "Helix COM Distance (Å)"),  # NOVO: unidade adicionada (decisao do usuario, 2026-09-09)
        ("helix_mean_nn_ca_dist", "Helix-to-helix distance (Å)"),  # NOVO: renomeado + unidade (decisao do usuario, 2026-09-09)
    ]
    CAVITY_METRICS = [
        ("volume_A3", "Cavity Volume (A3)"),
        ("area_A2", "Cavity Area (A2)"),
        ("avg_depth_A", "Cavity Mean Depth (A)"),
    ]

    for col, label in HELIX_METRICS:
        rep_map = build_rep_map(top1, helix, "pdb_id", col)
        plot_violin_with_representatives(
            helix, col, f"{label} by Gene", OUTPUT_DIR,
            group_col="gene_name", group_order=genes_ordered,
            fill_edge_palette=gene_fill_edge, ylabel="Protein", rep_map=rep_map,
        )

    for col, label in CAVITY_METRICS:
        rep_map = build_rep_map(top1, cav, "pdb_id", col)
        plot_violin_with_representatives(
            cav, col, f"{label} by Gene", OUTPUT_DIR,
            group_col="gene_name", group_order=genes_ordered,
            fill_edge_palette=gene_fill_edge, ylabel="Protein", rep_map=rep_map,
        )


if __name__ == "__main__":
    main()
