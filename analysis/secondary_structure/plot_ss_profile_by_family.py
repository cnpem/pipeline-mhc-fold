#!/usr/bin/env python3
"""
Perfil de estrutura secundaria por posicao (N-terminal -> C-terminal da
referencia estrutural 3H7B), por familia (mapped_class) -- mhc_only, cadeia A.

Le o CSV long-format gerado por get_ss_profile_alignment_based.py
(pdb_id, mapped_class, ref_position, target_resnum, ss_code) e plota, para
cada familia, um stacked-area de frequencia por tipo de estrutura secundaria
ao longo da posicao alinhada (ref_position).

Categorias de estrutura secundaria (codigo DSSP bruto agrupado, esquema
classico de 3 estados -- decisao do usuario, 2026-11-16: Turn/Bend/PPII/Coil
sao todos "nao-helice, nao-fita" e foram fundidos em "Loop" para legibilidade):
    Helix <- H, G, I   (todas as helices em UMA SO cor, pedido do usuario)
    Strand <- E, B
    Loop  <- T, S, P, '-' (turn, bend, poliprolina II, coil/sem atribuicao)

Frequencia na posicao p, categoria c:
    freq(c, p) = n_estruturas_com_categoria_c_na_posicao_p / n_estruturas_com_QUALQUER_ss_na_posicao_p
(denominador = cobertura naquela posicao, nao o total da familia -- as
categorias sempre somam 1 em cada posicao, cobertura cai nas bordas onde
menos estruturas tem residuo alinhado).

Sem exclusao de redundancia nem de classe SC/chimera (decisao do usuario,
2026-11-16) -- usa o CSV de entrada como veio do script de extracao.

Uso:
    python3 plot_ss_profile_by_family.py \\
        --input output/ss_profile_long.csv \\
        --out_dir output/plots
"""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

BASE_FONT_SIZE = 14

# NOVO: segmentos marcados a mao nas estruturas representativas, convertidos pra numeracao 3H7B
# (HLA Class Ib: 6AEE; CD1: 6D64; MR1: 4PJA; demais familias: segmentos DSSP do representante TM-score (provisorio, conferir). offset varia por resíduo, conversão via ss_profile_long).
HELIX_SEGMENTS = {
    "HLA Class Ia": {"α1": [(50, 52), (57, 84)], "α2": [(138, 149), (152, 174)]},
    "CD1": {"α1": [(49, 52), (57, 85)], "α2": [(138, 149), (152, 174)]},
    "MR1": {"α1": [(50, 54), (57, 85)], "α2": [(138, 149), (152, 176)]},
    "EPCR": {"α1": [(57, 85)], "α2": [(139, 147), (152, 169)]},
    "ZAG": {"α1": [(49, 53), (60, 84)], "α2": [(138, 147), (152, 174)]},
    "HFE": {"α1": [(52, 54), (57, 83)], "α2": [(138, 150), (152, 173)]},
    "FcRn": {"α1": [(49, 53), (59, 81)], "α2": [(138, 148), (152, 174)]},
    "MIC": {"α1": [(50, 53), (59, 79)], "α2": [(136, 149), (152, 174)]},
    "ULBP": {"α1": [(49, 52), (58, 79)], "α2": [(141, 149), (151, 175)]},
    "UL18": {"α1": [(51, 55), (59, 85)], "α2": [(137, 145), (151, 170)]},
    "OMCP": {"α1": [(50, 52), (59, 72)], "α2": [(142, 153), (162, 177)]},
    "2L": {"α1": [(55, 57), (62, 83)], "α2": [(150, 175)]},
    "HLA Class Ib": {"α1": [(50, 52), (57, 85)], "α2": [(138, 150), (152, 174)]},
}

# NOVO: paleta categorica validada (dataviz skill, validate_palette.js --mode
# light: PASS em todos os checks de ordem fixa / separacao CVD / piso
# normal-vision). Ordem fixa, nao ciclada.
SS_CATEGORY_ORDER = ["Helix", "Strand", "Loop"]
SS_CATEGORY_COLOR = {
    "Helix": "#2a78d6",
    "Strand": "#eb6834",
    "Loop": "#898781",
}

DSSP_TO_CATEGORY = {
    "H": "Helix", "G": "Helix", "I": "Helix",
    "E": "Strand", "B": "Strand",
    "T": "Loop",
    "S": "Loop",
    "P": "Loop",
    "-": "Loop",
}

# NOVO: ordem canonica de familia (ver CLAUDE.md, "Convencao visual unica ...").
FAMILY_ORDER_CANONICAL = [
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


def build_matrix(df_family: pd.DataFrame) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Retorna (positions, freq_matrix[category, position], coverage[position])."""
    positions = np.arange(df_family["ref_position"].min(), df_family["ref_position"].max() + 1)
    counts = np.zeros((len(SS_CATEGORY_ORDER), len(positions)), dtype=float)
    pos_index = {p: i for i, p in enumerate(positions)}

    grouped = df_family.groupby(["ref_position", "category"]).size()
    for (pos, cat), n in grouped.items():
        counts[SS_CATEGORY_ORDER.index(cat), pos_index[pos]] += n

    coverage = counts.sum(axis=0)
    with np.errstate(invalid="ignore", divide="ignore"):
        freq = np.divide(counts, coverage, out=np.zeros_like(counts), where=coverage > 0)
    return positions, freq, coverage


def plot_family(ax, positions, freq, coverage, family_name, n_structures, show_ylabel):
    ax.stackplot(
        positions, freq,
        labels=SS_CATEGORY_ORDER,
        colors=[SS_CATEGORY_COLOR[c] for c in SS_CATEGORY_ORDER],
        edgecolor="white", linewidth=0.2,
    )
    ax.set_xlim(positions.min(), positions.max())
    ax.set_ylim(0, 1)
    # NOVO: segmentos de helice marcados manualmente (numeracao 3H7B), linha horizontal acima do painel
    for label, spans in HELIX_SEGMENTS.get(family_name, {}).items():
        for x0, x1 in spans:
            ax.plot([x0, x1], [1.04, 1.04], color="black", linewidth=2.2, solid_capstyle="butt",
                    transform=ax.get_xaxis_transform(), clip_on=False)
            for xe in (x0, x1):
                ax.plot([xe, xe], [1.02, 1.06], color="black", linewidth=1.6, solid_capstyle="butt",
                        transform=ax.get_xaxis_transform(), clip_on=False)
        if len(spans) == 1:
            single = {("EPCR", "α1"): "α1N", ("2L", "α2"): "α2C"}
            marks = [(single.get((family_name, label), label), (spans[0][0] + spans[0][1]) / 2)]
        else:
            marks = [(f"{label}N", sum(spans[0]) / 2), (f"{label}C", sum(spans[-1]) / 2)]
        for txt, xe in marks:
            ax.text(xe, 1.07, txt, ha="center", va="bottom", fontsize=BASE_FONT_SIZE - 4,
                    transform=ax.get_xaxis_transform(), clip_on=False)
    ax.set_title(f"{family_name} (n={n_structures})", pad=30, loc="left", fontsize=BASE_FONT_SIZE)
    ax.set_xlabel("Aligned position (3H7B numbering, N→C)")
    if show_ylabel:
        ax.set_ylabel("Secondary structure frequency")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--input", required=True)
    ap.add_argument("--out_dir", required=True)
    ap.add_argument("--combined_name", default="ss_profile_by_family")
    args = ap.parse_args()

    apply_nature_style()

    df = pd.read_csv(args.input, keep_default_na=False, na_filter=False)
    df["category"] = df["ss_code"].map(DSSP_TO_CATEGORY)
    unmapped = df[df["category"].isna()]
    if not unmapped.empty:
        codes = sorted(unmapped["ss_code"].unique())
        raise SystemExit(f"ERROR: codigo(s) DSSP sem categoria mapeada: {codes}")

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    families_present = [f for f in FAMILY_ORDER_CANONICAL if f in df["mapped_class"].unique()]
    extra = sorted(set(df["mapped_class"].unique()) - set(families_present))
    families_present += extra  # qualquer classe fora da ordem canonica, no fim

    n_fam = len(families_present)
    n_cols = 4
    n_rows = int(np.ceil(n_fam / n_cols))

    fig, axes = plt.subplots(n_rows, n_cols, figsize=(5.2 * n_cols, 3.6 * n_rows), squeeze=False)

    for idx, family in enumerate(families_present):
        r, c = divmod(idx, n_cols)
        ax = axes[r][c]
        df_family = df[df["mapped_class"] == family]
        n_structures = df_family["pdb_id"].nunique()
        positions, freq, coverage = build_matrix(df_family)
        plot_family(ax, positions, freq, coverage, family, n_structures, show_ylabel=(c == 0))

    # esconde paineis vazios (grid sobra quando n_fam nao e multiplo de n_cols)
    for idx in range(n_fam, n_rows * n_cols):
        r, c = divmod(idx, n_cols)
        axes[r][c].axis("off")

    fig.suptitle("Secondary structure composition by position (MHC groove, mhc_only chain A)",
                 fontsize=BASE_FONT_SIZE + 4, y=0.995)

    handles = [plt.Rectangle((0, 0), 1, 1, color=SS_CATEGORY_COLOR[c]) for c in SS_CATEGORY_ORDER]
    fig.legend(handles, SS_CATEGORY_ORDER, loc="upper center", ncol=len(SS_CATEGORY_ORDER),
               bbox_to_anchor=(0.5, 0.965), frameon=False, fontsize=BASE_FONT_SIZE)

    fig.tight_layout(rect=(0, 0, 1, 0.94), h_pad=2.2, w_pad=1.5)

    out_png = out_dir / f"{args.combined_name}.png"
    out_pdf = out_dir / f"{args.combined_name}.pdf"
    fig.savefig(out_png)
    fig.savefig(out_pdf)
    plt.close(fig)

    # medicoes long-format (freq por familia/posicao/categoria) para auditoria
    measurements = []
    for family in families_present:
        df_family = df[df["mapped_class"] == family]
        positions, freq, coverage = build_matrix(df_family)
        for pi, pos in enumerate(positions):
            for ci, cat in enumerate(SS_CATEGORY_ORDER):
                measurements.append({
                    "mapped_class": family,
                    "ref_position": int(pos),
                    "category": cat,
                    "frequency": freq[ci, pi],
                    "coverage_n_structures": int(coverage[pi]),
                })
    pd.DataFrame(measurements).to_csv(out_dir / f"{args.combined_name}_measurements.csv", index=False)

    print(f"Wrote {out_png}, {out_pdf} and measurements CSV for {n_fam} families.")


if __name__ == "__main__":
    main()
