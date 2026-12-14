"""
Gera cavity_outliers_chimerax.txt (lista para checagem manual no ChimeraX)
a partir de mhc_groove_cavity_cavity_measurements.csv.

Reproduz a logica descrita nos comentarios do arquivo original (nao ha
script gerador confirmado no repo, ver CHANGELOG_exclusao_outliers_helice.md):

  GRUPO 1: outliers de volume_A3 por classe (IQR 1.5x, por mapped_class)
  GRUPO 2: estruturas com n_cavities == 2

Uso:
    python3 generate_cavity_outliers_chimerax.py \\
        --measurements output/mhc_groove_cavity_cavity_measurements.csv \\
        --output output/cavity_outliers_chimerax.txt
"""

import argparse
from pathlib import Path

import pandas as pd


def parse_args():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--measurements", required=True, metavar="CSV",
        help="mhc_groove_cavity_cavity_measurements.csv")
    p.add_argument("--output", "-o", required=True, metavar="TXT")
    p.add_argument("--exclude-note", default=None,
        help="Texto livre para o cabecalho descrevendo exclusoes ja aplicadas ao CSV de entrada.")
    return p.parse_args()


def iqr_outliers(df, class_col="mapped_class", value_col="volume_A3"):
    """Retorna (low_mask, high_mask, median_by_class) via IQR 1.5x por classe."""
    low_mask = pd.Series(False, index=df.index)
    high_mask = pd.Series(False, index=df.index)
    medians = {}
    for cls, sub in df.groupby(class_col):
        q1, q3 = sub[value_col].quantile([0.25, 0.75])
        iqr = q3 - q1
        lo, hi = q1 - 1.5 * iqr, q3 + 1.5 * iqr
        medians[cls] = sub[value_col].median()
        low_mask.loc[sub.index] = sub[value_col] < lo
        high_mask.loc[sub.index] = sub[value_col] > hi
    return low_mask, high_mask, medians


def status_tag(s):
    return str(s).strip().replace(" + ", "_plus_").replace(" ", "_")


def main():
    args = parse_args()

    df = pd.read_csv(args.measurements)
    n_before = len(df)

    low_mask, high_mask, medians = iqr_outliers(df)
    out_mask = low_mask | high_mask
    n_group1 = int(out_mask.sum())

    group2_mask = df["n_cavities"] == 2
    n_group2 = int(group2_mask.sum())

    lines = []
    lines.append("# Lista de PDBs para checagem visual no ChimeraX")
    lines.append(f"# Fonte: {Path(args.measurements).as_posix()}")
    lines.append("# Gerado por generate_cavity_outliers_chimerax.py "
                  "(IQR 1.5x por classe para volume_A3 + n_cavities==2)")
    if args.exclude_note:
        for ln in args.exclude_note.splitlines():
            lines.append(f"# {ln}")
    lines.append(f"# Total de estruturas na entrada: {n_before}")
    lines.append("")
    lines.append("## GRUPO 1 - outliers de volume (IQR 1.5x por classe)")
    lines.append("")

    for cls, sub in df[out_mask].groupby("mapped_class", sort=False):
        med = medians[cls]
        lines.append(f"# {cls} (mediana ~{med:.0f} A3)")
        sub_sorted = sub.sort_values("volume_A3")
        for _, row in sub_sorted.iterrows():
            tag = "baixo" if row["volume_A3"] < med else "alto"
            lines.append(
                f"{row['pdb_id'].upper()}\t{row['gene_name']}\t"
                f"{row['volume_A3']:.2f}_A3\t{status_tag(row['binding_status'])}\t{tag}"
            )
        lines.append("")

    lines.append(f"## GRUPO 2 - n_cavities == 2 (groove detectado como 2 cavidades separadas, {n_group2} total)")
    lines.append("")
    for _, row in df[group2_mask].sort_values(["mapped_class", "pdb_id"]).iterrows():
        lines.append(
            f"{row['pdb_id'].upper()}\t{row['gene_name']}\t{row['volume_A3']:.2f}_A3\t"
            f"{status_tag(row['binding_status'])}"
        )

    Path(args.output).write_text("\n".join(lines) + "\n")
    print(f"GRUPO 1 (outliers de volume): {n_group1}")
    print(f"GRUPO 2 (n_cavities == 2): {n_group2}")
    print(f"Salvo: {args.output}")


if __name__ == "__main__":
    main()
