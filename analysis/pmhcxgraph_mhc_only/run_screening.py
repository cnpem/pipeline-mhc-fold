#!/usr/bin/env python3
"""
Automação de screening (v6): para cada um dos 15 representantes MHC-like/mimetics
(top1_representatives_tm_score.csv, excluindo HLA Class Ia/Ib), roda screening contra
o pool completo de HLA Class Ia e contra o pool completo de HLA Class Ib separadamente,
roda o heatmap em cada saída, extrai a MAIOR cobertura (ratio_total_prot_comp) de cada
pool, e monta um CSV final com uma linha por (representante, pool).

Adaptado de version3_09-07-2026/pmhcxgraph/run_screening.py, mesma lógica de
build_manifest/run_screening/run_heatmap/get_best_coverage. Diferenças da v6:
  - MHCXGraph instalado via pip no bio-env -- chama `MHCXGraph` direto, não `uv run`.
  - 15 representantes em vez de 11 (ver REFERENCE_STRUCTURES).
  - NOVO (2026-09-02, decisão do usuário): pools agora são por CLASSE, não por gene
    individual -- HLA_Class_Ia/ (HLA-A+HLA-B+HLA-C, 988 estruturas) e HLA_Class_Ib/
    (HLA-E+HLA-F+HLA-G, 45 estruturas), substituindo os antigos HLA-A/ (583) e
    HLA-B/ (366) -- que cobriam só 2 dos 6 genes de HLA Class Ia/Ib.

Rodar de dentro de: version6/analysis/pmhcxgraph_mhc_only/
"""

import json
import subprocess
import csv
import time
from pathlib import Path

# ---- CONFIG ----

BASE_DIR = Path(__file__).resolve().parent
REPRESENTATIVES_DIR = BASE_DIR / "representatives-pairwise"

HLA_CLASS_IA_DIR = BASE_DIR / "HLA_Class_Ia"
HLA_CLASS_IB_DIR = BASE_DIR / "HLA_Class_Ib"

OUTPUT_BASE = BASE_DIR / "output-screening"
FINAL_CSV = OUTPUT_BASE / "representatives_best_coverage.csv"

# NOVO: 15 representantes MHC-like/mimetics do top1_representatives_rmsd.csv
# (mapped_class != HLA Class Ia/Ib) -- stems dos arquivos em representatives-pairwise/.
REFERENCE_STRUCTURES = [
    "3IT8_2L",
    "3D2U_UL18",
    "4PJA_MR1",
    "6D64_CD1b",
    "1T7V_ZAG",
    "6V7Y_CD1d",
    "4V3D_EPCR",
    "9OHT_CD1c",
    "4FFE_OMCP",
    "4N0U_FcRn",
    "7KP0_CD1a",
    "2WY3_MICB",
    "1DE4_HFE",
    "1HYR_MICA",
    "4S0U_ULBP",
]

HLA_TARGETS = {"HLA_Class_Ia": HLA_CLASS_IA_DIR, "HLA_Class_Ib": HLA_CLASS_IB_DIR}

BASE_SETTINGS = {
    "max_chunks": 5,
    "debug": True,
    "track_steps": False,
    "edge_threshold": 10,
    "node_granularity": "ca_only",
    "include_ligands": False,
    "include_noncanonical_residues": True,
    "include_waters": True,
    "triad_rsa": False,
    "rsa_filter": 0.1,
    "asa_filter": 5,
    "_filter_triads_by_chain": ["C"],
    "close_tolerance_rsa": 0.01,
    "local_distance_diff_threshold": 1.0,
    "global_distance_diff_threshold": 2.0,
    "distance_bin_width": 2,
    "close_tolerance": 0.1,
    "rsa_bin_width": 0.3,
    "rsa_diff_threshold": 0.3,
    "generate_dashboard": False,
}

SELECTORS = {
    "general": {
        "chains": [],
        "structures": ["helix"],
        "residues": {},
    }
}


def build_manifest(ref_stem, hla_label, hla_dir, run_output_path):
    ref_pdb_path = REPRESENTATIVES_DIR / f"{ref_stem}.pdb"
    return {
        "settings": {
            **BASE_SETTINGS,
            "run_name": f"{ref_stem}_{hla_label}",
            "run_mode": "screening",
            "reference_structure": ref_stem,
            "output_path": str(run_output_path),
        },
        "inputs": [
            {
                "path": str(ref_pdb_path),
                "enable_tui": False,
                "extensions": [".pdb", ".cif"],
                "selectors": [{"name": "general"}],
            },
            {
                "path": str(hla_dir),
                "enable_tui": False,
                "extensions": [".pdb", ".cif"],
                "selectors": [{"name": "general"}],
            },
        ],
        "selectors": SELECTORS,
    }


def run_screening(manifest_path):
    subprocess.run(["MHCXGraph", "run", str(manifest_path)], check=True)


def run_heatmap(screening_output_dir):
    try:
        subprocess.run(
            ["MHCXGraph", "heatmap", "-i", str(screening_output_dir), "-o", str(screening_output_dir)],
            check=True,
        )
    except subprocess.CalledProcessError as e:
        print(
            f"  [AVISO] heatmap terminou com erro (provavelmente na etapa de "
            f"plot, apos o CSV ja salvo): {e}. Seguindo em frente."
        )


def get_best_coverage(component_csv_path, valid_target_stems):
    best_value = None
    best_name = None
    with open(component_csv_path, newline="") as f:
        reader = csv.DictReader(f)
        for row in reader:
            try:
                value = float(row["ratio_total_prot_comp"])
            except (KeyError, ValueError, TypeError):
                continue
            name = row.get("Protein_Name_1") or row.get("Protein_Name_0", "?")
            name_stem = name[:-4] if name.endswith(".pdb") else name
            if name_stem not in valid_target_stems:
                continue
            if best_value is None or value > best_value:
                best_value = value
                best_name = name
    return best_value, best_name


def main(reference_structures=REFERENCE_STRUCTURES, hla_targets=HLA_TARGETS):
    OUTPUT_BASE.mkdir(parents=True, exist_ok=True)
    results = []

    for ref_stem in reference_structures:
        row = {"reference": ref_stem}

        for hla_label, hla_dir in hla_targets.items():
            run_output_path = OUTPUT_BASE / f"representatives_{ref_stem}" / hla_label
            run_output_path.mkdir(parents=True, exist_ok=True)

            manifest = build_manifest(ref_stem, hla_label, hla_dir, run_output_path)
            manifest_path = run_output_path / f"manifest_{ref_stem}_{hla_label}.json"
            with open(manifest_path, "w") as f:
                json.dump(manifest, f, indent=2)

            print(f"[RUN] reference={ref_stem} vs {hla_label} ({len(list(hla_dir.glob('*.pdb')))} structures)")
            t0 = time.time()
            run_screening(manifest_path)
            elapsed = time.time() - t0
            print(f"  [OK] run levou {elapsed:.1f}s")

            screening_dir = run_output_path / "SCREENING"
            run_heatmap(screening_dir)

            component_csv = screening_dir / "component_count_matrix.csv"
            if not component_csv.exists():
                print(f"  [AVISO] CSV nao encontrado em {component_csv} — pulando")
                row[f"best_{hla_label}_structure"] = None
                row[f"best_{hla_label}_coverage"] = None
                row[f"{hla_label}_elapsed_s"] = elapsed
                continue

            valid_target_stems = {p.stem for p in hla_dir.glob("*") if p.suffix in (".pdb", ".cif")}
            best_value, best_name = get_best_coverage(component_csv, valid_target_stems)
            row[f"best_{hla_label}_structure"] = best_name
            row[f"best_{hla_label}_coverage"] = best_value
            row[f"{hla_label}_elapsed_s"] = elapsed
            print(f"  [OK] melhor {hla_label}: {best_name} ({best_value})")

        results.append(row)

    fieldnames = [
        "reference",
        "best_HLA_Class_Ia_structure", "best_HLA_Class_Ia_coverage", "HLA_Class_Ia_elapsed_s",
        "best_HLA_Class_Ib_structure", "best_HLA_Class_Ib_coverage", "HLA_Class_Ib_elapsed_s",
    ]
    with open(FINAL_CSV, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(results)

    print(f"\nCSV final salvo em: {FINAL_CSV}")


if __name__ == "__main__":
    main()
