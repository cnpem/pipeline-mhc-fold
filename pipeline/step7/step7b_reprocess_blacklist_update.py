#!/usr/bin/env python3
"""
NOVO: cirurgicamente reprocessa apenas as estruturas afetadas pela adição
de MLI e Y01 na blacklist (step6/residue_removal_list.csv), sem rerodar o
step7 inteiro (1269 estruturas) e sem sobrescrever os CSVs de resumo por
completo.

Reusa process_one() do step7_identify_binders_ligands.py para os 3 PDBs
afetados (9NMX, 9NMY: MLI; 8ES9: Y01), e faz merge cirúrgico nos 4 CSVs de
resumo (step7_binders.csv, step7_ligands.csv, step7_warnings_review_chains.csv,
step7_removed_blacklist_residues.csv): remove as linhas antigas desses 3
PDBs e insere as novas, mantendo todas as outras 1266 linhas intactas.
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
import step7_identify_binders_ligands as step7

import pandas as pd

AFFECTED_PDB_IDS = ["9nmx", "9nmy", "8es9"]


def main():
    possible_ligands = step7.load_possible_ligands(step7.POSSIBLE_LIGANDS_CSV)
    blacklist_resnames = step7.load_blacklist_resnames(step7.BLACKLIST_CSV)

    assert "MLI" in blacklist_resnames, "MLI não está na blacklist carregada"
    assert "Y01" in blacklist_resnames, "Y01 não está na blacklist carregada"

    results = []
    for pdb_id in AFFECTED_PDB_IDS:
        pdb_path = step7.INPUT_PDB_DIR / f"{pdb_id}_trimmed_mhc.pdb"
        assert pdb_path.is_file(), f"não encontrado: {pdb_path}"
        result = step7.process_one(
            pdb_path=pdb_path,
            possible_ligands=possible_ligands,
            blacklist_resnames=blacklist_resnames,
        )
        assert result is not None and result["status"] == "ok", f"{pdb_id}: {result}"
        results.append(result)
        print(f"[OK] {pdb_id.upper()}: binders={len(result['binder_rows'])}, "
              f"ligands={len(result['ligand_rows'])}, "
              f"blacklist_removed={len(result['blacklist_rows'])} -> {result['output_pdb']}")

    affected_upper = {p.upper() for p in AFFECTED_PDB_IDS}

    def patch_csv(csv_path: Path, new_rows_key: str, pdb_col_candidates):
        old_df = pd.read_csv(csv_path, keep_default_na=False, na_filter=False)
        pdb_col = next((c for c in pdb_col_candidates if c in old_df.columns), None)
        assert pdb_col is not None, f"{csv_path}: nenhuma coluna de pdb encontrada em {list(old_df.columns)}"

        kept_df = old_df[~old_df[pdb_col].astype(str).str.upper().isin(affected_upper)]

        new_rows = []
        for result in results:
            new_rows.extend(result[new_rows_key])
        new_df = pd.DataFrame(new_rows)

        merged = pd.concat([kept_df, new_df], ignore_index=True)
        merged.to_csv(csv_path, index=False)
        print(f"[PATCHED] {csv_path.name}: {len(old_df)} -> {len(merged)} linhas "
              f"(removidas {len(old_df) - len(kept_df)} antigas de {sorted(affected_upper)}, "
              f"adicionadas {len(new_df)} novas)")

    patch_csv(step7.SUMMARY_DIR / "step7_binders.csv", "binder_rows", ["pdb", "pdb_id"])
    patch_csv(step7.SUMMARY_DIR / "step7_ligands.csv", "ligand_rows", ["pdb", "pdb_id"])
    patch_csv(step7.SUMMARY_DIR / "step7_warnings_review_chains.csv", "warning_rows", ["pdb", "pdb_id"])
    patch_csv(step7.SUMMARY_DIR / "step7_removed_blacklist_residues.csv", "blacklist_rows", ["pdb", "pdb_id"])


if __name__ == "__main__":
    main()
