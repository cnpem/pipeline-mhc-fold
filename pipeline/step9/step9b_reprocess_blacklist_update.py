#!/usr/bin/env python3
"""
NOVO: propaga a atualizacao da blacklist (MLI, Y01) para o step9,
cirurgicamente, so para as 3 estruturas afetadas (9NMX, 9NMY, 8ES9),
reusando process_one() do step9_separate_mhc_complexes.py.

Nao roda o step9 inteiro (1269 estruturas). Patcha so step9_residues.csv
(remove linhas antigas dessas 3, adiciona as novas). Nao toca em
step9_annotations.csv porque o status binder=yes/ligand=yes dessas 3 nao
muda (so removemos heteroatomo, nao a cadeia binder/ligand inteira).
Nenhuma das 3 passou por remodelagem no step8 (confirmado antes), entao
process_one() vai usar o arquivo do step7 recem-regenerado como fonte.
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
import step9_separate_mhc_complexes as step9

import pandas as pd

AFFECTED_PDB_IDS = ["9nmx", "9nmy", "8es9"]


def main():
    binders = step9.load_chain_map(step9.BINDERS_CSV, "binders")
    ligands = step9.load_chain_map(step9.LIGANDS_CSV, "ligands")

    all_rows = []
    for pdb_id in AFFECTED_PDB_IDS:
        pdb_path = step9.INPUT_PDB_DIR / f"{pdb_id}_mhc_complex.pdb"
        assert pdb_path.is_file(), f"não encontrado: {pdb_path}"
        rows = step9.process_one(pdb_path=pdb_path, binders=binders, ligands=ligands)
        assert rows is not None, f"{pdb_id}: process_one retornou None"
        all_rows.extend(rows)
        print(f"[OK] {pdb_id.upper()}: {len(rows)} linhas de resíduo flagado")

    # patch step9_residues.csv
    cols = ["pdb_id", "resname", "resid", "type", "nonstandard", "in_ptm_dict"]
    old_df = pd.read_csv(step9.RESIDUES_CSV, keep_default_na=False, na_filter=False)
    affected_upper = {p.upper() for p in AFFECTED_PDB_IDS}
    kept_df = old_df[~old_df["pdb_id"].astype(str).str.upper().isin(affected_upper)]

    new_df = pd.DataFrame(all_rows)[cols] if all_rows else pd.DataFrame(columns=cols)
    merged = (
        pd.concat([kept_df, new_df], ignore_index=True)
        .drop_duplicates()
        .sort_values(["pdb_id", "type", "resid", "resname"])
    )
    merged.to_csv(step9.RESIDUES_CSV, index=False)
    print(f"[PATCHED] step9_residues.csv: {len(old_df)} -> {len(merged)} linhas "
          f"(removidas {len(old_df) - len(kept_df)} antigas de {sorted(affected_upper)}, "
          f"adicionadas {len(new_df)} novas)")

    # re-copy freshly written 5_mhc_complex into 6_mhc_binder for the 3
    # (all 3 already had binder=yes before and after, status unchanged)
    for pdb_id in AFFECTED_PDB_IDS:
        src = step9.OUTPUT_MHC_COMPLEX / f"{pdb_id.lower()}_mhc_complex.pdb"
        dst = step9.OUTPUT_MHC_BINDER / f"{pdb_id.lower()}_mhc_complex.pdb"
        if dst.is_file():
            import shutil
            shutil.copy2(src, dst)
            print(f"[RECOPIED] {dst}")


if __name__ == "__main__":
    main()
