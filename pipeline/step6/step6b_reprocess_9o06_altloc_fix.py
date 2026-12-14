#!/usr/bin/env python3
"""
NOVO: reprocessa cirurgicamente apenas 9O06 apos o fix de
split_altloc_resname (altloc colado a CCD de 5 letras, ex: AA1B7N/BA1B7N ->
altloc "A"/"B" + CCD "A1B7N", em vez de perder o altloc e colidir no
resname_map.csv). Fix original relatado pela Giovanna: duas linhas de
resname_map.csv mapeando old_resname diferente pro mesmo new_resname "B7N"
no mesmo pdb/chain/resseq -- na real eram os dois conformers (altloc A/B)
do mesmo ligante A1B7N, e o parser antigo colava a letra do altloc no
old_resname e descartava o altloc da linha ATOM/HETATM de saida (so um dos
dois conformers sobrevivia, sem indicador de altloc).

Escopo: SO 9O06 (unico caso no dataset de 1269 estruturas - confirmado por
varredura completa de step5/pdb/1_mhc_configured por qualquer token de 6
caracteres alfa-inicial, ver sessao de investigacao). Nao roda o pipeline
inteiro em nenhum dos 4 estagios abaixo.

Estagios (em cascata, cada um alimenta o proximo):
  1. step6 (map_ligands): regenera as linhas de resname_map.csv para 9O06
     via normalize_long_resnames_pdb (script principal, ja com o fix).
  2. step6.1 (trim/separar ligante): regenera 2_trimmed_mhc/9o06_trimmed_mhc.pdb
     via process_problematic, usando o mesmo contato B7N/chain A/resseq 268
     ja registrado em problematic_mhc_contacts.csv (auto non-aminoacid ->
     chain nova G), agora com o altloc corrigido (Biopython escolhe o
     conformer de maior ocupancia, 0.61/altloc B, em vez do resultado
     ambiguo anterior).
  3. step7 (identify_binders_ligands): regenera
     1_filtered_structures/9o06_mhc_complex.pdb e faz merge nos 4 CSVs de
     resumo (mesmo padrao de step7b_reprocess_blacklist_update.py).
  4. pre_step9 (prepare_modified_pdb) + step9 (separate_mhc_complexes):
     9O06 tem uma remocao manual de cadeia (chain F, "Copy of TCR from
     another copy", binder_removals.csv) que o step9 le com prioridade via
     modified_pdbs/9o06_mhc_complex.pdb -- precisa ser regenerado a partir
     do novo step7 antes do step9 processar, senao o step9 carregaria a
     versao antiga (ainda com o bug). Depois disso, regenera todos os
     subdiretorios de saida do step9 (5_mhc_complex, 1_mhc_only, 2_binders,
     3_mhc_all, 4_mhc_ligands) + merge em step9_residues.csv, mesmo padrao
     de step9b_reprocess_blacklist_update.py.

Backups dos arquivos sobrescritos ficam em .backup_pre_altloc_fix/ ao lado
de cada original, antes de qualquer escrita.
"""

import importlib.util
import os
import shutil
import sys
from pathlib import Path

PDB_ID = "9O06"
PDB_ID_LOWER = "9o06"

# NOVO: FILTER_DIR configurável via env var, com fallback relativo ao script (portável entre máquinas).
FILTER_DIR = Path(os.environ.get("PIPELINE_DIR", str(Path(__file__).resolve().parent.parent)))


def load_module(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, str(path))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def backup(path: Path) -> None:
    if not path.is_file():
        return
    backup_dir = path.parent / ".backup_pre_altloc_fix"
    backup_dir.mkdir(exist_ok=True)
    dest = backup_dir / path.name
    if not dest.is_file():
        shutil.copy2(path, dest)
        print(f"[BACKUP] {path} -> {dest}")


def main():
    import pandas as pd

    step6 = load_module("step6_map_ligands_v2", FILTER_DIR / "step6" / "step6_map_ligands_v2.py")
    step6_1 = load_module("step6_1_manual_ligands_v2", FILTER_DIR / "step6" / "step6-1_manual_ligands_v2.py")
    step7 = load_module("step7_identify_binders_ligands", FILTER_DIR / "step7" / "step7_identify_binders_ligands.py")
    pre_step9 = load_module("pre_step9_prepare_modified_pdb", FILTER_DIR / "step9" / "pre_step9_prepare_modified_pdb.py")
    step9 = load_module("step9_separate_mhc_complexes", FILTER_DIR / "step9" / "step9_separate_mhc_complexes.py")

    # ------------------------------------------------------------
    # Stage 1: step6 resname_map.csv
    # ------------------------------------------------------------
    print("=== STAGE 1: step6 resname_map.csv ===")
    step5_pdb = step6.STEP5_PDB_DIR / f"{PDB_ID_LOWER}_mhc_configured.pdb"
    assert step5_pdb.is_file(), f"nao encontrado: {step5_pdb}"

    tmp_out = step6.MERGED_INTERMEDIATE_DIR / f".{PDB_ID_LOWER}_normalized_resnames.tmp.pdb"
    new_mapping_rows = step6.normalize_long_resnames_pdb(
        in_pdb=step5_pdb,
        out_pdb=tmp_out,
        pdb_id=PDB_ID,
    )
    tmp_out.unlink(missing_ok=True)

    print(f"[NEW MAPPING] {PDB_ID}: {new_mapping_rows}")
    assert new_mapping_rows, "esperava pelo menos 1 linha de mapeamento pro ligante A1B7N"

    backup(step6.RESNAME_MAP_CSV)
    old_df = pd.read_csv(step6.RESNAME_MAP_CSV, keep_default_na=False, na_filter=False)
    kept_df = old_df[old_df["pdb"].astype(str).str.upper() != PDB_ID]
    new_df = pd.DataFrame([{"pdb": PDB_ID, **row} for row in new_mapping_rows]).drop_duplicates()
    merged = pd.concat([kept_df, new_df], ignore_index=True)
    merged.to_csv(step6.RESNAME_MAP_CSV, index=False)
    print(f"[PATCHED] {step6.RESNAME_MAP_CSV.name}: {len(old_df)} -> {len(merged)} linhas "
          f"(removidas {len(old_df) - len(kept_df)} antigas de {PDB_ID}, adicionadas {len(new_df)} novas)")

    # ------------------------------------------------------------
    # Stage 2: step6.1 2_trimmed_mhc/9o06_trimmed_mhc.pdb
    # ------------------------------------------------------------
    print("\n=== STAGE 2: step6.1 2_trimmed_mhc ===")
    remapped_df = step6_1.load_remapped_ranges(step6_1.STEP5_REMAP_CSV)
    row = remapped_df[remapped_df["pdb_id"].astype(str).str.upper() == PDB_ID].iloc[0]
    tstart, tend = int(row["tstart"]), int(row["tend"])
    print(f"[RANGE] {PDB_ID}: tstart={tstart}, tend={tend}")

    step6_1.DUPLICATE_CHAINS_BY_PDB = step6_1.load_duplicate_chains_by_pdb(
        step6_1.STEP1_CSV, step6_1.STEP5_CHAIN_MAP_CSV
    )

    trimmed_out = step6_1.output_path_for(PDB_ID)
    backup(trimmed_out)

    result = step6_1.process_problematic(
        pdb_id=PDB_ID,
        input_pdb=step5_pdb,
        tstart=tstart,
        tend=tend,
        manual_rows={},
        mhc_contacts=[{"chain_id": "A", "resname": "B7N", "resseq": 268}],
        binder_contacts=[],
    )
    assert result["action"] == "resolved_problematic", result
    print(f"[OK] {PDB_ID}: {result}")

    # ------------------------------------------------------------
    # Stage 3: step7 filtered structure + summary CSVs
    # ------------------------------------------------------------
    print("\n=== STAGE 3: step7 ===")
    possible_ligands = step7.load_possible_ligands(step7.POSSIBLE_LIGANDS_CSV)
    blacklist_resnames = step7.load_blacklist_resnames(step7.BLACKLIST_CSV)

    step7_pdb_path = step7.INPUT_PDB_DIR / f"{PDB_ID_LOWER}_trimmed_mhc.pdb"
    assert step7_pdb_path.is_file(), f"nao encontrado: {step7_pdb_path}"

    step7_out = step7.FILTERED_PDB_DIR / f"{PDB_ID_LOWER}_mhc_complex.pdb"
    backup(step7_out)

    step7_result = step7.process_one(
        pdb_path=step7_pdb_path,
        possible_ligands=possible_ligands,
        blacklist_resnames=blacklist_resnames,
    )
    assert step7_result is not None and step7_result["status"] == "ok", step7_result
    print(f"[OK] {PDB_ID}: binders={len(step7_result['binder_rows'])}, "
          f"ligands={len(step7_result['ligand_rows'])}, "
          f"blacklist_removed={len(step7_result['blacklist_rows'])} -> {step7_result['output_pdb']}")

    def patch_step7_csv(csv_path: Path, new_rows_key: str, pdb_col_candidates):
        backup(csv_path)
        old_df = pd.read_csv(csv_path, keep_default_na=False, na_filter=False)
        pdb_col = next((c for c in pdb_col_candidates if c in old_df.columns), None)
        assert pdb_col is not None, f"{csv_path}: nenhuma coluna de pdb em {list(old_df.columns)}"

        kept_df = old_df[old_df[pdb_col].astype(str).str.upper() != PDB_ID]
        new_df = pd.DataFrame(step7_result[new_rows_key])
        merged = pd.concat([kept_df, new_df], ignore_index=True)
        merged.to_csv(csv_path, index=False)
        print(f"[PATCHED] {csv_path.name}: {len(old_df)} -> {len(merged)} linhas "
              f"(removidas {len(old_df) - len(kept_df)} antigas, adicionadas {len(new_df)} novas)")

    patch_step7_csv(step7.SUMMARY_DIR / "step7_binders.csv", "binder_rows", ["pdb", "pdb_id"])
    patch_step7_csv(step7.SUMMARY_DIR / "step7_ligands.csv", "ligand_rows", ["pdb", "pdb_id"])
    patch_step7_csv(step7.SUMMARY_DIR / "step7_warnings_review_chains.csv", "warning_rows", ["pdb", "pdb_id"])
    patch_step7_csv(step7.SUMMARY_DIR / "step7_removed_blacklist_residues.csv", "blacklist_rows", ["pdb", "pdb_id"])

    # ------------------------------------------------------------
    # Stage 4a: pre_step9 modified_pdbs (chain F manual removal)
    # ------------------------------------------------------------
    print("\n=== STAGE 4a: pre_step9 modified_pdbs ===")
    removals_by_pdb = pre_step9.read_removal_csv(pre_step9.BINDER_REMOVALS_CSV)
    assert PDB_ID in removals_by_pdb, f"{PDB_ID} nao encontrado em binder_removals.csv"
    removals_9o06 = {PDB_ID: removals_by_pdb[PDB_ID]}

    modified_pdb_path = pre_step9.MODIFIED_PDB_DIR / f"{PDB_ID_LOWER}_mhc_complex.pdb"
    backup(modified_pdb_path)
    backup(pre_step9.EDITED_BINDERS_CSV)
    backup(pre_step9.EDITED_LIGANDS_CSV)

    pre_step9.write_edited_step7_summaries(removals_9o06)
    removed, missing = pre_step9.remove_chains_for_pdb(PDB_ID, removals_9o06[PDB_ID])
    print(f"[OK] {PDB_ID}: chain removals done={removed}, missing={missing}")

    # ------------------------------------------------------------
    # Stage 4b: step9 output folders + step9_residues.csv
    # ------------------------------------------------------------
    print("\n=== STAGE 4b: step9 ===")
    binders = step9.load_chain_map(step9.BINDERS_CSV, "binders")
    ligands = step9.load_chain_map(step9.LIGANDS_CSV, "ligands")

    for out_dir, suffix in [
        (step9.OUTPUT_MHC_COMPLEX, "_mhc_complex.pdb"),
        (step9.OUTPUT_MHC_BINDER, "_mhc_complex.pdb"),
        (step9.OUTPUT_MHC_ONLY, None),
        (step9.OUTPUT_MHC_ALL, None),
        (step9.OUTPUT_MHC_LIGANDS, None),
    ]:
        for f in out_dir.glob(f"{PDB_ID_LOWER}*"):
            backup(f)
    for f in step9.OUTPUT_BINDERS.glob(f"{PDB_ID_LOWER}*"):
        backup(f)

    step9_rows = step9.process_one(pdb_path=step7_out, binders=binders, ligands=ligands)
    assert step9_rows is not None, f"{PDB_ID}: process_one retornou None"
    print(f"[OK] {PDB_ID}: {len(step9_rows)} linhas de residuo flagado")

    backup(step9.RESIDUES_CSV)
    cols = ["pdb_id", "resname", "resid", "type", "nonstandard", "in_ptm_dict"]
    old_df = pd.read_csv(step9.RESIDUES_CSV, keep_default_na=False, na_filter=False)
    kept_df = old_df[old_df["pdb_id"].astype(str).str.upper() != PDB_ID]
    new_df = pd.DataFrame(step9_rows)[cols] if step9_rows else pd.DataFrame(columns=cols)
    merged = (
        pd.concat([kept_df, new_df], ignore_index=True)
        .drop_duplicates()
        .sort_values(["pdb_id", "type", "resid", "resname"])
    )
    merged.to_csv(step9.RESIDUES_CSV, index=False)
    print(f"[PATCHED] step9_residues.csv: {len(old_df)} -> {len(merged)} linhas "
          f"(removidas {len(old_df) - len(kept_df)} antigas, adicionadas {len(new_df)} novas)")

    binder_dst = step9.OUTPUT_MHC_BINDER / f"{PDB_ID_LOWER}_mhc_complex.pdb"
    binder_src = step9.OUTPUT_MHC_COMPLEX / f"{PDB_ID_LOWER}_mhc_complex.pdb"
    if binder_dst.is_file():
        shutil.copy2(binder_src, binder_dst)
        print(f"[RECOPIED] {binder_dst}")

    print("\n[DONE] Reprocessamento de 9O06 concluido em todos os estagios.")


if __name__ == "__main__":
    main()
