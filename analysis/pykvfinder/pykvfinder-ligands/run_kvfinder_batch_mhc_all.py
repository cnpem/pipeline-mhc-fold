#!/usr/bin/env python3
"""
Batch-run pyKVFinder on aligned PDBs in a directory (no box required).

Supports filtering by:
  - AFDB (UniProt ID)
  - PDB (4-letter PDB ID)

Use --filter-type to choose.
If --filter-csv is not provided, all *.pdb files in --in-dir are processed.
"""

import os
os.environ["KMP_WARNINGS"] = "0"

import argparse
import tempfile
from pathlib import Path
import traceback
import pyKVFinder
import pandas as pd
from Bio.PDB import PDBParser, PDBIO, Select


# ---------------------------------------------------------
# ID extraction helpers
# ---------------------------------------------------------

def extract_uniprot_from_filename(filename: str):
    try:
        return filename.split('_')[0].split('-')[1]
    except Exception:
        return None


def extract_pdbid_from_filename(filename: str):
    try:
        return filename[:4].upper()
    except Exception:
        return None

# ---------------------------------------------------------
# Remoção de hidrogênios
# ---------------------------------------------------------

class NonHydrogenSelect(Select):
    """Aceita todos os átomos EXCETO hidrogênios (element H ou nomes começando com H)."""

    def accept_atom(self, atom):
        element = atom.element.strip().upper() if atom.element else ""
        if element == "H":
            return False
        # fallback: nomes de átomo que começam com H (para PDBs sem campo element preenchido)
        name = atom.get_name().strip().upper()
        if not element and name.startswith("H"):
            return False
        return True


def strip_hydrogens(pdb_path: Path, tmp_dir: Path) -> Path:
    """
    Lê pdb_path, remove hidrogênios e salva em um arquivo temporário dentro de tmp_dir.
    Retorna o caminho do arquivo sem hidrogênios.
    """
    parser = PDBParser(QUIET=True)
    structure = parser.get_structure("mob", str(pdb_path))

    tmp_dir.mkdir(parents=True, exist_ok=True)
    out_path = tmp_dir / f"{pdb_path.stem}_noH.pdb"

    io = PDBIO()
    io.set_structure(structure)
    io.save(str(out_path), select=NonHydrogenSelect())

    return out_path


def fix_mse_selenium(pdb_path: Path) -> Path:
    """
    Cria uma cópia temporária do PDB corrigindo o espaçamento entre o
    tempFactor (col 66) e o elemento nas linhas do átomo SE do resíduo
    MSE (selenometionina): nessas linhas falta 1 espaço no gap, o que
    empurra o elemento 'SE' para fora da coluna 77-78 esperada pelo
    pyKVFinder (causa do KeyError: 'E').

    Retorna o Path a usar (temporário, se algo foi corrigido; o
    original, se nada precisou mudar). Quem chamar apaga o temporário
    depois.
    """
    fixed_lines = []
    changed = False

    with open(pdb_path) as f:
        for raw_line in f:
            line = raw_line.rstrip("\n")
            if line.startswith(("ATOM", "HETATM")):
                resname = line[17:20].strip()
                atom_name = line[12:16].strip()
                if resname == "MSE" and atom_name == "SE":
                    if line[76:78].strip().upper() != "SE":
                        stripped = line.rstrip()
                        element = stripped[-2:].strip().upper()
                        base = line[:66].ljust(66)
                        line = base + " " * 10 + element.rjust(2)
                        changed = True
            fixed_lines.append(line + "\n")

    if not changed:
        return pdb_path

    tmp = tempfile.NamedTemporaryFile(
        mode="w", suffix=".pdb", delete=False,
        dir=pdb_path.parent, prefix=f".{pdb_path.stem}_fixed_"
    )
    tmp.writelines(fixed_lines)
    tmp.close()
    return Path(tmp.name)

# ---------------------------------------------------------
# KVFinder execution
# ---------------------------------------------------------

def run_one(
    pdb_path: Path,
    out_dir: Path,
    probe_in: float,
    probe_out: float,
    volume_cutoff: float,
    removal_distance: float,
    include_depth: bool,
    include_hydropathy: bool,
    hydrophobicity_scale: str,
    overwrite: bool,
    remove_hydrogens: bool,
):
    stem = pdb_path.stem
    this_out = out_dir / stem
    this_out.mkdir(parents=True, exist_ok=True)

    results_toml = this_out / "results.toml"
    cavity_pdb = this_out / "cavity.pdb"

    if not overwrite and results_toml.exists() and cavity_pdb.exists():
        return "skip", str(results_toml), str(cavity_pdb)

    with tempfile.TemporaryDirectory() as tmp_dir_str:
        # 1) Remove hidrogênios primeiro (reescreve o arquivo via Biopython).
        if remove_hydrogens:
            working_path = strip_hydrogens(pdb_path, Path(tmp_dir_str))
        else:
            working_path = pdb_path

        # 2) Corrige o MSE/selênio por ÚLTIMO, sobre o arquivo que de fato vai
        #    para o pyKVFinder. Isso é necessário porque o PDBIO do Biopython
        #    reescreve a linha inteira com seu próprio layout de colunas,
        #    o que desfaz qualquer patch de coluna feito antes dele.
        fixed_path = fix_mse_selenium(working_path)
        is_temp_fixed = fixed_path != working_path

        try:
            results = pyKVFinder.run_workflow(
                str(fixed_path),
                include_depth=include_depth,
                include_hydropathy=include_hydropathy,
                hydrophobicity_scale=hydrophobicity_scale,
                probe_in=probe_in,
                probe_out=probe_out,
                volume_cutoff=volume_cutoff,
                removal_distance=removal_distance,
            )

            results.export_all(
                fn=str(results_toml),
                output=str(cavity_pdb),
                include_frequencies_pdf=False,
            )

            return "ok", str(results_toml), str(cavity_pdb)
        finally:
            if is_temp_fixed:
                fixed_path.unlink(missing_ok=True)


# ---------------------------------------------------------
# Main
# ---------------------------------------------------------

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--in-dir", required=True)
    ap.add_argument("--out-dir", required=True)

    ap.add_argument("--filter-csv", default=None,
                    help="CSV file containing column 'uniprot_id' or 'pdb_id'. "
                         "If omitted, all *.pdb files in --in-dir are processed.")
    ap.add_argument("--filter-type", default=None,
                    choices=["afdb", "pdb"],
                    help="Filtering mode (required if --filter-csv is provided).")

    ap.add_argument("--probe-in", type=float, default=1.4)
    ap.add_argument("--probe-out", type=float, default=10.0)
    ap.add_argument("--volume-cutoff", type=float, default=1.0)
    ap.add_argument("--removal-distance", type=float, default=1.8)

    ap.add_argument("--include-depth", action="store_true", default=True)
    ap.add_argument("--no-depth", action="store_false", dest="include_depth")

    ap.add_argument("--include-hydropathy", action="store_true", default=True)
    ap.add_argument("--no-hydropathy", action="store_false", dest="include_hydropathy")

    ap.add_argument("--hydrophobicity-scale", default="EisenbergWeiss")

    ap.add_argument("--remove-hydrogens", action="store_true", default=True,
                    help="Remove átomos de hidrogênio antes de rodar o pyKVFinder (default: True).")
    ap.add_argument("--keep-hydrogens", action="store_false", dest="remove_hydrogens",
                    help="Mantém os hidrogênios do arquivo de entrada (desativa a remoção default).")

    ap.add_argument("--overwrite", action="store_true")
    ap.add_argument("--fail-fast", action="store_true")
    args = ap.parse_args()

    # Validate: if one of filter-csv/filter-type is given, both are required
    if (args.filter_csv is None) != (args.filter_type is None):
        ap.error("--filter-csv and --filter-type must be provided together, or neither.")

    in_dir = Path(args.in_dir).resolve()
    out_dir = Path(args.out_dir).resolve()

    if not in_dir.is_dir():
        raise SystemExit(f"ERROR: --in-dir does not exist: {in_dir}")

    out_dir.mkdir(parents=True, exist_ok=True)

    # -----------------------------------------------------
    # Load filter list (optional)
    # -----------------------------------------------------
    use_filter = args.filter_csv is not None
    allowed_ids = None

    if use_filter:
        filter_csv = Path(args.filter_csv).resolve()
        if not filter_csv.exists():
            raise SystemExit(f"ERROR: --filter-csv not found: {filter_csv}")

        df_filter = pd.read_csv(filter_csv)

        if args.filter_type == "afdb":
            if "uniprot_id" not in df_filter.columns:
                raise SystemExit("ERROR: 'uniprot_id' column not found in CSV")
            allowed_ids = set(df_filter["uniprot_id"].astype(str))

        else:  # pdb
            if "pdb" not in df_filter.columns:
                raise SystemExit("ERROR: 'pdb' column not found in CSV")
            allowed_ids = set(
                df_filter["pdb"]
                .astype(str)
                .str[:4]
                .str.upper()
            )

        print(f"[filter] {len(allowed_ids)} IDs loaded from {args.filter_csv}")
    else:
        print("[filter] No filter CSV provided — processing all matching PDBs.")

    # -----------------------------------------------------
    # Collect PDBs
    # -----------------------------------------------------
    pdbs = sorted(in_dir.glob("*.pdb"))
    if not pdbs:
        raise SystemExit(f"No .pdb files found in {in_dir}")

    ok = skip = err = filtered_out = 0
    errors = []

    for pdb_path in pdbs:
        try:
            if use_filter:
                if args.filter_type == "afdb":
                    file_id = extract_uniprot_from_filename(pdb_path.name)
                else:
                    file_id = extract_pdbid_from_filename(pdb_path.name)

                if not file_id or file_id not in allowed_ids:
                    filtered_out += 1
                    print(f"[filtered] {pdb_path.name}")
                    continue

            status, results_toml, cavity_pdb = run_one(
                pdb_path=pdb_path,
                out_dir=out_dir,
                probe_in=args.probe_in,
                probe_out=args.probe_out,
                volume_cutoff=args.volume_cutoff,
                removal_distance=args.removal_distance,
                include_depth=args.include_depth,
                include_hydropathy=args.include_hydropathy,
                hydrophobicity_scale=args.hydrophobicity_scale,
                overwrite=args.overwrite,
                remove_hydrogens=args.remove_hydrogens,
            )

            if status == "ok":
                ok += 1
                print(f"[ok]   {pdb_path.name}")
            else:
                skip += 1
                print(f"[skip] {pdb_path.name}")

        except Exception as e:
            err += 1
            msg = f"[err]  {pdb_path.name}: {e}"
            print(msg)
            tb = traceback.format_exc()
            errors.append((str(pdb_path), msg, tb))
            if args.fail_fast:
                print(tb)
                raise

    print("\nSummary:")
    print(f"  ok:        {ok}")
    print(f"  skip:      {skip}")
    if use_filter:
        print(f"  filtered:  {filtered_out}")
    print(f"  err:       {err}")

    if errors:
        log_path = out_dir / "kvfinder_errors.log"
        with open(log_path, "w") as f:
            for pdb, msg, tb in errors:
                f.write(pdb + "\n")
                f.write(msg + "\n")
                f.write(tb + "\n")
                f.write("-" * 80 + "\n")
        print(f"\nError log written to: {log_path}")

if __name__ == "__main__":
    main()
