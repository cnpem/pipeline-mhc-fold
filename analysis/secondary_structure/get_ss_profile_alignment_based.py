#!/usr/bin/env python3
"""
Perfil de estrutura secundaria por posicao (N-terminal -> C-terminal), por
familia (mapped_class), para o dataset mhc_only (cadeia A, so a cadeia MHC).

Metodo (reusa a infraestrutura de alinhamento ja estabelecida no projeto em
helices/current/get_mhc_helices_alignment_based.py):
  1. Referencia fixa: 3H7B (mhc_only, cadeia A) -- mesma referencia usada na
     deteccao de helix1/helix2 por homologia estrutural.
  2. Cada estrutura do dataset (step9/pdb/1_mhc_only) e alinhada contra a
     referencia via TMalign; a correspondencia residuo-a-residuo usa o proprio
     mapeamento do bloco de alinhamento do TMalign (nao cutoff de distancia).
  3. DSSP (v4.5.7, binario cacheado) classifica a estrutura secundaria de cada
     residuo da estrutura alvo (codigo DSSP de 1 letra bruto).
  4. Para cada par (residuo_alvo, residuo_referencia) alinhado, registra-se
     uma linha (pdb_id, ref_position, ss_code) -- ref_position e a posicao no
     alvo PROPRIO da referencia (numeracao do 3H7B), nao do alvo. Isso torna
     posicoes comparaveis entre estruturas/familias divergentes (CD1, MR1,
     EPCR, etc contra HLA), mesmo com indels.
  5. Sem exclusao de redundancia nem de classe SC/chimera nesta rodada
     (decisao do usuario, 2026-11-16) -- usa as 1267 estruturas inteiras do
     mhc_only (pos remocao fisica de 9C96/9LLU).

Saida: CSV long-format (1 linha por residuo alinhado):
    pdb_id, mapped_class, ref_position, target_resnum, ss_code
e um CSV de status por arquivo (pdb_id, status, tm_score, rmsd, n_aligned, error).

Uso:
    python3 get_ss_profile_alignment_based.py \
        --in_dir .../step9/pdb/1_mhc_only \
        --ref_pdb .../step9/pdb/1_mhc_only/3h7b_mhc_groove.pdb \
        --annotations .../step9/pdb/step9_annotations.csv \
        --tmalign_exec /home/rocio.maidana/programas/TMalign \
        --dssp_exec /home/rocio.maidana/miniconda3/pkgs/dssp-4.5.7-py313h13ba5d0_1/bin/mkdssp \
        --out_csv output/ss_profile_long.csv \
        --out_status output/ss_profile_status.csv
"""

from __future__ import annotations

import csv
import re
import shutil
import subprocess
import tempfile
import argparse
from pathlib import Path
from typing import Dict, List, Optional, Tuple

from Bio.PDB import PDBParser, MMCIFIO, Select
from Bio.PDB.DSSP import DSSP
from Bio.PDB.Polypeptide import is_aa

VALID_ONE = {"C", "N", "O", "H", "S", "P", "F", "I", "K"}
VALID_TWO = {
    "BR", "CL", "NA", "MG", "ZN", "FE", "MN", "CU", "NI", "CO", "SI", "AL", "SR", "CD", "CS", "HG", "PT",
    "PB", "SB", "AG", "AU", "BA", "BI", "TI", "ZR", "OS", "IR", "MO", "SE", "KR", "XE", "RB", "V", "CR",
    "W", "U", "LI", "BE", "AS", "GA", "GE", "SN", "TE",
}


# ----------------------------
# Parsing + sanitization (mesma logica de get_mhc_helices_alignment_based.py)
# ----------------------------

def load_structure(path: Path):
    parser = PDBParser(QUIET=True, PERMISSIVE=True)
    return parser.get_structure(path.stem, str(path))


def _infer_element_from_name(atom_name: str) -> Optional[str]:
    if not atom_name:
        return None
    name = atom_name.strip().upper()
    if name[:2] in VALID_TWO:
        return name[:2]
    if name[:1] in VALID_ONE:
        return name[:1]
    return None


class _DropUnknownElementSelect(Select):
    def __init__(self, drop_unknown: bool):
        super().__init__()
        self.drop_unknown = drop_unknown

    def accept_atom(self, atom):
        el = (atom.element or "").strip().upper()
        ok = (len(el) == 1 and el in VALID_ONE) or (len(el) == 2 and el in VALID_TWO)
        if not ok:
            inferred = _infer_element_from_name(atom.get_name())
            if inferred:
                atom.element = inferred
                return True
            return not self.drop_unknown
        return True


def _write_sanitized_temp_cif(original_path: Path, model_index: int, drop_unknown: bool) -> Path:
    structure = load_structure(original_path)
    models = list(structure.get_models())
    model = models[model_index]

    io = MMCIFIO()
    io.set_structure(model)

    tmp_file = tempfile.NamedTemporaryFile(prefix="sanitized_", suffix=".cif", delete=False)
    tmp_path = Path(tmp_file.name)
    tmp_file.close()

    io.save(str(tmp_path), select=_DropUnknownElementSelect(drop_unknown))
    return tmp_path


def get_chain_residues(pdb_path: Path, chain_id: str = "A") -> List[Tuple[int, str]]:
    """Ordered list of (resnum, resname) para residuos de aminoacido padrao com
    CA -- mesma convencao que o TMalign usa internamente (ordem sequencial no
    arquivo)."""
    structure = load_structure(pdb_path)
    model = next(structure.get_models())
    chain = None
    for ch in model:
        if ch.id == chain_id:
            chain = ch
            break
    if chain is None:
        chain = next(iter(model))
    residues = []
    for res in chain:
        if not is_aa(res, standard=True):
            continue
        if "CA" not in res:
            continue
        residues.append((int(res.id[1]), res.resname))
    return residues


# ----------------------------
# TMalign
# ----------------------------

def run_tmalign(tmalign_exec: str, target_pdb: Path, ref_pdb: Path) -> str:
    result = subprocess.run(
        [tmalign_exec, str(target_pdb), str(ref_pdb)],
        capture_output=True, text=True, timeout=120,
    )
    return result.stdout


HEADER_RE = {
    "aligned_length": re.compile(r"Aligned length=\s*(\d+)"),
    "rmsd": re.compile(r"RMSD=\s*([\d.]+)"),
    "seq_id": re.compile(r"Seq_ID=n_identical/n_aligned=\s*([\d.]+)"),
}
TMSCORE_CHAIN1_RE = re.compile(r"TM-score=\s*([\d.]+)\s*\(if normalized by length of Chain_1")


def parse_tmalign_output(stdout: str) -> Optional[Dict]:
    m_len = HEADER_RE["aligned_length"].search(stdout)
    m_rmsd = HEADER_RE["rmsd"].search(stdout)
    m_seqid = HEADER_RE["seq_id"].search(stdout)
    m_tm = TMSCORE_CHAIN1_RE.search(stdout)
    if not (m_len and m_rmsd and m_tm):
        return None

    lines = stdout.splitlines()
    marker_idx = None
    for i, line in enumerate(lines):
        if line.startswith('(":" denotes'):
            marker_idx = i
            break
    if marker_idx is None or marker_idx + 3 >= len(lines):
        return None

    seq1 = lines[marker_idx + 1]
    seq2 = lines[marker_idx + 3]

    return {
        "aligned_length": int(m_len.group(1)),
        "rmsd": float(m_rmsd.group(1)),
        "seq_id": float(m_seqid.group(1)) if m_seqid else float("nan"),
        "tm_score": float(m_tm.group(1)),
        "seq1": seq1,
        "seq2": seq2,
    }


def build_residue_correspondence(
    seq1: str, seq2: str,
    target_residues: List[Tuple[int, str]],
    ref_residues: List[Tuple[int, str]],
) -> List[Tuple[int, int]]:
    """Retorna lista de (target_resnum, ref_resnum) para colunas alinhadas em
    AMBOS os lados (mapeamento residuo-a-residuo do TMalign)."""
    pairs = []
    i = 0
    j = 0
    n = min(len(seq1), len(seq2))
    for col in range(n):
        c1 = seq1[col]
        c2 = seq2[col]
        gap1 = (c1 == "-")
        gap2 = (c2 == "-")
        if not gap1 and not gap2:
            if i < len(target_residues) and j < len(ref_residues):
                pairs.append((target_residues[i][0], ref_residues[j][0]))
        if not gap1:
            i += 1
        if not gap2:
            j += 1
    return pairs


# ----------------------------
# DSSP por residuo (codigo bruto de 1 letra)
# ----------------------------

def compute_dssp_ss_codes(pdb_path: Path, chain_id: str, dssp_exec: str, drop_unknown: bool) -> Tuple[Dict[int, str], str]:
    """Retorna (dict resnum -> codigo DSSP bruto, mensagem de erro)."""
    try:
        tmp_cif = _write_sanitized_temp_cif(pdb_path, model_index=0, drop_unknown=drop_unknown)
    except Exception as e:
        return {}, f"SANITIZE_FAILED: {e}"

    try:
        structure = load_structure(pdb_path)
        model = next(structure.get_models())
        dssp = DSSP(model, str(tmp_cif), dssp=dssp_exec)
    except Exception as e:
        return {}, f"DSSP_FAILED: {e}"
    finally:
        try:
            tmp_cif.unlink()
        except OSError:
            pass

    chain_obj = None
    for ch in model:
        if ch.id == chain_id:
            chain_obj = ch
            break
    if chain_obj is None:
        chain_obj = next(iter(model))

    ss_by_resnum: Dict[int, str] = {}
    for (ch, resid), d in dssp.property_dict.items():
        hetfield, resseq, icode = resid
        if ch != chain_obj.id or hetfield != " ":
            continue
        code = d[2]
        ss_by_resnum[int(resseq)] = code if code and code.strip() else "-"
    return ss_by_resnum, ""


# ----------------------------
# Por arquivo
# ----------------------------

def process_file(
    target_pdb: Path,
    ref_pdb: Path,
    ref_residues: List[Tuple[int, str]],
    tmalign_exec: str,
    dssp_exec: str,
    drop_unknown: bool,
) -> Tuple[List[Dict], Dict]:
    status = {"file": target_pdb.name, "status": "", "tm_score": "", "rmsd": "", "n_aligned": 0, "error": ""}

    try:
        target_residues = get_chain_residues(target_pdb, chain_id="A")
    except Exception as e:
        status["status"] = "PARSE_FAILED"
        status["error"] = str(e)
        return [], status

    if len(target_residues) < 30:
        status["status"] = "TOO_SHORT_CHAIN"
        return [], status

    try:
        stdout = run_tmalign(tmalign_exec, target_pdb, ref_pdb)
    except Exception as e:
        status["status"] = "TMALIGN_FAILED"
        status["error"] = str(e)
        return [], status

    parsed = parse_tmalign_output(stdout)
    if parsed is None:
        status["status"] = "TMALIGN_PARSE_FAILED"
        return [], status

    status["tm_score"] = round(parsed["tm_score"], 5)
    status["rmsd"] = round(parsed["rmsd"], 3)

    pairs = build_residue_correspondence(parsed["seq1"], parsed["seq2"], target_residues, ref_residues)
    status["n_aligned"] = len(pairs)

    if not pairs:
        status["status"] = "NO_RESIDUES_ALIGNED"
        return [], status

    ss_map, dssp_err = compute_dssp_ss_codes(target_pdb, "A", dssp_exec, drop_unknown)
    if dssp_err:
        status["status"] = "DSSP_FAILED"
        status["error"] = dssp_err
        return [], status

    rows = []
    for target_resnum, ref_resnum in pairs:
        ss_code = ss_map.get(target_resnum)
        if ss_code is None:
            continue
        rows.append({
            "pdb_id": target_pdb.stem.split("_")[0].upper(),
            "ref_position": ref_resnum,
            "target_resnum": target_resnum,
            "ss_code": ss_code,
        })

    status["status"] = "OK"
    return rows, status


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--in_dir", required=True)
    ap.add_argument("--ref_pdb", required=True)
    ap.add_argument("--annotations", required=True, help="step9_annotations.csv (para mapped_class por pdb_id)")
    ap.add_argument("--glob", default="*.pdb")
    ap.add_argument("--tmalign_exec", default="TMalign")
    ap.add_argument("--dssp_exec", default="mkdssp")
    ap.add_argument("--drop_unknown_elements", action="store_true")
    ap.add_argument("--out_csv", required=True)
    ap.add_argument("--out_status", required=True)
    args = ap.parse_args()

    if shutil.which(args.tmalign_exec) is None and not Path(args.tmalign_exec).is_file():
        raise SystemExit(f"ERROR: TMalign executable not found: {args.tmalign_exec}")

    # mapped_class por pdb_id
    class_by_pdb: Dict[str, str] = {}
    with open(args.annotations, newline="", encoding="utf-8") as fh:
        reader = csv.DictReader(fh)
        for row in reader:
            class_by_pdb[row["pdb_id"].upper()] = row["mapped_class"]

    ref_pdb = Path(args.ref_pdb)
    ref_residues = get_chain_residues(ref_pdb, chain_id="A")

    in_dir = Path(args.in_dir)
    files = sorted(in_dir.glob(args.glob))

    all_rows: List[Dict] = []
    status_rows: List[Dict] = []

    for i, f in enumerate(files, 1):
        print(f"[{i}/{len(files)}] {f.name} ... ", end="", flush=True)
        rows, status = process_file(
            f, ref_pdb, ref_residues, args.tmalign_exec, args.dssp_exec, args.drop_unknown_elements,
        )
        pdb_id = f.stem.split("_")[0].upper()
        mapped_class = class_by_pdb.get(pdb_id, "")
        for r in rows:
            r["mapped_class"] = mapped_class
        all_rows.extend(rows)
        status["pdb_id"] = pdb_id
        status["mapped_class"] = mapped_class
        status_rows.append(status)
        print(status["status"])

    out_csv = Path(args.out_csv)
    out_csv.parent.mkdir(parents=True, exist_ok=True)
    with out_csv.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["pdb_id", "mapped_class", "ref_position", "target_resnum", "ss_code"])
        w.writeheader()
        w.writerows(all_rows)

    out_status = Path(args.out_status)
    out_status.parent.mkdir(parents=True, exist_ok=True)
    with out_status.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["file", "pdb_id", "mapped_class", "status", "tm_score", "rmsd", "n_aligned", "error"])
        w.writeheader()
        w.writerows(status_rows)

    ok = sum(1 for r in status_rows if r["status"] == "OK")
    print(f"\nWrote {len(all_rows)} residue rows from {ok}/{len(status_rows)} OK files to {out_csv}")


if __name__ == "__main__":
    main()
