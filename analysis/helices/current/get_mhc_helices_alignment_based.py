#!/usr/bin/env python3
"""
Deteccao de helix1/helix2 baseada em HOMOLOGIA ESTRUTURAL (TMalign), nao em
DSSP por estrutura.

Metodo (decidido com o usuario, 2026-09-01):
  1. Referencia fixa: representante top1 TM-score de HLA-A (3H7B), com os
     limites de helice definidos manualmente (numeracao de autor, confirmados
     contra a sequencia real do 3H7B: TRP51/TYR84/TYR85/ALA136/GLN180):
       helix1_ref = 51-85  (W51...Y84, estendido +1 ate Y85 -- decisao do
                             usuario em 2026-09-01, span original testado
                             era 51-84)
       helix2_ref = 136-180
  2. Cada estrutura do dataset e alinhada estruturalmente contra a referencia
     via TMalign (nao alinhamento de sequencia -- necessario porque familias
     divergentes como CD1/MR1/EPCR/ZAG/etc. tem baixa identidade de sequencia
     com HLA-A mas conservam o fold do groove).
  3. Correspondencia residuo-a-residuo: usa o proprio mapeamento
     resíduo-a-residuo produzido pelo TMalign (bloco de alinhamento de 3
     linhas do stdout: seq_alvo / marcador / seq_ref), NAO um cutoff de
     distancia 3D arbitrario (Opcao A, escolhida pelo usuario em vez da
     Opcao B de cutoff em Angstrom).
  4. helix1 do alvo = span (min..max, na numeracao propria do alvo) dos
     residuos do alvo alinhados a QUALQUER residuo de helix1_ref (51-84);
     mesma logica para helix2 (136-180).
  5. helix_pct_total continua vindo do DSSP bruto (decisao do usuario) --
     nao depende dos novos limites de helix1/helix2, e a mesma logica de
     get_mhc_helices_v12.py (DSSP_HELIX = {H,G,I} sobre TODA a cadeia).

Saida: CSV com um schema compativel ao pipeline DSSP-based (mesmos nomes de
coluna onde aplicavel), mais colunas de diagnostico do alinhamento
(tm_score, rmsd, aligned_length, seq_id, n_helix1_aligned, n_helix2_aligned).

Uso:
    python3 get_mhc_helices_alignment_based.py \
        --in_dir .../step9/pdb/1_mhc_only \
        --ref_pdb .../step9/pdb/1_mhc_only/3h7b_mhc_groove.pdb \
        --ref_helix1 51-85 --ref_helix2 136-180 \
        --tmalign_exec /home/rocio.maidana/programas/TMalign \
        --dssp_exec <mkdssp 4.5.7> \
        --out_csv pdb_helix_info_alignment_based.csv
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

import numpy as np
from Bio.PDB import PDBParser, MMCIFIO, Select
from Bio.PDB.DSSP import DSSP
from Bio.PDB.Polypeptide import is_aa

DSSP_HELIX = {"H", "G", "I"}

VALID_ONE = {"C", "N", "O", "H", "S", "P", "F", "I", "K"}
VALID_TWO = {
    "BR", "CL", "NA", "MG", "ZN", "FE", "MN", "CU", "NI", "CO", "SI", "AL", "SR", "CD", "CS", "HG", "PT",
    "PB", "SB", "AG", "AU", "BA", "BI", "TI", "ZR", "OS", "IR", "MO", "SE", "KR", "XE", "RB", "V", "CR",
    "W", "U", "LI", "BE", "AS", "GA", "GE", "SN", "TE",
}


# ----------------------------
# Parsing + sanitization (borrowed from get_mhc_helices_v12.py, mesma logica)
# ----------------------------

def load_structure(path: Path):
    parser = PDBParser(QUIET=True, PERMISSIVE=True)
    return parser.get_structure(path.stem, str(path))


def _infer_element_from_name(atom_name: str) -> Optional[str]:
    if not atom_name:
        return None
    name = atom_name.strip().upper()
    lead = name[0]
    if lead in {"C", "N", "O", "S", "H", "P"}:
        return lead
    cand2 = name[:2]
    cand1 = name[:1]
    if cand2 in VALID_TWO:
        return cand2
    if cand1 in VALID_ONE:
        return cand1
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
    """Ordered list of (resnum, resname) for standard-AA residues bearing CA,
    same convention TMalign itself uses internally (sequential order in file)."""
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


def get_ca_coord_map(pdb_path: Path, chain_id: str = "A") -> Dict[int, np.ndarray]:
    structure = load_structure(pdb_path)
    model = next(structure.get_models())
    chain = None
    for ch in model:
        if ch.id == chain_id:
            chain = ch
            break
    if chain is None:
        chain = next(iter(model))
    out = {}
    for res in chain:
        if not is_aa(res, standard=True):
            continue
        if "CA" not in res:
            continue
        out[int(res.id[1])] = res["CA"].get_coord()
    return out


# ----------------------------
# TMalign invocation + alignment parsing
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
    """Returns dict with header metrics + list of (target_resnum_index, ref_resnum_index)
    aligned column pairs (as POSITIONS in the sequential residue lists, 0-based);
    caller maps those back to real resnums via the target/ref residue lists."""
    m_len = HEADER_RE["aligned_length"].search(stdout)
    m_rmsd = HEADER_RE["rmsd"].search(stdout)
    m_seqid = HEADER_RE["seq_id"].search(stdout)
    m_tm = TMSCORE_CHAIN1_RE.search(stdout)
    if not (m_len and m_rmsd and m_tm):
        return None

    lines = stdout.splitlines()
    # Find the 3-line alignment block: a sequence line, a match line (':'/'.'/' '),
    # then another sequence line. The block always follows the
    # "(":" denotes residue pairs..." explanatory line.
    marker_idx = None
    for i, line in enumerate(lines):
        if line.startswith('(":" denotes'):
            marker_idx = i
            break
    if marker_idx is None or marker_idx + 3 >= len(lines):
        return None

    seq1 = lines[marker_idx + 1]
    match_line = lines[marker_idx + 2]
    seq2 = lines[marker_idx + 3]

    if not (len(seq1) == len(match_line) == len(seq2) or
            abs(len(seq1) - len(match_line)) <= 1):
        pass  # tolerate minor trailing-space length mismatches, handled by zip below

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
    """Walk the TMalign alignment columns; consume target/ref residue lists in
    lockstep with non-gap columns; return list of (target_resnum, ref_resnum)
    for columns aligned on BOTH sides (the TMalign residue-to-residue map)."""
    pairs = []
    i = 0  # pointer into target_residues
    j = 0  # pointer into ref_residues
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


def parse_range(spec: str) -> Tuple[int, int]:
    a, b = spec.split("-")
    return int(a), int(b)


# ----------------------------
# Geometry
# ----------------------------

def com(coords: np.ndarray) -> np.ndarray:
    return coords.mean(axis=0)


def mean_nearest_neighbor_dist(A: np.ndarray, B: np.ndarray) -> float:
    if A.size == 0 or B.size == 0:
        return float("nan")
    diff = A[:, None, :] - B[None, :, :]
    dist = np.sqrt((diff * diff).sum(axis=2))
    return float(dist.min(axis=1).mean())


# ----------------------------
# DSSP-based helix_pct_total (identico ao get_mhc_helices_v12.py)
# ----------------------------

def compute_dssp_helix_pct(pdb_path: Path, chain_id: str, dssp_exec: str, drop_unknown: bool) -> Tuple[int, int, float, str]:
    """Returns (n_res_total, helix_count_total, helix_pct_total, error)."""
    try:
        tmp_cif = _write_sanitized_temp_cif(pdb_path, model_index=0, drop_unknown=drop_unknown)
    except Exception as e:
        return 0, 0, 0.0, f"SANITIZE_FAILED: {e}"

    try:
        structure = load_structure(pdb_path)
        model = next(structure.get_models())
        dssp = DSSP(model, str(tmp_cif), dssp=dssp_exec)
    except Exception as e:
        return 0, 0, 0.0, f"DSSP_FAILED: {e}"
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

    residues = [r for r in chain_obj.get_residues() if is_aa(r, standard=True)]
    ordered = [(int(r.id[1]), (r.id[2] or "").strip()) for r in residues]
    ordered_set = set(ordered)

    ss_by_res: Dict[Tuple[int, str], str] = {}
    for (ch, resid), d in dssp.property_dict.items():
        hetfield, resseq, icode = resid
        if ch != chain_obj.id or hetfield != " ":
            continue
        key = (int(resseq), (icode or "").strip())
        if key in ordered_set:
            ss_by_res[key] = d[2]

    n_res_total = len(ordered)
    helix_count_total = sum(1 for key in ordered if ss_by_res.get(key, "C") in DSSP_HELIX)
    helix_pct_total = round(100.0 * helix_count_total / n_res_total, 2) if n_res_total else 0.0
    return n_res_total, helix_count_total, helix_pct_total, ""


# ----------------------------
# Per-file processing
# ----------------------------

def process_file(
    target_pdb: Path,
    ref_pdb: Path,
    ref_residues: List[Tuple[int, str]],
    ref_h1_range: Tuple[int, int],
    ref_h2_range: Tuple[int, int],
    tmalign_exec: str,
    dssp_exec: str,
    drop_unknown: bool,
) -> Dict:
    row = {"file": target_pdb.name, "status": "", "chain": "A", "error": ""}

    try:
        target_residues = get_chain_residues(target_pdb, chain_id="A")
    except Exception as e:
        row["status"] = "PARSE_FAILED"
        row["error"] = str(e)
        return row

    if len(target_residues) < 30:
        row["status"] = "TOO_SHORT_CHAIN"
        return row

    try:
        stdout = run_tmalign(tmalign_exec, target_pdb, ref_pdb)
    except Exception as e:
        row["status"] = "TMALIGN_FAILED"
        row["error"] = str(e)
        return row

    parsed = parse_tmalign_output(stdout)
    if parsed is None:
        row["status"] = "TMALIGN_PARSE_FAILED"
        return row

    row["tm_score"] = round(parsed["tm_score"], 5)
    row["rmsd"] = round(parsed["rmsd"], 3)
    row["aligned_length"] = parsed["aligned_length"]
    row["seq_id"] = round(parsed["seq_id"], 3)

    pairs = build_residue_correspondence(parsed["seq1"], parsed["seq2"], target_residues, ref_residues)

    h1_lo, h1_hi = ref_h1_range
    h2_lo, h2_hi = ref_h2_range

    h1_target_resnums = sorted({t for (t, r) in pairs if h1_lo <= r <= h1_hi})
    h2_target_resnums = sorted({t for (t, r) in pairs if h2_lo <= r <= h2_hi})

    row["n_helix1_aligned"] = len(h1_target_resnums)
    row["n_helix2_aligned"] = len(h2_target_resnums)

    if not h1_target_resnums:
        row["status"] = "NO_HELIX1_ALIGNED"
        return row
    if not h2_target_resnums:
        row["status"] = "NO_HELIX2_ALIGNED"
        return row

    h1_start, h1_end = min(h1_target_resnums), max(h1_target_resnums)
    h2_start, h2_end = min(h2_target_resnums), max(h2_target_resnums)

    row["helix1_start"] = h1_start
    row["helix1_end"] = h1_end
    row["helix1_len"] = h1_end - h1_start + 1
    row["helix2_start"] = h2_start
    row["helix2_end"] = h2_end
    row["helix2_len"] = h2_end - h2_start + 1

    ca_map = get_ca_coord_map(target_pdb, chain_id="A")
    h1_ca = np.asarray([ca_map[r] for r in range(h1_start, h1_end + 1) if r in ca_map], dtype=float)
    h2_ca = np.asarray([ca_map[r] for r in range(h2_start, h2_end + 1) if r in ca_map], dtype=float)

    if h1_ca.size == 0 or h2_ca.size == 0:
        row["status"] = "NO_CA_IN_SPAN"
        return row

    h1_com = com(h1_ca)
    h2_com = com(h2_ca)
    row["helix_com_dist"] = round(float(np.linalg.norm(h1_com - h2_com)), 3)
    row["helix_mean_nn_ca_dist"] = round(mean_nearest_neighbor_dist(h1_ca, h2_ca), 3)

    n_res_total, helix_count_total, helix_pct_total, dssp_err = compute_dssp_helix_pct(
        target_pdb, "A", dssp_exec, drop_unknown
    )
    row["n_res_total"] = n_res_total
    row["helix_count_total"] = helix_count_total
    row["helix_pct_total"] = helix_pct_total
    if dssp_err:
        row["error"] = dssp_err

    groove_helix_count = row["helix1_len"] + row["helix2_len"]
    row["groove_helix_count"] = groove_helix_count
    row["groove_helix_pct"] = round(100.0 * groove_helix_count / n_res_total, 2) if n_res_total else 0.0

    row["status"] = "OK"
    return row


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--in_dir", required=True)
    ap.add_argument("--out_csv", required=True)
    ap.add_argument("--ref_pdb", required=True)
    ap.add_argument("--ref_helix1", default="51-85")
    ap.add_argument("--ref_helix2", default="136-180")
    ap.add_argument("--glob", default="*.pdb")
    ap.add_argument("--tmalign_exec", default="TMalign")
    ap.add_argument("--dssp_exec", default="mkdssp")
    ap.add_argument("--drop_unknown_elements", action="store_true")
    args = ap.parse_args()

    if shutil.which(args.tmalign_exec) is None and not Path(args.tmalign_exec).is_file():
        raise SystemExit(f"ERROR: TMalign executable not found: {args.tmalign_exec}")

    ref_pdb = Path(args.ref_pdb)
    ref_residues = get_chain_residues(ref_pdb, chain_id="A")
    ref_h1_range = parse_range(args.ref_helix1)
    ref_h2_range = parse_range(args.ref_helix2)

    in_dir = Path(args.in_dir)
    files = sorted(in_dir.glob(args.glob))

    rows = []
    for i, f in enumerate(files, 1):
        print(f"[{i}/{len(files)}] {f.name} ... ", end="", flush=True)
        row = process_file(
            f, ref_pdb, ref_residues, ref_h1_range, ref_h2_range,
            args.tmalign_exec, args.dssp_exec, args.drop_unknown_elements,
        )
        print(row["status"])
        rows.append(row)

    fieldnames = [
        "file", "status", "chain",
        "helix1_start", "helix1_end", "helix1_len",
        "helix2_start", "helix2_end", "helix2_len",
        "helix_com_dist", "helix_mean_nn_ca_dist",
        "n_res_total", "helix_count_total", "helix_pct_total",
        "groove_helix_count", "groove_helix_pct",
        "tm_score", "rmsd", "aligned_length", "seq_id",
        "n_helix1_aligned", "n_helix2_aligned",
        "error",
    ]

    out = Path(args.out_csv)
    out.parent.mkdir(parents=True, exist_ok=True)
    with out.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fieldnames, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)

    ok = sum(1 for r in rows if r.get("status") == "OK")
    print(f"\nWrote {len(rows)} rows to {out} ({ok} OK)")


if __name__ == "__main__":
    main()
