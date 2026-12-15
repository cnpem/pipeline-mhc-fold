"""
Compares the apo cavity (no ligand) with the occupied pocket in the homologous
structure with ligand from the same gene (pair already identified in
best_match_summary.csv).

For each (apo, bound) pair:
  1. TMalign(bound_groove, apo_groove) with rotation matrix -- brings the ligand
     from the bound reference frame to the apo reference frame, and gives the
     residue-to-residue correspondence (TMalign alignment block, same logic as
     get_mhc_helices_alignment_based.py).
  2. Centroid deviation: centroid of the apo cavity (voxels from
     cavity_groove.pdb) vs. centroid of the real ligand (transformed to the
     apo reference frame).
  3. Fraction of apo cavity voxels within ENVELOPE_CUTOFF_A of any transformed
     ligand heavy atom (lock-and-key proxy).
  4. Residues lining the occupied pocket in the bound structure = chain A
     residues (mhc_all, bound native reference frame) within CONTACT_CUTOFF_A
     of any ligand heavy atom -- translated to apo numbering via the TMalign
     correspondence. Jaccard against the residues lining the apo cavity
     (results.toml of the apo groove cavity).
  5. Residues in the symmetric difference classified against the apo
     helix1/helix2 (helices/current/pdb_helix_info_alignment_based.csv).

Does not run pyKVFinder or regenerate data -- only consumes what already exists.
"""
import csv
import os
import re
import subprocess
import tempfile
from pathlib import Path

import numpy as np

try:
    import tomllib
except Exception:
    import tomli as tomllib

ENVELOPE_CUTOFF_A = 3.0
CONTACT_CUTOFF_A = 4.5
TMALIGN_EXEC = os.environ.get("TMALIGN_EXEC", "/home/rocio.maidana/programas/TMalign")

BASE = Path(__file__).resolve().parents[1]  # .../version6/analysis
FILTER = BASE.parent / "pdb_data/filter"
STEP9 = FILTER / "step9/pdb"
MHC_ONLY_DIR = STEP9 / "1_mhc_only"
MHC_ALL_DIR = STEP9 / "3_mhc_all"
LIGANDS_CSV = STEP9 / "modified_pdbs/step9_ligands.csv"
APO_KVFINDER_DIR = BASE / "pykvfinder/kvfinder_results"
HELIX_CSV = BASE / "helices/current/pdb_helix_info_alignment_based.csv"
PAIRS_CSV = Path(__file__).resolve().parent / "best_match_summary.csv"

OUT_DIR = Path(__file__).resolve().parent
OUT_SUMMARY = OUT_DIR / "apo_bound_cavity_comparison_summary.csv"
OUT_DETAIL = OUT_DIR / "apo_bound_cavity_comparison_residue_detail.csv"
MATRICES_DIR = OUT_DIR / "matrices"

STANDARD_AA = {
    "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
    "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL",
}


# ----------------------------
# PDB parsing (fixed-width columns)
# ----------------------------

def parse_pdb_atoms(pdb_path: Path, chain_id: str = None, heavy_only: bool = True):
    """Yield dicts: record, atom_name, resname, chain, resnum, x, y, z."""
    with open(pdb_path) as f:
        for line in f:
            if not (line.startswith("ATOM") or line.startswith("HETATM")):
                continue
            atom_name = line[12:16].strip()
            if heavy_only and atom_name.startswith("H"):
                element_guess = line[76:78].strip() if len(line) >= 78 else ""
                if element_guess == "H" or (not element_guess and atom_name[0] == "H"):
                    continue
            resname = line[17:20].strip()
            chain = line[21]
            if chain_id is not None and chain != chain_id:
                continue
            try:
                resnum = int(line[22:26])
                x = float(line[30:38])
                y = float(line[38:46])
                z = float(line[46:54])
            except ValueError:
                continue
            yield {
                "record": line[:6].strip(),
                "atom_name": atom_name,
                "resname": resname,
                "chain": chain,
                "resnum": resnum,
                "coord": np.array([x, y, z]),
            }


def get_chain_ca_residues(pdb_path: Path, chain_id: str = "A"):
    """Ordered list of (resnum, resname) for standard-AA residues, CA-bearing,
    same convention TMalign uses internally (sequential order in file)."""
    seen = set()
    out = []
    for atom in parse_pdb_atoms(pdb_path, chain_id=chain_id, heavy_only=True):
        if atom["atom_name"] != "CA":
            continue
        if atom["resname"] not in STANDARD_AA:
            continue
        key = (atom["chain"], atom["resnum"])
        if key in seen:
            continue
        seen.add(key)
        out.append((atom["resnum"], atom["resname"]))
    return out


def load_cavity_voxels(cavity_pdb: Path):
    coords = []
    for atom in parse_pdb_atoms(cavity_pdb, chain_id=None, heavy_only=False):
        coords.append(atom["coord"])
    return np.array(coords)


def load_ligand_atoms(mhc_all_pdb: Path, ligand_chains):
    coords = []
    for atom in parse_pdb_atoms(mhc_all_pdb, chain_id=None, heavy_only=True):
        if atom["chain"] in ligand_chains:
            coords.append(atom["coord"])
    return np.array(coords)


def load_chain_a_residue_atoms(mhc_all_pdb: Path):
    """dict resnum -> Nx3 array of heavy-atom coords, chain A, standard AA only."""
    out = {}
    for atom in parse_pdb_atoms(mhc_all_pdb, chain_id="A", heavy_only=True):
        if atom["resname"] not in STANDARD_AA:
            continue
        out.setdefault(atom["resnum"], []).append(atom["coord"])
    return {k: np.array(v) for k, v in out.items()}


# ----------------------------
# TMalign invocation + parsing (same logic as get_mhc_helices_alignment_based.py)
# ----------------------------

def run_tmalign_with_matrix(target_pdb: Path, ref_pdb: Path, matrix_path: Path) -> str:
    result = subprocess.run(
        [TMALIGN_EXEC, str(target_pdb), str(ref_pdb), "-m", str(matrix_path)],
        capture_output=True, text=True, timeout=120,
    )
    return result.stdout


HEADER_RE = {
    "aligned_length": re.compile(r"Aligned length=\s*(\d+)"),
    "rmsd": re.compile(r"RMSD=\s*([\d.]+)"),
    "seq_id": re.compile(r"Seq_ID=n_identical/n_aligned=\s*([\d.]+)"),
}
TMSCORE_CHAIN1_RE = re.compile(r"TM-score=\s*([\d.]+)\s*\(if normalized by length of Chain_1")
TMSCORE_CHAIN2_RE = re.compile(r"TM-score=\s*([\d.]+)\s*\(if normalized by length of Chain_2")


def parse_tmalign_output(stdout: str):
    m_len = HEADER_RE["aligned_length"].search(stdout)
    m_rmsd = HEADER_RE["rmsd"].search(stdout)
    m_tm1 = TMSCORE_CHAIN1_RE.search(stdout)
    m_tm2 = TMSCORE_CHAIN2_RE.search(stdout)
    if not (m_len and m_rmsd and m_tm1 and m_tm2):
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
        "tm_score_avg": (float(m_tm1.group(1)) + float(m_tm2.group(1))) / 2.0,
        "seq1": seq1,
        "seq2": seq2,
    }


def parse_rotation_matrix(matrix_path: Path):
    """Returns (t: (3,), u: (3,3)) such that X = t + u @ x for Chain_1 point x."""
    t = np.zeros(3)
    u = np.zeros((3, 3))
    with open(matrix_path) as f:
        for line in f:
            parts = line.split()
            if len(parts) == 5 and parts[0] in ("0", "1", "2"):
                m = int(parts[0])
                t[m] = float(parts[1])
                u[m] = [float(parts[2]), float(parts[3]), float(parts[4])]
    return t, u


def apply_transform(coords: np.ndarray, t: np.ndarray, u: np.ndarray) -> np.ndarray:
    if coords.size == 0:
        return coords
    return coords @ u.T + t


def build_residue_correspondence(seq1, seq2, target_residues, ref_residues):
    """pairs = (target_resnum, ref_resnum) for aligned columns on both sides."""
    pairs = []
    i, j = 0, 0
    n = min(len(seq1), len(seq2))
    for col in range(n):
        c1, c2 = seq1[col], seq2[col]
        gap1, gap2 = (c1 == "-"), (c2 == "-")
        if not gap1 and not gap2:
            if i < len(target_residues) and j < len(ref_residues):
                pairs.append((target_residues[i][0], ref_residues[j][0]))
        if not gap1:
            i += 1
        if not gap2:
            j += 1
    return pairs


# ----------------------------
# Data loaders
# ----------------------------

EXCLUDED_CLASSES = {"CD SC", "CD chimera", "MR1 SC", "HLA Class Ia SC"}


def load_pairs():
    pairs = []
    with open(PAIRS_CSV, newline="") as f:
        for row in csv.DictReader(f):
            if row["best_match_pdb_id"] == "N/A":
                continue
            if row["mapped_class"] in EXCLUDED_CLASSES:
                continue
            pairs.append({
                "apo_id": row["pdb_id"],
                "bound_id": row["best_match_pdb_id"],
                "gene": row["gene_name"],
                "mapped_class": row["mapped_class"],
            })
    return pairs


def load_ligand_chains_by_pdb():
    out = {}
    with open(LIGANDS_CSV, newline="") as f:
        for row in csv.DictReader(f):
            if row["classification"].strip().lower() != "ligand":
                continue
            out.setdefault(row["pdb"].upper(), []).append(row["chain_id"])
    return out


def load_helix_spans():
    out = {}
    with open(HELIX_CSV, newline="") as f:
        for row in csv.DictReader(f):
            pdb_id = row["file"].replace("_mhc_groove.pdb", "").upper()
            if row["status"] != "OK":
                continue
            out[pdb_id] = {
                "helix1": (int(row["helix1_start"]), int(row["helix1_end"])),
                "helix2": (int(row["helix2_start"]), int(row["helix2_end"])),
            }
    return out


def classify_region(resnum: int, spans: dict) -> str:
    h1_lo, h1_hi = spans["helix1"]
    h2_lo, h2_hi = spans["helix2"]
    if h1_lo <= resnum <= h1_hi:
        return "helix1"
    if h2_lo <= resnum <= h2_hi:
        return "helix2"
    return "non_helix"


def load_apo_lining_residues(apo_id: str):
    """Residues (chain A, standard AA) lining the cavity/cavities tagged
    groove in the apo structure (tags present in cavity_groove.pdb)."""
    result_dir = APO_KVFINDER_DIR / f"{apo_id.lower()}_mhc_groove"
    cavity_groove_pdb = result_dir / "cavity_groove.pdb"
    results_toml = result_dir / "results.toml"

    tags = set()
    for atom in parse_pdb_atoms(cavity_groove_pdb, chain_id=None, heavy_only=False):
        tags.add(atom["resname"])

    with open(results_toml, "rb") as f:
        data = tomllib.load(f)
    residues_section = data.get("RESULTS", {}).get("RESIDUES", {})

    lining = set()
    for tag in tags:
        for resnum_str, chain, resname in residues_section.get(tag, []):
            if chain != "A" or resname not in STANDARD_AA:
                continue
            lining.add(int(resnum_str))

    voxels = load_cavity_voxels(cavity_groove_pdb)
    return lining, voxels


# ----------------------------
# Main
# ----------------------------

def process_pair(pair: dict, ligand_chains_by_pdb: dict, helix_spans: dict):
    """Runs the full apo-vs-bound comparison for ONE pair. Returns
    (summary_row: dict, detail_rows: list[dict])."""
    detail_rows = []
    apo_id, bound_id, gene = pair["apo_id"], pair["bound_id"], pair["gene"]
    row = {
        "apo_id": apo_id, "bound_id": bound_id, "gene_name": gene,
        "mapped_class": pair["mapped_class"], "status": "ok", "note": "",
    }

    apo_groove_pdb = MHC_ONLY_DIR / f"{apo_id.lower()}_mhc_groove.pdb"
    bound_groove_pdb = MHC_ONLY_DIR / f"{bound_id.lower()}_mhc_groove.pdb"
    bound_all_pdb = MHC_ALL_DIR / f"{bound_id.lower()}_mhc_all.pdb"

    if bound_id.upper() not in ligand_chains_by_pdb:
        row["status"] = "FAILED"
        row["note"] = "sem chain de ligante anotada em step9_ligands.csv"
        return row, detail_rows
    ligand_chains = ligand_chains_by_pdb[bound_id.upper()]

    MATRICES_DIR.mkdir(exist_ok=True)
    matrix_path = MATRICES_DIR / f"{apo_id.lower()}_vs_{bound_id.lower()}_matrix.txt"
    stdout = run_tmalign_with_matrix(bound_groove_pdb, apo_groove_pdb, matrix_path)
    parsed = parse_tmalign_output(stdout)
    if parsed is None or not matrix_path.exists():
        row["status"] = "FAILED"
        row["note"] = "TMalign/parsing falhou"
        return row, detail_rows
    t, u = parse_rotation_matrix(matrix_path)

    row["tm_score_avg"] = round(parsed["tm_score_avg"], 5)
    row["rmsd"] = parsed["rmsd"]

    bound_residues = get_chain_ca_residues(bound_groove_pdb, "A")
    apo_residues = get_chain_ca_residues(apo_groove_pdb, "A")
    res_pairs = build_residue_correspondence(
        parsed["seq1"], parsed["seq2"], bound_residues, apo_residues
    )
    bound_to_apo = dict(res_pairs)
    apo_to_bound_native = {apo_r: bound_r for (bound_r, apo_r) in res_pairs}

    apo_lining, apo_voxels = load_apo_lining_residues(apo_id)
    if apo_voxels.size == 0:
        row["status"] = "FAILED"
        row["note"] = "sem cavity_groove.pdb apo"
        return row, detail_rows

    ligand_coords_native = load_ligand_atoms(bound_all_pdb, set(ligand_chains))
    if ligand_coords_native.size == 0:
        row["status"] = "FAILED"
        row["note"] = "sem atomos de ligante encontrados"
        return row, detail_rows
    ligand_coords_apo_frame = apply_transform(ligand_coords_native, t, u)

    apo_centroid = apo_voxels.mean(axis=0)
    ligand_centroid = ligand_coords_apo_frame.mean(axis=0)
    centroid_shift = float(np.linalg.norm(apo_centroid - ligand_centroid))

    diff = apo_voxels[:, None, :] - ligand_coords_apo_frame[None, :, :]
    dist = np.sqrt((diff * diff).sum(axis=2))
    min_dist_per_voxel = dist.min(axis=1)
    voxel_overlap_fraction = float((min_dist_per_voxel <= ENVELOPE_CUTOFF_A).mean())

    chain_a_atoms_native = load_chain_a_residue_atoms(bound_all_pdb)
    bound_lining_native = set()
    for resnum, coords in chain_a_atoms_native.items():
        d = coords[:, None, :] - ligand_coords_native[None, :, :]
        d = np.sqrt((d * d).sum(axis=2))
        if d.min() <= CONTACT_CUTOFF_A:
            bound_lining_native.add(resnum)

    bound_lining_mapped = set()
    n_unmapped = 0
    for resnum in bound_lining_native:
        if resnum in bound_to_apo:
            bound_lining_mapped.add(bound_to_apo[resnum])
        else:
            n_unmapped += 1

    union = apo_lining | bound_lining_mapped
    intersection = apo_lining & bound_lining_mapped
    jaccard = (len(intersection) / len(union)) if union else float("nan")

    only_apo = apo_lining - bound_lining_mapped
    only_bound = bound_lining_mapped - apo_lining

    spans = helix_spans.get(apo_id.upper())
    region_counts = {"apo_only": {"helix1": 0, "helix2": 0, "non_helix": 0},
                      "bound_only": {"helix1": 0, "helix2": 0, "non_helix": 0}}
    if spans is not None:
        for resnum in sorted(only_apo):
            region = classify_region(resnum, spans)
            region_counts["apo_only"][region] += 1
            detail_rows.append({"apo_id": apo_id, "bound_id": bound_id,
                                 "residue_apo_numbering": resnum,
                                 "residue_bound_native_numbering": apo_to_bound_native.get(resnum, ""),
                                 "side": "apo_only", "region": region})
        for resnum in sorted(only_bound):
            region = classify_region(resnum, spans)
            region_counts["bound_only"][region] += 1
            detail_rows.append({"apo_id": apo_id, "bound_id": bound_id,
                                 "residue_apo_numbering": resnum,
                                 "residue_bound_native_numbering": apo_to_bound_native.get(resnum, ""),
                                 "side": "bound_only", "region": region})
        for resnum in sorted(intersection):
            region = classify_region(resnum, spans)
            detail_rows.append({"apo_id": apo_id, "bound_id": bound_id,
                                 "residue_apo_numbering": resnum,
                                 "residue_bound_native_numbering": apo_to_bound_native.get(resnum, ""),
                                 "side": "shared", "region": region})
    else:
        row["note"] = (row["note"] + "; " if row["note"] else "") + "sem span de helice pro apo"

    row.update({
        "centroid_shift_angstrom": round(centroid_shift, 3),
        "voxel_overlap_fraction": round(voxel_overlap_fraction, 4),
        "n_apo_voxels": int(apo_voxels.shape[0]),
        "n_apo_lining_residues": len(apo_lining),
        "n_bound_lining_native": len(bound_lining_native),
        "n_bound_lining_mapped": len(bound_lining_mapped),
        "n_bound_unmapped": n_unmapped,
        "jaccard_index": round(jaccard, 4) if union else "N/A",
        "n_only_apo": len(only_apo),
        "n_only_bound": len(only_bound),
        "n_only_apo_helix1": region_counts["apo_only"]["helix1"],
        "n_only_apo_helix2": region_counts["apo_only"]["helix2"],
        "n_only_apo_non_helix": region_counts["apo_only"]["non_helix"],
        "n_only_bound_helix1": region_counts["bound_only"]["helix1"],
        "n_only_bound_helix2": region_counts["bound_only"]["helix2"],
        "n_only_bound_non_helix": region_counts["bound_only"]["non_helix"],
    })
    print(f"{apo_id} vs {bound_id} ({gene}): jaccard={row.get('jaccard_index')} "
          f"centroid_shift={row.get('centroid_shift_angstrom')} "
          f"voxel_overlap={row.get('voxel_overlap_fraction')}")
    return row, detail_rows


def main():
    pairs = load_pairs()
    ligand_chains_by_pdb = load_ligand_chains_by_pdb()
    helix_spans = load_helix_spans()

    summary_rows = []
    detail_rows = []

    for pair in pairs:
        row, pair_detail_rows = process_pair(pair, ligand_chains_by_pdb, helix_spans)
        summary_rows.append(row)
        detail_rows.extend(pair_detail_rows)

    fieldnames = [
        "apo_id", "bound_id", "gene_name", "mapped_class", "status", "note",
        "tm_score_avg", "rmsd", "centroid_shift_angstrom", "voxel_overlap_fraction",
        "n_apo_voxels", "n_apo_lining_residues", "n_bound_lining_native",
        "n_bound_lining_mapped", "n_bound_unmapped", "jaccard_index",
        "n_only_apo", "n_only_bound",
        "n_only_apo_helix1", "n_only_apo_helix2", "n_only_apo_non_helix",
        "n_only_bound_helix1", "n_only_bound_helix2", "n_only_bound_non_helix",
    ]
    with open(OUT_SUMMARY, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        for row in summary_rows:
            writer.writerow({k: row.get(k, "") for k in fieldnames})

    with open(OUT_DETAIL, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=["apo_id", "bound_id", "residue_apo_numbering",
                                                "residue_bound_native_numbering", "side", "region"])
        writer.writeheader()
        writer.writerows(detail_rows)

    print(f"\nSummary: {OUT_SUMMARY}")
    print(f"Per-residue detail: {OUT_DETAIL}")


if __name__ == "__main__":
    main()
