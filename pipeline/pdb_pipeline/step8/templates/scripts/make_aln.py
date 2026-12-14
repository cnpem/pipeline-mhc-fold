#!/usr/bin/env python3
import sys
from Bio import PDB, SeqIO
from Bio.PDB.Polypeptide import protein_letters_3to1
from Bio.Align import PairwiseAligner
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from pathlib import Path

DIST_BREAK = 2.5  # Å


# =========================
# UTILIDADES
# =========================

def aa(res):
    if res.resname == "MSE":
        return "M"
    return protein_letters_3to1.get(res.resname, "X")


def load_chain(pdb_file, chain_id):
    parser = PDB.PDBParser(QUIET=True)
    structure = parser.get_structure("X", pdb_file)
    return structure[0][chain_id]


def get_residues(chain):
    return [r for r in chain if PDB.is_aa(r, standard=False)]


def detect_breaks(residues):
    breaks = []
    for i in range(len(residues) - 1):
        r1, r2 = residues[i], residues[i + 1]
        if "C" in r1 and "N" in r2:
            if r1["C"] - r2["N"] > DIST_BREAK:
                breaks.append(i)
    return breaks


def build_segments(residues, breaks):
    segments = []
    start = 0
    for b in breaks:
        segments.append(list(range(start, b + 1)))
        start = b + 1
    segments.append(list(range(start, len(residues))))
    return segments



def fetch_seqres(full_pdb, chain_id):
    for rec in SeqIO.parse(full_pdb, "pdb-seqres"):
        if rec.annotations.get("chain") == chain_id:
            return str(rec.seq)
    raise RuntimeError("SEQRES não encontrada")

def get_chain_seqres(cif_file, chain_id):
    cif = MMCIF2Dict(cif_file)

    entity_ids = cif["_entity_poly.entity_id"]
    strand_ids = cif["_entity_poly.pdbx_strand_id"]
    seqs = cif["_entity_poly.pdbx_seq_one_letter_code_can"]

    for entity, strands, seq in zip(entity_ids, strand_ids, seqs):
        chains = [x.strip() for x in strands.split(",")]

        if chain_id in chains:
            return seq.replace("\n", "").replace(" ", "")

    raise KeyError(f"Chain {chain_id} not found")





# =========================
# ALIGNMENT UTILS
# =========================

def aln_to_strings(aln):
    return aln.format("fasta").splitlines()[1::2]


# =========================
# FEATURES
# =========================

def count_gap_blocks(struct_str):
    blocks, in_gap = 0, False
    for c in struct_str:
        if c == "-":
            if not in_gap:
                blocks += 1
                in_gap = True
        else:
            in_gap = False
    return blocks


def longest_residue_run(struct_str):
    best = cur = 0
    for c in struct_str:
        if c != "-":
            cur += 1
            best = max(best, cur)
        else:
            cur = 0
    return best


def count_internal_gaps(struct_str):
    idx = [i for i, c in enumerate(struct_str) if c != "-"]
    if not idx:
        return 0
    return struct_str[idx[0]:idx[-1]].count("-")


def gap_lengths(struct_str):
    lengths, cur = [], 0
    for c in struct_str:
        if c == "-":
            cur += 1
        else:
            if cur > 0:
                lengths.append(cur)
                cur = 0
    if cur > 0:
        lengths.append(cur)
    return lengths


def count_small_isolated_segments(struct_str, min_size=5):
    segs, cur = [], 0
    for c in struct_str:
        if c != "-":
            cur += 1
        else:
            if cur > 0:
                segs.append(cur)
                cur = 0
    if cur > 0:
        segs.append(cur)
    return sum(1 for s in segs if s < min_size)


# =========================
# SEGMENT CONSISTENCY
# =========================

def segment_consistency_penalty(struct_str, segments):
    struct_to_aln = {}
    s_idx = -1

    for i, c in enumerate(struct_str):
        if c != "-":
            s_idx += 1
            struct_to_aln[s_idx] = i

    penalty = 0

    for seg in segments:
        pos = [struct_to_aln[i] for i in seg if i in struct_to_aln]

        for i in range(len(pos) - 1):
            if pos[i+1] - pos[i] > 1:
                penalty += 25

    return penalty


# =========================
# NOVAS CORREÇÕES (CRÍTICAS)
# =========================

def span_penalty(struct_str):
    idx = [i for i, c in enumerate(struct_str) if c != "-"]
    if not idx:
        return 0

    span = idx[-1] - idx[0] + 1
    density = len(idx) / span

    return (1 - density) * 100


def nterm_truncation_penalty(struct_str):
    for i, c in enumerate(struct_str):
        if c != "-":
            if i < 3:
                return 20
            break
    return 0


def artificial_gap_penalty(struct_str, breaks):
    s_idx = -1
    pos = []

    for i, c in enumerate(struct_str):
        if c != "-":
            s_idx += 1
            pos.append((s_idx, i))

    penalty = 0

    for i in range(len(pos) - 1):
        s1, a1 = pos[i]
        s2, a2 = pos[i+1]

        if a2 - a1 > 1 and s1 not in breaks:
            penalty += 25

    return penalty


# =========================
# SCORE FINAL
# =========================

def score_alignment(aln, breaks, segments):
    struct_str, _ = aln_to_strings(aln)

    gap_blocks = count_gap_blocks(struct_str)
    longest_run = longest_residue_run(struct_str)
    internal_gaps = count_internal_gaps(struct_str)
    lengths = gap_lengths(struct_str)
    small_segments = count_small_isolated_segments(struct_str)

    score = 0

    score -= gap_blocks * 15
    score += longest_run * 2
    score -= min(internal_gaps, 5) * 3

    for L in lengths:
        if L < 5:
            score -= L * 2
        elif L < 20:
            score -= L * 0.5

    score -= small_segments * 25

    # 🔥 novos termos que corrigem seus casos
    score -= segment_consistency_penalty(struct_str, segments)
    score -= span_penalty(struct_str)
    score -= nterm_truncation_penalty(struct_str)
    score -= artificial_gap_penalty(struct_str, breaks)

    return score


# =========================
# MAIN
# =========================

def main(clean_pdb, full_pdb, fasta_out, chain="A", chain_clean=None):

    # 👉 permite chain separado para o clean (extra que você pediu)
    chain_to_use = chain_clean if chain_clean else chain

    clean_chain = load_chain(clean_pdb, chain_to_use)
    residues = get_residues(clean_chain)

    breaks = detect_breaks(residues)
    segments = build_segments(residues, breaks)

    seq_struct = "".join(aa(r) for r in residues)


    ext = Path(full_pdb).suffix.lower()

    if ext == ".pdb":
        full_seq = fetch_seqres(full_pdb, chain)

    elif ext == ".cif":
        full_seq = get_chain_seqres(full_pdb, chain)

    else:
        raise ValueError(f"Formato não suportado: {full_pdb}")

    aligner = PairwiseAligner()
    aligner.mode = "global"
    aligner.open_gap_score = -12
    aligner.extend_gap_score = -10                                                                                                                                         
    aligner.end_gap_score = -10.0 

    alignments = list(aligner.align(seq_struct, full_seq))

    best = max(alignments, key=lambda a: score_alignment(a, breaks, segments))

    struct_str, full_str = aln_to_strings(best)

    # ajustar tamanhos
    if len(struct_str) < len(full_str):
        struct_str += "-" * (len(full_str) - len(struct_str))
    elif len(struct_str) > len(full_str):
        full_str += "-" * (len(struct_str) - len(full_str))

    with open(fasta_out, "w") as f:
        f.write(">structural_with_gaps\n")
        f.write(struct_str + "\n")
        f.write(">full_sequence\n")
        f.write(full_str + "\n")


if __name__ == "__main__":

    # uso:
    # python make_aln.py clean.pdb full.pdb out.fasta A [chain_clean]

    clean_pdb = sys.argv[1]
    full_pdb = sys.argv[2]
    fasta_out = sys.argv[3]

    chain = sys.argv[4] if len(sys.argv) > 4 else "A"
    chain_clean = sys.argv[5] if len(sys.argv) > 5 else None

    main(clean_pdb, full_pdb, fasta_out, chain, chain_clean)
