#!/usr/bin/env python3

import sys
from Bio import SeqIO


def read_fasta(fasta_file):
    seqs = {}
    for rec in SeqIO.parse(fasta_file, "fasta"):
        seqs[rec.id] = str(rec.seq)
    return seqs["structural_with_gaps"], seqs["full_sequence"]


def parse_blueprint(bp_file):
    return [l.rstrip() for l in open(bp_file) if l.strip()]


def extract_resnum(line):
    return int(line.split()[0])

def find_gaps_with_resnums(struct_seq, full_seq, blueprint):
    """
    Retorna apenas gaps INTERNOS:
    (resnum_anchor_N, resnum_anchor_C, missing_sequence)
    """

    resolved_resnums = [extract_resnum(l) for l in blueprint if not l.startswith("0")]

    gaps = []
    struct_res_idx = -1
    full_pos = 0
    i = 0

    while i < len(struct_seq):

        # resíduo resolvido
        if struct_seq[i] != "-":
            struct_res_idx += 1
            full_pos += 1
            i += 1
            continue

        # início do gap
        gap_start = i
        while i < len(struct_seq) and struct_seq[i] == "-":
            i += 1
        gap_len = i - gap_start
        

        # ----filtara gap com menos de 3 residuos ----

        if len(sys.argv) == 6:
            MIN_GAP = int(sys.argv[5])
        else:
            MIN_GAP = 3
        
        if gap_len < MIN_GAP:
            full_pos += gap_len
            continue


        # IGNORAR N-terminal gap
        if struct_res_idx < 0:
            full_pos += gap_len
            continue

        # IGNORAR C-terminal gap
        if struct_res_idx + 1 >= len(resolved_resnums):
            full_pos += gap_len
            continue

        resnum_N = resolved_resnums[struct_res_idx]
        resnum_C = resolved_resnums[struct_res_idx + 1]

        # sequência correta baseada no alinhamento
        missing_seq = full_seq[full_pos : full_pos + gap_len]

        gaps.append((resnum_N, resnum_C, missing_seq))

        full_pos += gap_len

    return gaps

def build_loops_from_blueprint(output_bp):

    loop_lines = []

    pose_pos = 0
    start = None

    for line in output_bp:

        pose_pos += 1

        is_loop = ("PIKAA" in line) and (" L " in f" {line} ")

        if is_loop and start is None:
            start = pose_pos

        elif not is_loop and start is not None:
            end = pose_pos - 1
            loop_lines.append(
                f"LOOP {start} {end} 0 0 1"
            )
            start = None

    if start is not None:
        loop_lines.append(
            f"LOOP {start} {pose_pos} 0 0 1"
        )

    return loop_lines

def main(fasta_file, bp_in, bp_out, loops_out):

    struct_seq, full_seq = read_fasta(fasta_file)
    blueprint = parse_blueprint(bp_in)

    gaps = find_gaps_with_resnums(struct_seq, full_seq, blueprint)

    output_bp = blueprint[:]
    loop_lines = []

    for resnum_N, resnum_C, missing in gaps:


        # ---- blueprint ----
        idx_N = next(
            i for i, l in enumerate(output_bp)
            if not l.startswith("0") and extract_resnum(l) == resnum_N
        )

        aa_N = output_bp[idx_N].split()[1]
        output_bp[idx_N] = f"{resnum_N} {aa_N} L PIKAA {aa_N}"

        insert_block = [f"0 X L PIKAA {aa}" for aa in missing]

        idx_C = next(
            i for i, l in enumerate(output_bp)
            if not l.startswith("0") and extract_resnum(l) == resnum_C
        )

        aa_C = output_bp[idx_C].split()[1]
        insert_block.append(f"{resnum_C} {aa_C} L PIKAA {aa_C}")

        del output_bp[idx_C]
        output_bp[idx_N + 1 : idx_N + 1] = insert_block

    loop_lines = build_loops_from_blueprint(output_bp)

    # ---- escrever blueprint ----
    with open(bp_out, "w") as f:
        for l in output_bp:
            f.write(l + "\n")

    # ---- escrever loops ----
    with open(loops_out, "w") as f:
        for l in loop_lines:
            f.write(l + "\n")


if __name__ == "__main__":
    if len(sys.argv) != 6:
        sys.exit(
            "Uso:\n"
            "  python patch_remodel.py alignment.fasta in.remodel out.remodel loops.txt min_gap"
        )

    main(sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4])
