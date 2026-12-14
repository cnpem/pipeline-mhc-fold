# HLA allele-group assignment: how it was actually done

The assignment is **sequence-first**. The PDB title is only an independent check and is NOT used in the call.

## Pipeline

1. Take the MHC chain (chain A, alpha1-alpha2 domain) sequence of each entry (Biopython).
2. Reference: IPD-IMGT/HLA `hla_prot.fasta`, release 3.66.0 (2026-10-14). Use all unique reference sequences of the same gene.
3. Exact substring match of the chain sequence against the references. If it matches, the group is the 2-digit prefix of the matching allele(s).
4. If there is no exact match (47 entries), local alignment with Biopython `PairwiseAligner` (BLOSUM62, gap open -10, gap extend -0.5) against all unique reference sequences of the gene. Keep ALL ties at the maximum score. The group is the 2-digit prefix of the tied alleles. In all 47 cases the tied alleles belong to a single group.
5. These 47 entries differ from the closest reference by 1 to 3 substitutions (max 3 in 3KWW/3KXF), no gaps, full-chain coverage except 1 residue in 6Q3K/8ESA/8ESB. `best_alignment_match` counts mismatches only inside the aligned (local) region.

## Independent check (not part of the call)

The allele in the PDB `_struct.title` was compared with the sequence-based call. They agree for everything except:
- 5VWF: typo in the title, sequence says B*57 (kept).
- 8ESH: engineered construct, no group assigned.
- 8ERX: chimera A*11 | A*02 (domain swap), counted in both groups, excluded from single-allele counts.

## Numbers

n = 1,031 (986 Class Ia + 45 Class Ib). The 47 closest-match entries are 23 with no title allele plus 24 with a 2-digit title.

## Not claimed in the text

The substitution patterns (e.g. V100C in B*08:15, C66S in G*01, F137C/Y105C/S168C in E*01:03, C91S in B*27:05) look like engineered constructs, but this was only confirmed from titles of 2AV1/2AV7 and 3SKO. The text therefore does not claim it. 4U1I (T167S/W171L) and 2YPL (S140Y) are unexplained.

## Known loose end

`build_final_2digit_distribution.py` has a hard-coded `REDUNDANT_TXT` path to a scratchpad file that no longer exists. It should read `analysis/redundancy/removal_index.csv`.
