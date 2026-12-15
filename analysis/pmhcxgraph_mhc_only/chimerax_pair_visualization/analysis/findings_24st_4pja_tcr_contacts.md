# 24ST_HLA-B vs 4PJA_MR1 — highlighted residues that interact with the TCR

Analysis: each "node" of the pairwise graph (`graph_representatives-pairwise_*.json`,
inside each `comp`/`frame`) is actually a **residue pair** — one from
24ST_HLA-B and its aligned counterpart in 4PJA_MR1 (via TMalign). The table
below is per node (pair), not per isolated residue, to make this correspondence
explicit.

Contact criterion: all-atom, 5 Å cutoff (`CUTOFF_A` in `check_tcr_contacts.py`
/ `view_tcr_contacts.py`) against the TCR of that same structure (14D7 in 24ST;
MAIT in 4PJA).

**To reproduce in ChimeraX:** open `view_tcr_contacts.py` (same folder).

## Nodes (comp>0, frame>0), with contact on each side

| Group | Node (24ST ↔ 4PJA) | 24ST contact (dist.) | 4PJA contact (dist.) |
|---|---|---|---|
| comp1 frame1 | GLU162 ↔ GLU161 | **yes** (3.41 Å) | **yes** (3.02 Å) |
| comp1 frame1 | ARG169 ↔ ARG168 | no (14.05 Å) | **yes** (4.65 Å) |
| comp1 frame1 | TRP166 ↔ TRP165 | no (9.01 Å) | **yes** (3.31 Å) |
| comp1 frame1 | LEU171 ↔ LEU170 | no (19.08 Å) | no (14.23 Å) |
| comp1 frame1 | GLU160 ↔ GLU159 | no (7.72 Å) | no (5.56 Å) |
| comp1 frame1 | GLU172 ↔ GLU171 | no (18.90 Å) | no (14.27 Å) |
| comp1 frame2 | GLU162 ↔ GLU161 | **yes** (3.41 Å) | **yes** (3.02 Å) |
| comp1 frame2 | ARG168 ↔ ARG168 | no (12.11 Å) | **yes** (4.65 Å) |
| comp1 frame2 | TRP166 ↔ TRP165 | no (9.01 Å) | **yes** (3.31 Å) |
| comp1 frame2 | LEU171 ↔ LEU170 | no (19.08 Å) | no (14.23 Å) |
| comp1 frame2 | GLU172 ↔ GLU171 | no (18.90 Å) | no (14.27 Å) |
| comp2 frame1 | ARG144 ↔ ARG168 | no (6.84 Å) | **yes** (4.65 Å) |
| comp2 frame1 | LYS145 ↔ LYS167 | no (5.40 Å) | no (11.80 Å) |
| comp2 frame1 | LEU146 ↔ LEU170 | no (7.10 Å) | no (14.23 Å) |
| comp2 frame1 | GLU147 ↔ GLU171 | no (6.17 Å) | no (14.27 Å) |
| comp3 frame1 | GLU75 ↔ GLU77 | **yes** (2.68 Å) | no (8.36 Å) |
| comp3 frame1 | ARG78 ↔ ARG80 | no (9.32 Å) | **yes** (4.78 Å) |
| comp3 frame1 | ARG81 ↔ ARG83 | no (13.57 Å) | no (9.61 Å) |
| comp3 frame1 | TYR83 ↔ TYR85 | no (8.83 Å) | no (18.54 Å) |

## Observations

- **Only 1 node in the entire pair has contact on BOTH sides at the same time**: `GLU162
  (24ST) ↔ GLU161 (4PJA)`, present in comp1 frame1 AND frame2 — the only genuinely
  conserved point of contact between the two MHC+TCR systems.
- **All other nodes with any contact are asymmetric**: the 4PJA side
  (MAIT TCR) contacts at `ARG169↔ARG168`, `TRP166↔TRP165`, `ARG168↔ARG168`
  (comp1), and `ARG144↔ARG168` (comp2), but the corresponding residue in 24ST
  (same structural position, 14D7 TCR) does NOT contact at these same positions. The
  reverse happens only once: `GLU75(24ST, contact) ↔ GLU77(4PJA, no
  contact)`, in comp3.
- **4PJA (MR1 + MAIT TCR) contacts at many more nodes than 24ST** (7 nodes with at
  least one contact, almost all on the 4PJA side) **than 24ST** (2 nodes with
  contact on the 24ST side) — reinforcing that the structural conservation captured by
  the pairwise graph does not imply an equivalent role at the TCR interface in each
  system.
- comp2 introduces no NEW contact node on 24ST, and the only 4PJA
  contact in comp2 (`ARG168`) already appeared in comp1.
- Pending further investigation (see `renders_log.md`): other frames of the graph beyond
  the ones highlighted here, and whether this mostly-unilateral contact pattern
  (4PJA) repeats when comparing other HLA-B/MR1 pairs in the dataset.
