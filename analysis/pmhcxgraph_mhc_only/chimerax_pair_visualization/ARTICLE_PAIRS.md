# Pairs confirmed for the article (pmhcxgraph pairwise, ChimeraX)

Confirmed by the user on 2026-09-08 (4 pairs) and 2026-09-09 (pair 5,
HLA_E_HLA_A). These are the pairs that go into the article — this **replaces**
the broader, still-open list from `STATUS.md`/`renders_log.md`, only for the
purpose of "what is final." Each pair lists: the color of each structure (same
`COLOR_CLASS` palette as the project, see `view_pair_contacts.py`), the
highlighted frames (see "Pending" — still merged into a single selection, not
yet actually separate objects), the binder on each side (if any), and the
residues of each frame.

Residue naming convention: `RESIDUE_STRUCT1 - RESIDUE_STRUCT2`
(order = pair order in the section title).

---

## 1. HLA-A_CD1d — `3OX8_HLA-A vs 6V7Y_CD1d`

![HLA-A vs CD1d, with labels](renders/hla_a_cd1d_label.png)

- **Color:** `3OX8` (HLA Class Ia) = `#2878C8` (blue) · `6V7Y` (CD1) = `#C84820` (reddish-orange/terracotta)
- **Binder:** `3OX8` has no binder · `6V7Y` has nanobody 1D5 (not a TCR)
- **Highlighted frames (2 separate objects):**

| Object | 3OX8 | 6V7Y |
|---|---|---|
| comp1 frame1 | GLN155 | GLN156 |
| comp1 frame1 | GLU152 | GLU153 |
| comp1 frame1 | TRP156 | TRP157 |
| comp1 frame1 | TRP147 | TRP150 |
| comp2 frame1 | THR73 | THR75 |
| comp2 frame1 | SER71 | SER72 |
| comp2 frame1 | VAL76 | VAL78 |
| comp2 frame1 | ASP77 | ASP77 |

json: `output-pairwise-representatives/PAIRWISE/3OX8_HLA-A_vs_6V7Y_CD1d/graph_representatives-pairwise_3OX8_HLA-A_6V7Y_CD1d.json`

---

## 2. HLA-B_UL18 — `24ST_HLA-B vs 3D2U_UL18`

![HLA-B vs UL18, with labels](renders/hla_b_ul18_label.png)

- **Color:** `24ST` (HLA Class Ia) = `#2878C8` (blue) · `3D2U` (UL18) = `#508010` (olive green)
- **Binder:** `24ST` has TCR 14D7 (chains B/A alpha/beta) · `3D2U` has no binder
- **Highlighted frames (1 object):**

| Object | 24ST | 3D2U |
|---|---|---|
| comp2 frame1 | GLU75 | GLU83 |
| comp2 frame1 | GLN71 | GLN79 |
| comp2 frame1 | GLN69 | GLN76 |
| comp2 frame1 | ILE65 | ILE73 |

- **TCR contact note:** `GLU75` (24ST) does NOT touch the 14D7 TCR (7.16 Å,
  no contact — same residue already checked in the exploratory 24ST/3HUJ pair). The
  main component of this pair (comp0, 10 nodes, not highlighted here) also
  does not include `THR72`, the only 24ST residue that actually touches the TCR.

json: `output-pairwise-representatives/PAIRWISE/24ST_HLA-B_vs_3D2U_UL18/graph_representatives-pairwise_24ST_HLA-B_3D2U_UL18.json`

---

## 3. MR1_HLA-B — `24ST_HLA-B vs 4PJA_MR1`

![MR1 vs HLA-B, with labels](renders/mr1_hla_b_label.png)

- **Color:** `24ST` (HLA Class Ia) = `#2878C8` (blue) · `4PJA` (MR1) = `#60C0A0` (aquamarine)
- **Binder:** `24ST` has TCR 14D7 (chains B/A) · `4PJA` has MAIT TCR (chains C/D)
- **Highlighted frames (3 separate objects — comp1 frame1, comp1 frame2, and comp3 frame1, each togglable independently):**

| Object | 24ST | 4PJA |
|---|---|---|
| comp1 frame1 | ARG169 | ARG168 |
| comp1 frame1 | TRP166 | TRP165 |
| comp1 frame1 | LEU171 | LEU170 |
| comp1 frame1 | GLU162 | GLU161 |
| comp1 frame1 | GLU160 | GLU159 |
| comp1 frame1 | GLU172 | GLU171 |
| comp1 frame2 | LEU171 | LEU170 |
| comp1 frame2 | TRP166 | TRP165 |
| comp1 frame2 | GLU172 | GLU171 |
| comp1 frame2 | ARG168 | ARG168 |
| comp1 frame2 | GLU162 | GLU161 |
| comp3 frame1 | ARG78 | ARG80 |
| comp3 frame1 | TYR83 | TYR85 |
| comp3 frame1 | ARG81 | ARG83 |
| comp3 frame1 | GLU75 | GLU77 |

- **TCR contact finding, already documented** (`analysis/findings_24st_4pja_tcr_contacts.md`,
  5 Å all-atom cutoff): only **1 node has contact from both sides at the same time**
  — `GLU162` (24ST, comp1 frame1/2) ↔ `GLU161` (4PJA, comp1 frame1/2), 3.41 Å
  on 24ST / 3.02 Å on 4PJA against the respective TCR. On 24ST, `GLU75` (comp3
  frame1) also touches the TCR (2.68 Å). On 4PJA, `TRP165` (comp1, 3.31 Å),
  `ARG168` (comp1, appears in both frames, 4.65 Å) and `ARG80` (comp3, 4.78 Å)
  also touch the MAIT TCR. The rest (most of comp1, comp3 on the 24ST side)
  has no contact (5–19 Å).

json: `output-pairwise-representatives/PAIRWISE/24ST_HLA-B_vs_4PJA_MR1/graph_representatives-pairwise_24ST_HLA-B_4PJA_MR1.json`

---

## 4. ZAG_HLA-B — `1T7V_ZAG vs 1W0V_HLA-B`

![ZAG vs HLA-B, with labels](renders/zag_hla_b_label.png)

- **Color:** `1T7V` (ZAG) = `#A06010` (brown/ochre) · `1W0V` (HLA Class Ia) = `#2878C8` (blue)
- **Binder:** neither has a binder (1T7V only has the PEG ligand, P6G; 1W0V
  has a real peptide but no TCR/antibody/receptor)
- **Selection:** explicit — comp1 frames1/2 **removed from the visualization**
  (user request, 2026-09-08); kept are comp2 frame1, comp3 frames1/2/3, and
  comp4 frame1 — **5 separate objects:**

| Object | 1T7V | 1W0V |
|---|---|---|
| comp2 frame1 | LYS143 | LYS146 |
| comp2 frame1 | TRP144 | TRP147 |
| comp2 frame1 | ILE139 | ILE142 |
| comp2 frame1 | TYR83 | TYR84 |
| comp2 frame1 | GLN138 | GLN141 |
| comp3 frame1 | GLU161 | GLU163 |
| comp3 frame1 | ARG167 | ARG169 |
| comp3 frame1 | TYR157 | TYR159 |
| comp3 frame1 | ALA156 | ALA158 |
| comp3 frame1 | GLU159 | GLU161 |
| comp3 frame2 | GLU161 | GLU163 |
| comp3 frame2 | ARG167 | ARG169 |
| comp3 frame2 | GLU159 | GLU161 |
| comp3 frame2 | ALA156 | ALA158 |
| comp3 frame2 | VAL149 | VAL152 |
| comp3 frame2 | GLN152 | GLN155 |
| comp3 frame3 | TYR157 | TYR159 |
| comp3 frame3 | GLU161 | GLU163 |
| comp3 frame3 | ALA156 | ALA158 |
| comp3 frame3 | ARG153 | ARG157 |
| comp4 frame1 | GLN64 | GLN65 |
| comp4 frame1 | LYS67 | LYS68 |
| comp4 frame1 | ALA68 | ALA69 |
| comp4 frame1 | TRP59 | TRP60 |

- No binder on either side, so no TCR contact check applies
  to this pair (a useful contrast for the article — a pair with no immune component).

json: `output-pairwise-representatives/PAIRWISE/1T7V_ZAG_vs_1W0V_HLA-B/graph_representatives-pairwise_1T7V_ZAG_1W0V_HLA-B.json`

---

## 5. HLA_E_HLA_A — `2ESV_HLA-E vs 3OX8_HLA-A`

![HLA-E vs HLA-A, with labels](renders/hla_e_hla_a_label.png)

- **Color:** `2ESV` (HLA Class Ib) = `#6BAEE0` (sky blue) · `3OX8` (HLA Class Ia) = `#2878C8` (blue)
- **Binder:** `2ESV` has a heterodimeric binder (chain C, 196/199 residues +
  chain D, 240 residues) — likely CD94/NKG2 (an NK-cell receptor,
  not a TCR), **not locally confirmed** (no entity description in the
  filtered dataset, check RCSB before publishing); real peptide on chain
  E (9 residues). `3OX8` has no binder, real peptide on chain C (10 residues).
- **Selection:** generic filter `MIN_COMP=0`/`MIN_FRAME=0` (`SELECTED_COMP_FRAMES`
  empty) — every comp>0 and frame>0 of the graph, 5 components (10 comp/frame
  combinations in total), merged into a single selection (same limitation as
  the "Pending" item below, not yet implemented per (comp, frame)):

| Object | 2ESV | 3OX8 |
|---|---|---|
| comp1 frame1 | GLU153 | GLU154 |
| comp1 frame1 | ARG156 | ARG157 |
| comp1 frame1 | GLU172 | GLU173 |
| comp1 frame1 | GLU176 | GLU177 |
| comp1 frame1 | ALA157 | ALA158 |
| comp1 frame1 | THR177 | THR178 |
| comp1 frame1 | THR162 | THR163 |
| comp1 frame1 | TYR158 | TYR159 |
| comp1 frame1 | LYS175 | LYS176 |
| comp1 frame1 | GLU151 | GLU152 |
| comp1 frame1 | TRP166 | TRP167 |
| comp1 frame1 | GLU165 | GLU166 |
| comp1 frame1 | LYS145 | LYS146 |
| comp1 frame1 | GLN140 | GLN141 |
| comp1 frame2 | GLU153 | GLU154 |
| comp1 frame2 | ARG156 | ARG157 |
| comp1 frame2 | GLU172 | GLU173 |
| comp1 frame2 | GLU176 | GLU177 |
| comp1 frame2 | ALA157 | ALA158 |
| comp1 frame2 | THR162 | THR163 |
| comp1 frame2 | TYR158 | TYR159 |
| comp1 frame2 | LYS175 | LYS176 |
| comp1 frame2 | GLU151 | GLU152 |
| comp1 frame2 | TRP166 | TRP167 |
| comp1 frame2 | GLU165 | GLU166 |
| comp1 frame2 | LYS145 | LYS144 |
| comp1 frame3 | GLU153 | GLU154 |
| comp1 frame3 | ARG156 | ARG157 |
| comp1 frame3 | ALA157 | ALA158 |
| comp1 frame3 | THR162 | THR163 |
| comp1 frame3 | TYR158 | TYR159 |
| comp1 frame3 | GLU151 | GLU152 |
| comp1 frame3 | TRP166 | TRP167 |
| comp1 frame3 | GLU165 | GLU166 |
| comp1 frame3 | LYS145 | LYS146 |
| comp1 frame3 | GLN140 | GLN141 |
| comp1 frame3 | GLN155 | GLN155 |
| comp1 frame3 | GLU172 | GLU173 |
| comp1 frame4 | GLU151 | GLU152 |
| comp1 frame4 | GLU153 | GLU154 |
| comp1 frame4 | TYR158 | TYR159 |
| comp1 frame4 | ARG156 | ARG157 |
| comp1 frame4 | GLU165 | GLU166 |
| comp1 frame4 | ALA157 | ALA158 |
| comp1 frame4 | THR162 | THR163 |
| comp1 frame4 | GLN155 | GLN155 |
| comp1 frame4 | TRP166 | TRP167 |
| comp1 frame4 | GLU172 | GLU173 |
| comp1 frame4 | LYS145 | LYS144 |
| comp2 frame1 | HIS168 | HIS145 |
| comp2 frame1 | TRP166 | TRP147 |
| comp2 frame1 | GLU165 | GLU148 |
| comp2 frame1 | LYS169 | LYS144 |
| comp2 frame2 | TRP166 | TRP147 |
| comp2 frame2 | LYS169 | LYS146 |
| comp2 frame2 | HIS168 | HIS145 |
| comp2 frame2 | GLU165 | GLU148 |
| comp3 frame1 | THR79 | THR80 |
| comp3 frame1 | VAL75 | VAL76 |
| comp3 frame1 | ARG74 | ARG75 |
| comp3 frame1 | TYR83 | TYR84 |
| comp3 frame1 | ARG81 | ARG82 |
| comp3 frame1 | GLY82 | GLY83 |
| comp3 frame1 | GLN71 | GLN72 |
| comp3 frame1 | ALA138 | ALA139 |
| comp4 frame1 | ARG64 | ARG65 |
| comp4 frame1 | GLU62 | GLU63 |
| comp4 frame1 | ASP60 | ASP61 |
| comp4 frame1 | GLU57 | GLU58 |
| comp5 frame1 | GLU160 | GLU173 |
| comp5 frame1 | GLU165 | GLU177 |
| comp5 frame1 | ARG156 | ARG169 |
| comp5 frame1 | GLU153 | GLU166 |
| comp5 frame2 | GLU160 | GLU173 |
| comp5 frame2 | GLU165 | GLU177 |
| comp5 frame2 | GLU153 | GLU166 |
| comp5 frame2 | ARG156 | ARG170 |

json: `output-pairwise-representatives/PAIRWISE/2ESV_HLA-E_vs_3OX8_HLA-A/graph_representatives-pairwise_2ESV_HLA-E_3OX8_HLA-A.json`

---

## Pending

- None of these 4 pairs has `SELECTED_COMP_FRAMES` in `view_pair_contacts.py`
  actually written yet as "separate objects" — the current script always
  merges everything into a single selection (one color, one
  `labelson`/`labelsoff` alias for everything). To toggle each frame
  individually in ChimeraX (user request), `view_pair_contacts.py` needs an
  alias per (comp, frame) instead of a single `select`/`label` — not yet implemented.
