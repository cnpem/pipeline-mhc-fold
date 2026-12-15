# Status of the pmhcxgraph pairwise analysis (ChimeraX) — last updated 2026-09-04

Entry point for resuming this analysis in a new session (Claude or ChimeraX).
Read this first, then `renders_log.md` (full history of pairs/PNGs/gotchas)
and the `findings_*.md` files inside `analysis/` (conclusions per already-closed pair).

## What this analysis is

Visualization + analysis of the conserved contacts of the MHCXGraph pairwise graph
(class-based, `output-pairwise-representatives/PAIRWISE/*/graph_representatives-pairwise_*.json`)
over the full structures (`step9/pdb/5_mhc_complex`), with special focus on
whether the residues "conserved between two MHCs" (according to the graph) actually
touch the binder (TCR/antibody/receptor) of each one.

## Scripts (what each one does and when to use it)

- **`view_pair_contacts.py`** (current folder) — base script. One pair of structures,
  highlighted residues in a single color (`byhetero`), via explicit `SELECTED_COMP_FRAMES`
  or the generic `MIN_COMP`/`MIN_FRAME` filter. Has `SAVED_VIEWS`/
  `ACTIVE_VIEW` (camera orientation shared across pairs), aliases
  `savehi`/`getview`/`labelson`/`labelsoff`/`binderon`/`binderoff`.
- **`analysis/view_pair_frame_colors.py`** — same as the base script, but each
  (component, frame) combination that passes the filter gets its own color (not
  a single color) — to distinguish which group each highlighted residue comes from.
- **`analysis/check_tcr_contacts.py`** — pure Python (NO ChimeraX). Reports
  in text, for each highlighted residue, whether it has an all-atom contact (5 Å cutoff)
  with the binder/TCR of that structure. Use it to validate the numbers before
  drawing in ChimeraX.
- **`analysis/view_tcr_contacts.py`** — the most complete one: color by comp/frame +
  dashed line (`distance`) only between pairs of atoms with a real contact
  (≤5 Å), the involved TCR residue also becomes a stick/label. Extra aliases:
  `contactson`/`contactsoff`.

## Critical gotcha (already fixed, but relevant for any new pair)

The MHC chain in `5_mhc_complex` **is not always "A"** (it is only always "A" in `mhc_only`/the graph
json). E.g.: in `24ST` the MHC is in fact chain A, but the `chain`
column of `step9_annotations.csv` says "C" (which is actually the TCR
beta chain) — **do not trust this csv column**. All the scripts above already
handle this correctly via `find_mhc_chain()` (compares sequence via CA against
`mhc_only`, which is reliable). See full detail in `renders_log.md`.

## Already-closed pairs (visualization + documented findings)

- `1T7V_ZAG vs 1W0V_HLA-B` — first pair, no binder on either side (1T7V only
  has the PEG ligand, not a real peptide).
- `1DE4_HFE vs 5VGD_HLA-C` and `1DE4_HFE vs 1T7V_ZAG` — 1DE4 has the TfR binder
  (transferrin receptor, not a TCR).
- `1XR8_HLA-B vs 4PJA_MR1` — 4PJA has a MAIT TCR. Pending: other frames and
  deeper investigation of the TCR interaction (the contact calculation was
  never done specifically for this pair, only for 24ST/4PJA below).
- **`24ST_HLA-B vs 4PJA_MR1` — the most complete one, with TCR contact calculated and
  documented in `analysis/findings_24st_4pja_tcr_contacts.md`.** Main finding:
  only 1 graph "node" (aligned residue pair) has contact from BOTH
  sides with the TCR at the same time (`GLU162` 24ST ↔ `GLU161` 4PJA); the
  rest of the contact is asymmetric (only one side touches the TCR).
- `24ST_HLA-B vs 3D2U_UL18` — comp2 frame1 (4 nodes) plotted: `GLU75-GLU83`,
  `GLN71-GLN79`, `GLN69-GLN76`, `ILE65-ILE73` (24ST-3D2U). 24ST's `GLU75`
  does NOT touch the 14D7 TCR (7.16 Å, no contact — same residue already checked in the
  exploratory 24ST/3HUJ pair); the main component (comp0, 10 nodes) also does
  not include `THR72`, the only 24ST residue that actually touches the TCR.

**These are the 3 pairs (`24ST vs 4PJA`, `1XR8 vs 4PJA`, `24ST vs 3D2U`) that go
into the article analysis (confirmed by the user, 2026-09-04) — not the 4
CD1-EPCR pairs (`epcr_cd1{a,b,c,d}.png`, generated in batch via
`view_cd1_epcr_batch.py`), which remain as a separate exploration, outside the
official set for now.**

## Suggested next candidates (2026-09-03, not yet chosen/confirmed with the user)

Ranked by `ratio_total_prot_comp` (structural similarity of the graph),
excluding HLA-vs-HLA and within-the-same-family comparisons (MIC-vs-MIC,
CD1-vs-CD1) as being "too similar" to be interesting:

| Pair | Ratio | Why | Has binder? |
|---|---|---|---|
| `4V3D_EPCR vs 7YG3_HLA-B` | 0.375 | new family (EPCR) | no |
| `4V3D_EPCR vs 9D74_HLA-B` | 0.367 | EPCR + **9D74 has an anti-MHC-I Fab** | yes (Fab, 9D74) |
| `4V3D_EPCR vs 9RWI_HLA-G` | 0.365 | EPCR vs HLA Class Ib | no |
| `1T7V_ZAG vs 24ST_HLA-B` | 0.363 | same TCR 14D7 already characterized, new partner (ZAG) | yes (TCR, 24ST) |
| `5T70_HLA-B vs 7KP0_CD1a` | 0.327 | **5T70 has KIR3DL1** (NK receptor, new binder type) | yes (KIR3DL1, 5T70) |
| `4PJA_MR1 vs 9EK4_HLA-B` / `7S8A_HLA-B` / `6IEX_HLA-B` | 0.26–0.34 | more MR1 partners (varying the HLA-B side) | yes (MAIT TCR, 4PJA) |
| `4V3D_EPCR vs 9OHT_CD1c` | 0.286 | EPCR vs CD1c | no |
| `9OHT_CD1c vs 9RWI_HLA-G` | 0.276 | CD1c vs HLA-G | no |

We have not yet cross-checked this list against the pairs the user already had in mind —
next step when resuming the session.

## Where to look further

- `renders_log.md` (current folder) — full history of configured pairs,
  saved PNGs (`savehi`), gotchas.
- `analysis/findings_*.md` — conclusions per already-closed pair.
- `analysis/renders/` and `renders/` — saved PNGs.
