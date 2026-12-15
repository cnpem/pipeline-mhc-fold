# Exclusion of helix outliers in cavity plots (pyKVFinder)

Date: 2026-08-26

## Update 2026-09-02 (2): CORRECTION — exclusion becomes just `9C96,9LLU`; `--helices` switched to `alignment_based`

The "Update 2026-09-02" section below (kept for history) was run with
`--exclude_ids "6ILM,9C96,8VRB,9RUP,9C3E,9RWI,6ZKX,9NKH,9LLU"` (9 IDs, merging
the old DSSP-method list with `9LLU`). **User clarification: wrong.**

With `alignment_based` adopted as the single reference helix method
(user decision, 2026-09-02, see `CLAUDE.md`), the 7 outliers from the old
DSSP method (`6ILM,8VRB,9RUP,9C3E,9RWI,6ZKX,9NKH`) are no longer outliers —
they were an artifact of the old per-structure DSSP method, not a real
biological signal — and go back to being **included** in all analyses, both
helix and cavity, same as had already happened in the `helices/alignment_based/`
violin plot (which had already used only `--exclude_ids "9C96,9LLU"` from the
start). The cavity exclusion needs to match that same list of 2.

Everything regenerated with `--exclude_ids "9C96,9LLU"` and, in addition, `--helices`
of `mhc_groove_cavity_characterization.py` switched from
`../helices/pdb_helix_info_v12.csv` (DSSP) to
`../helices/alignment_based/pdb_helix_info_alignment_based.csv` (consistent
with the decision to base all helix analyses on `alignment_based` from now
on). `--exclude_class` unchanged.

Commands used:

```bash
# mhc_groove_cavity_characterization.py (from inside pykvfinder/)
python3 mhc_groove_cavity_characterization.py \
  --cavities kvfinder_results/mhc_only_groove_cavities_summary.csv \
  --annotations /home/rocio.maidana/Documents/pMHCfold/version6/pdb_data/filter/step9/pdb/step9_annotations.csv \
  --helices ../helices/alignment_based/pdb_helix_info_alignment_based.csv \
  --output-prefix output/mhc_groove_cavity \
  --exclude_ids "9C96,9LLU" \
  --exclude_class "HLA Class Ia SC,MR1 SC,CD SC,CD chimera"

python3 generate_cavity_outliers_chimerax.py \
  --measurements output/mhc_groove_cavity_cavity_measurements.csv \
  --output output/cavity_outliers_chimerax.txt

python3 plot_cavity_violins.py \
  --input output/mhc_groove_cavity_cavity_measurements.csv \
  --output_dir output/violins \
  --exclude_ids "9C96,9LLU" \
  --exclude_class "HLA Class Ia SC,MR1 SC,CD SC,CD chimera"

# mhc_groove_fill_ratio.py (from inside pykvfinder-ligands/), full + excl1
python3 mhc_groove_fill_ratio.py \
  --cavities-only ../kvfinder_results/mhc_only_groove_cavities_summary.csv \
  --cavities-all  kvfinder_results_all/mhc_all_groove_cavities_summary.csv \
  --annotations   /home/rocio.maidana/Documents/pMHCfold/version6/pdb_data/filter/step9/pdb/step9_annotations.csv \
  --output-prefix output/mhc_fill_ratio \
  --exclude_ids "9C96,9LLU" \
  --exclude_class "HLA Class Ia SC,MR1 SC,CD SC,CD chimera"

python3 mhc_groove_fill_ratio.py \
  --cavities-only ../kvfinder_results/mhc_only_groove_cavities_summary.csv \
  --cavities-all  kvfinder_results_all/mhc_all_groove_cavities_summary.csv \
  --annotations   /home/rocio.maidana/Documents/pMHCfold/version6/pdb_data/filter/step9/pdb/step9_annotations.csv \
  --output-prefix output/mhc_fill_ratio_excl1 \
  --exclude-fill-ratio-one \
  --exclude_ids "9C96,9LLU" \
  --exclude_class "HLA Class Ia SC,MR1 SC,CD SC,CD chimera"
```

Verified: `6ILM,8VRB,9RUP,9C3E,9RWI,6ZKX,9NKH` reappear in the final CSVs
(except `9C3E`, which remains absent because it is `HLA Class Ia SC`,
excluded by `--exclude_class`, unrelated to the outlier exclusion). Only
`9C96` and `9LLU` remain absent. `--helices` with `alignment_based`: 1234/1234
`helix_mean_nn_ca_dist` matched (it was 1228/1228 with the old v12).

Regenerated outputs (same paths as always, overwritten again):
- `pykvfinder/output/mhc_groove_cavity_*.{png,html,csv,txt}`
- `pykvfinder/output/cavity_outliers_chimerax.txt` (GROUP 1: 17, GROUP 2: 38)
- `pykvfinder/output/violins/violin_*_by_Family.png` / `_by_Gene.png`
- `pykvfinder-ligands/output/mhc_fill_ratio_*` (full version)
- `pykvfinder-ligands/output/mhc_fill_ratio_excl1_*`

## Update 2026-09-02: added `9LLU` to the exclusion (along with `9C96`, already present) — SUPERSEDED, see correction above

User decision: `9C96` and `9LLU`, excluded from the `helices/alignment_based/`
plots (see `CLAUDE.md`, gotcha on the structural-alignment-based helix detection method),
must also be excluded from the cavity analyses (pykvfinder). `9C96` was already covered
(it was part of the old list of 8 DSSP outliers); `9LLU` is new — there is no
automatic signal justifying the exclusion (high TM-score, normal `helix_pct_total`, no
loop remodeling in step8), reason not documented by the user in this session.

`--exclude_ids` went from `"6ILM,9C96,8VRB,9RUP,9C3E,9RWI,6ZKX,9NKH"` (8 IDs) to
`"6ILM,9C96,8VRB,9RUP,9C3E,9RWI,6ZKX,9NKH,9LLU"` (9 IDs) in
`mhc_groove_cavity_characterization.py`, `plot_cavity_violins.py`, and
`mhc_groove_fill_ratio.py`. `--exclude_class` unchanged
(`"HLA Class Ia SC,MR1 SC,CD SC,CD chimera"`). `--helices` unchanged
(`../helices/pdb_helix_info_v12.csv`, DSSP-based) — not switched to the
`alignment_based/` CSV in this round, the scope of this update was only the ID exclusion.

Commands used:

```bash
# mhc_groove_cavity_characterization.py (from inside pykvfinder/)
python3 mhc_groove_cavity_characterization.py \
  --cavities kvfinder_results/mhc_only_groove_cavities_summary.csv \
  --annotations /home/rocio.maidana/Documents/pMHCfold/version6/pdb_data/filter/step9/pdb/step9_annotations.csv \
  --helices ../helices/pdb_helix_info_v12.csv \
  --output-prefix output/mhc_groove_cavity \
  --exclude_ids "6ILM,9C96,8VRB,9RUP,9C3E,9RWI,6ZKX,9NKH,9LLU" \
  --exclude_class "HLA Class Ia SC,MR1 SC,CD SC,CD chimera"

python3 generate_cavity_outliers_chimerax.py \
  --measurements output/mhc_groove_cavity_cavity_measurements.csv \
  --output output/cavity_outliers_chimerax.txt

python3 plot_cavity_violins.py \
  --input output/mhc_groove_cavity_cavity_measurements.csv \
  --output_dir output/violins \
  --exclude_ids "6ILM,9C96,8VRB,9RUP,9C3E,9RWI,6ZKX,9NKH,9LLU" \
  --exclude_class "HLA Class Ia SC,MR1 SC,CD SC,CD chimera"

# mhc_groove_fill_ratio.py (from inside pykvfinder-ligands/), full + excl1
python3 mhc_groove_fill_ratio.py \
  --cavities-only ../kvfinder_results/mhc_only_groove_cavities_summary.csv \
  --cavities-all  kvfinder_results_all/mhc_all_groove_cavities_summary.csv \
  --annotations   /home/rocio.maidana/Documents/pMHCfold/version6/pdb_data/filter/step9/pdb/step9_annotations.csv \
  --output-prefix output/mhc_fill_ratio \
  --exclude_ids "6ILM,9C96,8VRB,9RUP,9C3E,9RWI,6ZKX,9NKH,9LLU" \
  --exclude_class "HLA Class Ia SC,MR1 SC,CD SC,CD chimera"

python3 mhc_groove_fill_ratio.py \
  --cavities-only ../kvfinder_results/mhc_only_groove_cavities_summary.csv \
  --cavities-all  kvfinder_results_all/mhc_all_groove_cavities_summary.csv \
  --annotations   /home/rocio.maidana/Documents/pMHCfold/version6/pdb_data/filter/step9/pdb/step9_annotations.csv \
  --output-prefix output/mhc_fill_ratio_excl1 \
  --exclude-fill-ratio-one \
  --exclude_ids "6ILM,9C96,8VRB,9RUP,9C3E,9RWI,6ZKX,9NKH,9LLU" \
  --exclude_class "HLA Class Ia SC,MR1 SC,CD SC,CD chimera"
```

Regenerated outputs (same paths as always, overwritten):
- `pykvfinder/output/mhc_groove_cavity_*.{png,html,csv,txt}`
- `pykvfinder/output/cavity_outliers_chimerax.txt` (GROUP 1: 17, GROUP 2: 37 —
  same count as the previous round; `9LLU` is not an HLA Class Ia SC/CD/MR1 SC
  excluded by class, but also did not fall into either of the two cavity
  outlier groups)
- `pykvfinder/output/violins/violin_*_by_Family.png` / `_by_Gene.png` (volume,
  area, mean depth)
- `pykvfinder-ligands/output/mhc_fill_ratio_*` (full version)
- `pykvfinder-ligands/output/mhc_fill_ratio_excl1_*` (with `--exclude-fill-ratio-one`)

## Update 2026-08-28: exclusion expanded to HLA Class Ia SC / MR1 SC, and fill-ratio violin style aligned with the helix style

Context: a manual curation fix in `step2-1` (v6) made `HLA Class Ia SC`
(17 structures) and `MR1 SC` (1 structure) actually exist in
`step9_annotations.csv` — previously they were misclassified as plain `HLA Class Ia`/
`MR1` (see `CLAUDE.md`, section "`mapped_class` SC/chimera divergence
between v3 and v6"). Supervisor decision: these two classes join the same
exclusion that already applied to `CD SC`/`CD chimera` in the cavity plots, for
consistency with the helix violin plots (`helices/plots/violin.py`, same
decision applied there).

`--exclude_class` went from `"CD SC,CD chimera"` to
`"HLA Class Ia SC,MR1 SC,CD SC,CD chimera"` in `mhc_groove_cavity_characterization.py`
and `mhc_groove_fill_ratio.py`. Commands used (same as the "Commands
used" section below, only the `--exclude_class` string changed — that
section never had this argument written in the example block, even though the
text above it already mentioned the class exclusion; included here in full for
accuracy):

```bash
# mhc_groove_cavity_characterization.py (from inside pykvfinder/)
python3 mhc_groove_cavity_characterization.py \
  --cavities kvfinder_results/mhc_only_groove_cavities_summary.csv \
  --annotations /home/rocio.maidana/Documents/pMHCfold/version6/pdb_data/filter/step9/pdb/step9_annotations.csv \
  --helices ../helices/pdb_helix_info_v12.csv \
  --output-prefix output/mhc_groove_cavity \
  --exclude_ids "6ILM,9C96,8VRB,9RUP,9C3E,9RWI,6ZKX,9NKH" \
  --exclude_class "HLA Class Ia SC,MR1 SC,CD SC,CD chimera"

python3 generate_cavity_outliers_chimerax.py \
  --measurements output/mhc_groove_cavity_cavity_measurements.csv \
  --output output/cavity_outliers_chimerax.txt

# mhc_groove_fill_ratio.py (from inside pykvfinder-ligands/), full + excl1
python3 mhc_groove_fill_ratio.py \
  --cavities-only ../kvfinder_results/mhc_only_groove_cavities_summary.csv \
  --cavities-all  kvfinder_results_all/mhc_all_groove_cavities_summary.csv \
  --annotations   /home/rocio.maidana/Documents/pMHCfold/version6/pdb_data/filter/step9/pdb/step9_annotations.csv \
  --output-prefix output/mhc_fill_ratio \
  --exclude_ids "6ILM,9C96,8VRB,9RUP,9C3E,9RWI,6ZKX,9NKH" \
  --exclude_class "HLA Class Ia SC,MR1 SC,CD SC,CD chimera"
# + --output-prefix output/mhc_fill_ratio_excl1 --exclude-fill-ratio-one for the second version
```

Regenerated outputs:
- `version6/analysis/pykvfinder/output/mhc_groove_cavity_*.{png,html,csv,txt}`
- `version6/analysis/pykvfinder/output/cavity_outliers_chimerax.txt`
  (inherited from the regenerated `cavity_measurements.csv` — GROUP 1 and GROUP 2
  unchanged from the 2026-08-27 run, neither of the two new classes
  appeared among the outliers)
- `version6/analysis/pykvfinder/pykvfinder-ligands/output/mhc_fill_ratio_*`
  (full version and `excl1`)

**Static violin plot style (`mhc_fill_ratio_*_fill_ratio_violin.png`):**
aligned with the `helices/plots/violin.py` pattern (user decision). Changes
in `plot_fill_ratio_violin()` (`mhc_groove_fill_ratio.py`):
- Orientation: vertical → horizontal (class on the Y axis).
- Class order: by frequency (`value_counts`) → fixed biological order
  (`ORDERED_CLASSES`, same list as `violin.py`).
- Color: raw hex + fixed gray border → pastel fill + accent border
  derived via HSL from the class color (`derive_fill_edge`/`CLASS_FILL_EDGE`,
  ported from `violin.py`).
- Removed the individual jittered points; added the dotted Q1/Q3
  lines (pattern from `draw_violin` in `violin.py`).
- Title: `ax.set_title` → `fig.suptitle` in bold.
The interactive version (Plotly/HTML) was not changed — remains vertical, with
individual points, since it is a separate (interactivity) feature with no
equivalent in the helix plots.

## Update 2026-08-27: also excluding the CD SC / CD chimera classes

Added `--exclude_class` (same pattern as `helices/plots/violin.py`) to
`mhc_groove_cavity_characterization.py` and `pykvfinder-ligands/mhc_groove_fill_ratio.py`,
filtering by `mapped_class` before the plots/statistics. Applied
`--exclude_class "CD SC,CD chimera"` together with the existing `--exclude_ids`
list, for consistency with the helix violin plots (see
CLAUDE.md, section "Classes excluded from the helix violin plots").

Regenerated outputs with both filters combined:
- `version6/analysis/pykvfinder/output/mhc_groove_cavity_*.{png,html,csv,txt}`
  (1265 → 1251 structures: 8 helix pdb_ids + 6 CD SC/CD chimera rows)
- `version6/analysis/pykvfinder/pykvfinder-ligands/mhc_fill_ratio_*`
  (full version)
- `version6/analysis/pykvfinder/pykvfinder-ligands/mhc_fill_ratio_excl1_*`
  (with `--exclude-fill-ratio-one`)

`cavity_outliers_chimerax.txt` was NOT regenerated in this update (generator
script not yet recovered/confirmed, see section below) — it still
reflects only the 2026-08-26 helix exclusion.

## Update 2026-08-27 (2): cavity_outliers_chimerax.txt generator script

Created `generate_cavity_outliers_chimerax.py`, reproducing the logic described
in the comments of the original file (1.5x IQR per class on `volume_A3` for
GROUP 1, `n_cavities == 2` for GROUP 2), from
`output/mhc_groove_cavity_cavity_measurements.csv` (already with both
exclusions applied: 8 helix pdb_ids + CD SC/CD chimera classes).

Result, with `output/cavity_outliers_chimerax.txt` regenerated:
- GROUP 1 (volume outliers): 17 structures — EPCR (7OKU, low), FcRn
  (5WHK, 9OC6, 6NHA, high), HLA Class Ia (9 structures, all high: 3SKO,
  6PAG, 8E2Z, 1M05, 9L4G, 6PA1, 9L4H, 9MEF, 9MEG), HLA Class Ib (5KNM, high),
  MIC (7FI5, low), ZAG (6R2U low, 1T7X high).
- GROUP 2 (n_cavities == 2): 37 structures — same composition as
  2026-08-26 (33 MR1 + 6C09/6CUG/6LA6/4PDC), unaffected by the class
  exclusion (CD1/FcRn/OMCP/MR1 do not include CD SC/CD chimera).

No change relative to the 2026-08-26 list post-helix-exclusion: the
additional CD SC/CD chimera exclusion does not affect either group
(none of those classes' structures appeared among the outliers).

**Uncertainty remains**: as in the previous changelog, there is no guarantee that
the reproduced logic is byte-for-byte identical to that of the lost original
script (e.g.: handling of classes with few samples, ordering, the exact
"low"/"high" criterion). The new script tags low/high for every GROUP 1
row (the original only explicitly tagged it for ZAG); the rest of the
behavior is equivalent.

## Update 2026-08-27 (3): `pykvfinder-ligands/` outputs organized into `output/`

For consistency with `pykvfinder/output/`, the outputs of
`mhc_groove_fill_ratio.py` (`mhc_fill_ratio_*` and `mhc_fill_ratio_excl1_*`)
were moved into `pykvfinder-ligands/output/`. Changed the default of
`--output-prefix` in `mhc_groove_fill_ratio.py` from `mhc_fill_ratio` to
`output/mhc_fill_ratio`, and added `mkdir(parents=True, exist_ok=True)`
for the output folder (same pattern as `mhc_groove_cavity_characterization.py`).
Scripts re-run to confirm they write directly into `output/` with the
new default.

## What was done

Applied to the cavity plots/CSVs (pyKVFinder, v6) the same exclusion list
already used in the helix violin plots (`version6/analysis/helices/helix_outlier_excluded_pdbs.csv`):

```
6ILM,9C96,8VRB,9RUP,9C3E,9RWI,6ZKX,9NKH
```

Reason: two of these PDBs (6ILM and 9C3E) were already also appearing as
outliers in the cavity analysis before the exclusion, suggesting the same root
cause (a gap/loop remodeled in step8 affecting the local trace, both of the
helix and of the cavity). Decision: exclude the entire list (not just the
2 in common) from all cavity plots, for consistency with the helix analysis.

## Scripts changed (marked with `# NEW:`)

- `mhc_groove_cavity_characterization.py` — added `--exclude_ids`
  (same pattern as `helices/plots/violin.py`), applied right before the
  `avg_depth`/`volume > 0` filter.
- `pykvfinder-ligands/mhc_groove_fill_ratio.py` — added `--exclude_ids`,
  applied right after `compute_fill_metrics()`, before `--exclude-fill-ratio-one`.

No business logic was changed beyond the exclusion itself.

## Regenerated outputs

**`version6/analysis/pykvfinder/`** (mhc_only, empty groove — 1265 → 1257 structures):
- `mhc_groove_cavity_depth_vs_volume_by_class.{png,html}`
- `mhc_groove_cavity_depth_vs_volume_by_status.{png,html}`
- `mhc_groove_cavity_depth_vs_volume_by_gene.{png,html}`
- `mhc_groove_cavity_volume_vs_helix.{png,html}`
- `mhc_groove_cavity_cavity_measurements.{csv,txt}`

**`version6/analysis/pykvfinder/pykvfinder-ligands/`** (fill ratio mhc_only vs mhc_all — 1269 → 1261 structures):
- `mhc_fill_ratio_*` (full version)
- `mhc_fill_ratio_excl1_*` (with `--exclude-fill-ratio-one`, removes fill_ratio==1)

Commands used (run from inside `pykvfinder-ligands/` for the fill ratio version):

```bash
# mhc_groove_cavity_characterization.py (from inside pykvfinder/)
python3 mhc_groove_cavity_characterization.py \
  --cavities kvfinder_results/mhc_only_groove_cavities_summary.csv \
  --annotations /home/rocio.maidana/Documents/pMHCfold/version6/pdb_data/filter/step9/pdb/step9_annotations.csv \
  --helices ../helices/pdb_helix_info_v12.csv \
  --output-prefix mhc_groove_cavity \
  --exclude_ids "6ILM,9C96,8VRB,9RUP,9C3E,9RWI,6ZKX,9NKH"

# mhc_groove_fill_ratio.py (from inside pykvfinder-ligands/)
python3 mhc_groove_fill_ratio.py \
  --cavities-only ../kvfinder_results/mhc_only_groove_cavities_summary.csv \
  --cavities-all  kvfinder_results_all/mhc_all_groove_cavities_summary.csv \
  --annotations   /home/rocio.maidana/Documents/pMHCfold/version6/pdb_data/filter/step9/pdb/step9_annotations.csv \
  --output-prefix mhc_fill_ratio \
  --exclude_ids "6ILM,9C96,8VRB,9RUP,9C3E,9RWI,6ZKX,9NKH"
# + --output-prefix mhc_fill_ratio_excl1 --exclude-fill-ratio-one for the second version
```

## `cavity_outliers_chimerax.txt` — regenerated

This file (list for manual checking in ChimeraX) had no generator script
saved anywhere in the repo (not found in bash_history nor in
python_history) — it was redone reproducing the logic described in the file's
own comments (1.5x IQR per class for volume + `n_cavities==2`),
from the already-regenerated `mhc_groove_cavity_cavity_measurements.csv`
(v12-matched, 8 PDBs excluded).

Changes relative to the previous version:
- 6ILM and 9C3E leave GROUP 2 (they were on the helix exclusion list).
  GROUP 2 total: 39 → 37; MR1: 32 → 33 (the old MR1 count was
  inconsistent with the listed total).
- New volume outlier: **3SKO** (HLA-B, 1314.14 Å³, `ligand_only`) —
  did not appear in the previous list.
- **Classification fix**: 7OKU (EPCR) was mistakenly listed under
  the "HLA Class Ia" header in the old file — its real class has always been
  EPCR. Computing the median using the correct class (EPCR, median ~1555 Å³),
  7OKU moves from "high outlier" to **low outlier**.

**Uncertainty**: since there is no confirmed original generator script, there is
no guarantee that the reproduced logic (1.5x IQR, no special handling
for classes with few samples) is byte-for-byte identical to what was
originally used. Worth manually checking if any unexpected discrepancy
appears, especially the 7OKU case.

## Pending

- The style of `mhc_groove_cavity_characterization.py` diverges from the project's
  most recent pattern (`plot_scatter_universal.py`): no shebang, no
  editable-PDF output (`pdf.fonttype=42`), no warning suppression. User
  decision: leave it as is for now, do not align it yet.
