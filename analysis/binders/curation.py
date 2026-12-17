"""Curation of the Rosetta interface table -> interface_analysis_curated.csv + non-Rosetta supplement.

Runs the curation as a single reproducible sequence:

  sync        interface_analysis.csv (Rosetta metrics) + hand-curated classes
              (curation/curated_classes.csv) -> interface_analysis_synced.csv
  remove      drops the PDB_IDs listed in removal_index.csv -> interface_analysis_curated.csv
  overrides   applies data/binders/curation/manual_class_overrides.csv (6 binder_class fixes)
  supplement  structures with a binder that Rosetta did not process -> rosetta_missing_supplement.csv
  all         everything above (default)

Output goes to results/curation/. The tables the analyses actually read live in
data/binders/ (interface_analysis_curated.csv, rosetta_missing_supplement.csv); the `all`
step reports whether what it regenerated matches them.
"""
import filecmp
import sys
from pathlib import Path

import pandas as pd

from analysis.common import paths

CUR = paths.BINDER_DATA / "curation"
ROSETTA_CSV = paths.BINDER_DATA / "rosetta" / "interface_analysis.csv"
CURATED_CLASSES_CSV = CUR / "curated_classes.csv"
OVERRIDES_CSV = CUR / "manual_class_overrides.csv"
FILTERED_CSV = paths.BINDER_DATA / "interface_analysis_curated.csv"
SUPPLEMENT_CSV = paths.BINDER_DATA / "rosetta_missing_supplement.csv"
CHAIN_INV_CSV = paths.BINDER_DATA / "chain_inventory.csv"


# --------------------------------------------------------------------------- sync
COLS_TO_SYNC = ["mhc_superclass", "mhc_class", "binder_class"]
KEY_COLS = ["pdb_id", "interface_type"]


def sync_corrected_classes(curated_path, rosetta_path, out_path):
    """Copies mhc_superclass/mhc_class/binder_class from the curated table into every row of
    the Rosetta table, matching on (pdb_id, interface_type) and falling back to pdb_id alone;
    pdb_ids absent from the curated table keep the values they have."""
    df1 = pd.read_csv(curated_path)
    df2 = pd.read_csv(rosetta_path)
    df1["pdb_id"] = df1["pdb_id"].str.lower()
    df2["pdb_id"] = df2["pdb_id"].str.lower()
    for name, df in (("curated", df1), ("rosetta", df2)):
        missing = [c for c in COLS_TO_SYNC + KEY_COLS if c not in df.columns]
        if missing:
            raise SystemExit(f"ERROR: columns missing from the {name} table: {missing}")

    ambiguous = []
    for pdb_id, group in df1.groupby("pdb_id"):
        for col in COLS_TO_SYNC:
            uniq = group[col].dropna().unique().tolist()
            if len(set(uniq)) > 1:
                ambiguous.append((pdb_id, col, uniq))
    if ambiguous:
        print(f"WARNING: {len(ambiguous)} pdb_id(s) carry more than one value in the curated table; "
              "the pdb_id fallback is ambiguous for them:")
        for pdb_id, col, vals in ambiguous[:20]:
            print(f"  pdb_id={pdb_id}  column={col}  values={vals}")

    lookup_exact = df1.set_index(KEY_COLS)[COLS_TO_SYNC].to_dict(orient="index")
    lookup_by_pdb = df1.drop_duplicates("pdb_id", keep="first").set_index("pdb_id")[COLS_TO_SYNC].to_dict(orient="index")
    n_exact = n_fallback = 0
    rows_new = []
    for idx, row in df2.iterrows():
        key = (row["pdb_id"], row["interface_type"])
        if key in lookup_exact:
            vals = lookup_exact[key]
            n_exact += 1
        elif row["pdb_id"] in lookup_by_pdb:
            vals = lookup_by_pdb[row["pdb_id"]]
            n_fallback += 1
        else:
            rows_new.append(row["pdb_id"])
            continue
        for col in COLS_TO_SYNC:
            df2.at[idx, col] = vals[col]
    print(f"[sync] {len(df2)} rows: {n_exact} exact match, {n_fallback} pdb_id fallback, "
          f"{len(rows_new)} unmatched pdb_id(s) {sorted(set(rows_new))}")
    df2.to_csv(out_path, index=False)
    return out_path


# --------------------------------------------------------------------------- remove
def remove_pdbs(input_csv, removal_csv, out_csv):
    """Drops the listed PDB_IDs, writing plain csv so the kept rows keep their original text."""
    import csv
    with open(removal_csv, newline="") as f:
        remove_ids = {row["PDB_ID"].strip().lower() for row in csv.DictReader(f)}
    kept = removed = 0
    with open(input_csv, newline="") as f_in, open(out_csv, "w", newline="") as f_out:
        reader = csv.DictReader(f_in)
        writer = csv.DictWriter(f_out, fieldnames=reader.fieldnames)
        writer.writeheader()
        for row in reader:
            if row["pdb_id"].strip().lower() in remove_ids:
                removed += 1
            else:
                writer.writerow(row)
                kept += 1
    print(f"[remove] {removed} rows removed, {kept} kept")
    return out_csv


# --------------------------------------------------------------------------- overrides
def apply_overrides(csv_path, overrides_csv, out_csv):
    """Applies single-field fixes (pdb_id, interface_type, column) -> value, editing only that
    field in the CSV text so the other columns keep their original number formatting."""
    import csv
    ov = pd.read_csv(overrides_csv, dtype=str)
    todo = {(r.pdb_id, r.interface_type, r.column): r.value for r in ov.itertuples()}
    with open(csv_path, newline="") as f:
        reader = csv.DictReader(f)
        fields, rows = reader.fieldnames, list(reader)
    done = set()
    for row in rows:
        for col in fields:
            key = (row["pdb_id"].strip().lower(), row["interface_type"], col)
            if key in todo:
                row[col] = todo[key]
                done.add(key)
    missing = set(todo) - done
    if missing:
        print(f"[overrides] WARNING: {len(missing)} override(s) matched no row: {sorted(missing)}")
    with open(out_csv, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        w.writerows(rows)
    print(f"[overrides] {len(done)} fix(es) applied")
    return out_csv


# --------------------------------------------------------------------------- supplement
SUPERCLASS = {
    "HLA Class Ia": "Classical MHC-I",
    "HLA Class Ib": "Non-classical MHC-I",
    "MR1": "MHC-I like", "CD1": "MHC-I like", "FcRn": "MHC-I like",
    "ULBP": "MHC-I like",
}
# pdb_id -> (binder_class, mhc_class, note); classes assigned by hand, the note gives the source:
# step9_annotations (mapped_class of the MHC), binders_annotations_filtered (binder chains and
# class), closest sequence neighbour among the already classified structures, or the RCSB title.
CURATED = {
    "1kcg": ("NKG2D",     "ULBP",         "NKG2D + ULBP3; MHC by closest sequence neighbour (ULBP)"),
    "2gj6": ("TCRa|TCRb", "HLA Class Ia", "step9: HLA-A"),
    "6ilm": ("Echo 6",    "FcRn",         "Echovirus E6 (VP1/VP2/VP3) + FcRn; named after the Echo 11/18/30 entries"),
    "6qio": ("ALB",       "FcRn",         ""),
    "6zky": ("TCRa|TCRb", "HLA Class Ib", "step9: HLA-E"),
    "6zkz": ("TCRa|TCRb", "HLA Class Ib", "step9: HLA-E"),
    "7ndt": ("TCRa|TCRb", "HLA Class Ib", "MHC by sequence (HLA-E)"),
    "7ndu": ("TCRa|TCRb", "HLA Class Ib", "MHC by sequence (HLA-E)"),
    "7pdw": ("TCRa|TCRb", "HLA Class Ia", "MHC by sequence"),
    "7ufj": ("TCRa|TCRb", "MR1",          "step9: MR1"),
    "7zt4": ("TCRa|TCRb", "MR1",          "step9: MR1"),
    "8udr": ("AbH|AbL",   "HLA Class Ia", "step9: HLA-A"),
    "8vr9": ("AbH|AbL",   "HLA Class Ia", "step9: HLA-A"),
    "8vra": ("AbH|AbL",   "HLA Class Ia", "step9: HLA-A"),
    "8vrb": ("AbH|AbL",   "HLA Class Ia", "step9: HLA-A"),
    "8y6x": ("TCRa|TCRb", "MR1",          "step9: MR1"),
    "9bty": ("TCRa|TCRb", "MR1",          "step9: MR1"),
    "9btz": ("TCRa|TCRb", "MR1",          "step9: MR1"),
    "9d95": ("TCRa|TCRb", "HLA Class Ia", "step9: HLA-B"),
    "9ek7": ("TCRa|TCRb", "MR1",          "step9: MR1"),
    "9nfb": ("AbH|AbL",   "HLA Class Ia", "step9: HLA-A"),
    "9nfc": ("AbH|AbL",   "HLA Class Ia", "step9: HLA-A"),
    "9z4r": ("TCRa|TCRb", "MR1",          "step9: MR1"),
    "9llu": ("TCRa|TCRb", "HLA Class Ia", "RCSB: TCR 4414A + p53Y220D-HLA-A2"),
}
# gene_name for the structures step9 has no gene for (closest sequence neighbour)
GENE_FALLBACK = {
    "1kcg": "ULBP", "6ilm": "FcRn", "6qio": "FcRn",
    "7ndt": "HLA-E", "7ndu": "HLA-E", "7pdw": "HLA-A",
    "9llu": "HLA-A",
}
# Interface given explicitly where the chain inventory has no row for the structure
# (9llu: A=MHC, C=peptide, D=TCR, read from the PDB file itself)
MANUAL_IFACE = {"9llu": "AC_D"}


def _interface_string(inv, pdb_id):
    if pdb_id in MANUAL_IFACE:
        return MANUAL_IFACE[pdb_id]
    d = inv[inv["pdb_id"] == pdb_id]
    side1 = "A" + "".join(sorted(d[d["probable_type"].isin(
        {"peptide", "lipid_or_glycolipid", "unknown_ligand"})]["raw_chain"].unique()))
    side2 = "".join(sorted(d[d["probable_type"] == "binder"]["raw_chain"].unique()))
    return f"{side1}_{side2}"


def build_supplement(filtered_csv, out_csv, chain_inv_csv=CHAIN_INV_CSV, step9_csv=paths.STEP9_CSV,
                     complexes_dir=paths.MHC_BINDER_DIR):
    """Builds the table of binder-bearing structures that Rosetta did not process.

    The contact counts of `fig-ss-metrics` come straight from the PDB and need no Rosetta
    metric, so these structures still belong in that population."""
    inv = pd.read_csv(chain_inv_csv)
    inv["pdb_id"] = inv["pdb_id"].str.lower()
    already = set(pd.read_csv(filtered_csv)["pdb_id"].str.lower())
    s9 = pd.read_csv(step9_csv)
    s9["pdb_id"] = s9["pdb_id"].str.lower()
    s9_gene = s9.dropna(subset=["gene_name"]).drop_duplicates("pdb_id").set_index("pdb_id")["gene_name"]
    rows = []
    for pdb_id, (binder_class, mhc_class, note) in CURATED.items():
        assert pdb_id not in already, f"{pdb_id} is already in interface_analysis_curated"
        assert (Path(complexes_dir) / f"{pdb_id}_mhc_complex.pdb").exists(), pdb_id
        rows.append({
            "pdb_id": pdb_id, "interface_type": "full",
            "interface_string": _interface_string(inv, pdb_id),
            "binder_class": binder_class, "mhc_class": mhc_class,
            "mhc_superclass": SUPERCLASS[mhc_class],
            "gene_name": s9_gene.get(pdb_id, GENE_FALLBACK.get(pdb_id)),
            "rosetta_missing": True, "note": note,
        })
    df = pd.DataFrame(rows)
    assert df["gene_name"].notna().all(), df[df["gene_name"].isna()]["pdb_id"].tolist()
    df.to_csv(out_csv, index=False)
    print(f"[supplement] {len(rows)} structures -> {out_csv}")
    return out_csv


# --------------------------------------------------------------------------- CLI
def add_arguments(p):
    p.add_argument("step", nargs="?", default="all", choices=["sync", "remove", "overrides", "supplement", "all"])
    p.add_argument("--rosetta-csv", default=ROSETTA_CSV, help="output of `rosetta` (interface_analysis.csv)")
    p.add_argument("--curated-classes", default=CURATED_CLASSES_CSV, help="table with the hand-curated classes")
    p.add_argument("--out", default=None, help="output folder (default: results/<analysis>/)")


def main(args):
    out = Path(args.out) if args.out else paths.results("curation")
    out.mkdir(parents=True, exist_ok=True)
    synced = out / "interface_analysis_synced.csv"
    raw = out / "interface_analysis_curated_raw.csv"
    curated = out / "interface_analysis_curated.csv"
    steps = ["sync", "remove", "overrides", "supplement"] if args.step == "all" else [args.step]
    if "sync" in steps:
        sync_corrected_classes(args.curated_classes, args.rosetta_csv, synced)
    if "remove" in steps:
        remove_pdbs(synced, paths.REMOVAL_INDEX_CSV, raw)
    if "overrides" in steps:
        apply_overrides(raw, OVERRIDES_CSV, curated)
    if "supplement" in steps:
        build_supplement(curated if curated.exists() else FILTERED_CSV, out / "rosetta_missing_supplement.csv")
    if args.step == "all":
        for name, ref in (("interface_analysis_curated.csv", FILTERED_CSV),
                          ("rosetta_missing_supplement.csv", SUPPLEMENT_CSV)):
            same = filecmp.cmp(out / name, ref, shallow=False)
            print(f"[check] {name}: {'matches' if same else 'differs from'} {ref.relative_to(paths.ROOT)}")
            if not same:
                print("        (to adopt the new version, copy it into data/binders/)", file=sys.stderr)
