"""MHC-binder interface population shared by the binder analyses.

  - interface_analysis_curated.csv (+ optional rosetta_missing_supplement.csv: structures
    with a binder and no Rosetta metrics, whose contacts are counted from the PDB);
  - normalized binder_class (sorted tokens + Greek letters in the TCRs);
  - dG_total in [-200, 0] (not applied to the supplement);
  - interface_type == "full".

load_interface_population() returns a dict with df_iface, contacts, ann, SUPP_GENE,
get_binder_chains, ..."""
import numpy as np
import pandas as pd

from analysis.common import paths
from analysis.common.classes import TCR_GREEK_LETTER_MAP, fix_tcr_greek_letters  # noqa: F401  (reexport)

INTERFACE_CSV = paths.BINDER_DATA / "interface_analysis_curated.csv"
SUPPLEMENT_CSV = paths.BINDER_DATA / "rosetta_missing_supplement.csv"
CHAIN_INV_CSV = paths.BINDER_DATA / "chain_inventory.csv"

# chain_inventory types that count as groove ligand
LIGAND_TYPES = {"peptide", "lipid_or_glycolipid", "unknown_ligand"}

DAYHOFF = {
    "CYS": "Sulfur",   "MET": "Sulfur",
    "ASP": "Acid/Amide", "GLU": "Acid/Amide", "ASN": "Acid/Amide", "GLN": "Acid/Amide",
    "LYS": "Basic",    "ARG": "Basic",    "HIS": "Basic",
    "ALA": "Hydrophobic", "VAL": "Hydrophobic", "LEU": "Hydrophobic",
    "ILE": "Hydrophobic", "PRO": "Hydrophobic",
    "GLY": "Small",    "SER": "Small",    "THR": "Small",
    "PHE": "Aromatic", "TYR": "Aromatic", "TRP": "Aromatic",
}


def sort_binder_tokens(x):
    return "|".join(sorted(str(x).split("|"))) if pd.notna(x) else x


def load_interface_population(include_supplement=True, interface_csv=INTERFACE_CSV,
                              supplement_csv=SUPPLEMENT_CSV, chain_inv_csv=CHAIN_INV_CSV,
                              binders_annot_csv=paths.BINDERS_ANNOT_CSV, verbose=True):
    """Loads and filters the interface population."""
    df_iface = pd.read_csv(interface_csv)
    df_iface["rosetta_missing"] = False
    supp_gene = {}
    if include_supplement:
        supp = pd.read_csv(supplement_csv)
        dup = set(supp["pdb_id"].str.lower()) & set(df_iface["pdb_id"].str.lower())
        assert not dup, f"supplement repeats a pdb_id of interface_analysis_curated: {sorted(dup)}"
        supp_gene = dict(zip(supp["pdb_id"].str.lower(), supp["gene_name"]))
        df_iface = pd.concat([df_iface, supp.drop(columns=["note", "gene_name"])], ignore_index=True)
        if verbose:
            print(f"{len(supp)} structures without Rosetta metrics added to df_iface")

    contacts = pd.read_csv(chain_inv_csv)
    contacts["pdb_id"] = contacts["pdb_id"].str.lower()
    df_iface["pdb_id"] = df_iface["pdb_id"].str.lower()

    ann = pd.read_csv(binders_annot_csv)
    ann["pdb_id"] = ann["pdb_id"].str.lower()
    df_iface["binder_class"] = df_iface["binder_class"].apply(sort_binder_tokens)
    df_iface["binder_class"] = df_iface["binder_class"].apply(fix_tcr_greek_letters)

    # the dG filter only applies to structures with Rosetta metrics
    df_iface = df_iface[df_iface["dG_total"].between(-200, 0) | df_iface["rosetta_missing"]]
    df_iface = df_iface[df_iface["interface_type"] == "full"]

    missing_ann = sorted(set(df_iface["pdb_id"]) - set(ann["pdb_id"]))
    if missing_ann and verbose:
        print(f"WARNING: {len(missing_ann)} pdb_id(s) without annotation in binders_annotations_filtered "
              f"(binder chains taken from interface_string): {missing_ann}")

    def get_binder_chains(pdb_id, row):
        """Binder chains: binders_annotations_filtered (new_chain); side 2 of
        interface_string when the pdb_id has no annotation."""
        chs = ann[ann["pdb_id"] == pdb_id]["new_chain"].unique().tolist()
        if not chs and pd.notna(row.get("interface_string", np.nan)):
            chs = list(row["interface_string"].split("_")[1])
        return chs

    return dict(df_iface=df_iface, contacts=contacts, ann=ann, SUPP_GENE=supp_gene,
                get_binder_chains=get_binder_chains, DAYHOFF=DAYHOFF,
                TCR_GREEK_LETTER_MAP=TCR_GREEK_LETTER_MAP, fix_tcr_greek_letters=fix_tcr_greek_letters)
