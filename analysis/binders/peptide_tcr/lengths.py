"""Length distribution of the peptides in TCR:pMHC complexes.

Population: that of binders/contact_bfactor/supergroup.py ("full" interface,
dG -200..0 or rosetta_missing, 1 record per pdb_id), with binder_class == "TCR"
and a probable_type == "peptide" chain in chain_inventory.csv.
Length = number of residues (no water) of the peptide chain."""
import pandas as pd
from Bio import PDB
from analysis.binders.contact_bfactor import supergroup as b
from analysis.common import paths

OUT = paths.RESULTS / "peptide_tcr"


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    df, _ = b.get_supergroup_binder_class_groups()
    tcr = df[df.binder_class == "TCR"]
    inv = pd.read_csv(b.CHAIN_INV_CSV)
    inv["pdb_id"] = inv.pdb_id.str.lower()
    pep = inv[inv.probable_type == "peptide"]
    parser = PDB.PDBParser(QUIET=True)

    rows = []
    for _, r in tcr.iterrows():
        p = r.pdb_id
        chains = sorted(pep[pep.pdb_id == p].raw_chain.unique())
        if not chains:
            continue
        model = parser.get_structure(p, f"{b.COMPLEXES_DIR}/{p}_mhc_complex.pdb")[0]
        for c in chains:
            res = [x for x in model[c] if x.id[0] != "W"]
            rows.append(dict(pdb_id=p, gene=r.gene_name, supergroup=r.supergroup,
                             peptide_chain=c, peptide_len=len(res)))
    out = pd.DataFrame(rows)
    out.to_csv(OUT / "peptide_lengths.csv", index=False)
    print(f"TCR in the population: {len(tcr)} | with peptide: {out.pdb_id.nunique()}")
    print(out.peptide_len.value_counts().sort_index())
    print(pd.crosstab(out.peptide_len, out.supergroup))


if __name__ == "__main__":
    main()
