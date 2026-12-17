"""Peptide <-> TCR contacts, per peptide residue, in TCR:pMHC complexes.

Population: that of binders/contact_bfactor/supergroup.py, restricted to
binder_class == "TCR" and to structures with a probable_type == "peptide" chain
in chain_inventory.csv.

Contact criterion: a peptide residue is in contact when >= MIN_CONTACTS (2) of
its atoms have a TCR atom within CONTACT_CUTOFF (4 A) (Biopython
NeighborSearch, all atoms of the file).

The contact is also recorded separately per TCR chain (alpha/beta/gamma/delta,
from binders_annotations_filtered).

Output: results/peptide_tcr/peptide_tcr_contacts.csv (1 row per residue)."""
import pandas as pd
from Bio import PDB
from Bio.PDB import NeighborSearch
from Bio.PDB.Polypeptide import protein_letters_3to1
from analysis.binders.contact_bfactor import supergroup as b
from analysis.common import paths

OUT_CSV = paths.RESULTS / "peptide_tcr" / "peptide_tcr_contacts.csv"
BINDER_ANN = paths.BINDERS_ANNOT_CSV
TCR_CHAIN_NAME = {"TCRa": "alpha", "TCRb": "beta", "TCRg": "gamma", "TCRd": "delta"}


def residue_contacts(res, ns):
    """Number of atoms of the residue with a partner atom within the cutoff."""
    return sum(1 for a in res.get_atoms()
               if ns.search(a.get_vector().get_array(), b.CONTACT_CUTOFF))


def main():
    OUT_CSV.parent.mkdir(parents=True, exist_ok=True)
    df, _ = b.get_supergroup_binder_class_groups()
    tcr = df[df.binder_class == "TCR"]

    inv = pd.read_csv(b.CHAIN_INV_CSV)
    inv["pdb_id"] = inv.pdb_id.str.lower()
    pep = inv[inv.probable_type == "peptide"]

    ann = pd.read_csv(BINDER_ANN)
    ann["pdb_id"] = ann.pdb_id.str.lower()
    def _chain_name(r):
        if r.mapped_class in TCR_CHAIN_NAME:
            return TCR_CHAIN_NAME[r.mapped_class]
        # empty mapped_class: use the classification text
        txt = str(r.classification).lower()
        for k in ("alpha", "beta", "gamma", "delta"):
            if k in txt:
                return k
        return f"chain_{r.new_chain}"
    chain_type = {(r.pdb_id, r.new_chain): _chain_name(r) for r in ann.itertuples()}

    parser = PDB.PDBParser(QUIET=True)
    rows = []
    for _, row in tcr.iterrows():
        p = row.pdb_id
        pep_chains = sorted(pep[pep.pdb_id == p].raw_chain.unique())
        if not pep_chains:
            continue
        model = parser.get_structure(p, f"{b.COMPLEXES_DIR}/{p}_mhc_complex.pdb")[0]
        binder_chains = [c for c in b.get_binder_chains_for_pdb(p, row, inv) if c in model]

        ns_all = NeighborSearch([a for c in binder_chains for a in model[c].get_atoms()])
        ns_by_chain = {c: NeighborSearch(list(model[c].get_atoms())) for c in binder_chains}

        for pc in pep_chains:
            residues = [r for r in model[pc] if r.id[0] != "W"]
            L = len(residues)
            for i, res in enumerate(residues, start=1):
                n_at = residue_contacts(res, ns_all)
                rec = dict(
                    pdb_id=p, gene=row.gene_name, supergroup=row.supergroup,
                    peptide_chain=pc, peptide_len=L, position=i,
                    resname=res.get_resname(),
                    aa=protein_letters_3to1.get(res.get_resname().capitalize(), "X"),
                    n_atoms_in_contact=n_at,
                    contact=n_at >= b.MIN_CONTACTS,
                )
                # contact per TCR chain (alpha/beta/...)
                for c, ns in ns_by_chain.items():
                    ct = chain_type.get((p, c), f"chain_{c}")
                    flag = residue_contacts(res, ns) >= b.MIN_CONTACTS
                    rec[f"contact_{ct}"] = rec.get(f"contact_{ct}", False) or flag
                rows.append(rec)

    out = pd.DataFrame(rows)
    ccols = [c for c in out.columns if c.startswith("contact_")]
    out[ccols] = out[ccols].astype("boolean").fillna(False).astype(bool)
    out.to_csv(OUT_CSV, index=False)
    print(f"{out.pdb_id.nunique()} structures, {len(out)} residues -> {OUT_CSV}")
    print("columns per chain:", ccols)
    print(out.groupby(["peptide_len", "position"]).contact.mean().unstack().round(2))


if __name__ == "__main__":
    main()
