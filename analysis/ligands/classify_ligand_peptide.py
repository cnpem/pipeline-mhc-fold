import csv, glob, os
from collections import defaultdict

LIG_DIR = "/home/rocio.maidana/Documents/pMHCfold/version6/pdb_data/filter/step9/pdb/4_mhc_ligands"
LIG_CSV = "/home/rocio.maidana/Documents/pMHCfold/version6/pdb_data/filter/step9/pdb/modified_pdbs/step9_ligands.csv"

files = {}
for fp in glob.glob(os.path.join(LIG_DIR, "*_mhc_ligands.pdb")):
    base = os.path.basename(fp)
    pid = base.split("_")[0].upper()
    files[pid] = fp

rows = list(csv.DictReader(open(LIG_CSV)))

results = []
missing = []
for row in rows:
    pdb = row["pdb"].upper()
    chain = row["chain_id"]
    fp = files.get(pdb)
    if not fp:
        missing.append(pdb)
        continue
    # group atoms by residue (resseq+icode)
    residues = defaultdict(set)
    resname_by_res = {}
    with open(fp) as f:
        for line in f:
            if line.startswith(("ATOM", "HETATM")) and line[21] == chain:
                resseq = line[22:27]  # resseq+icode
                atomname = line[12:16].strip()
                residues[resseq].add(atomname)
                resname_by_res[resseq] = line[17:20].strip()
    if not residues:
        missing.append(f"{pdb}:{chain}")
        continue
    n_res = len(residues)
    backbone_ok = all({"N","CA","C"}.issubset(atoms) for atoms in residues.values())
    is_peptide = n_res >= 2 and backbone_ok
    resnames = sorted(set(resname_by_res.values()))
    results.append((pdb, chain, n_res, is_peptide, resnames))

n_peptide = sum(1 for r in results if r[3])
n_nonpeptide = sum(1 for r in results if not r[3])
print(f"Total ligand chain entries classified: {len(results)}")
print(f"Peptide ligand chains: {n_peptide}")
print(f"Non-peptide ligand chains: {n_nonpeptide}")
print(f"Missing/unresolved: {len(missing)}")

pdb_peptide = set(r[0] for r in results if r[3])
pdb_nonpeptide = set(r[0] for r in results if not r[3])
both = pdb_peptide & pdb_nonpeptide
print(f"\nUnique PDBs with >=1 peptide ligand chain: {len(pdb_peptide)}")
print(f"Unique PDBs with >=1 non-peptide ligand chain: {len(pdb_nonpeptide)}")
print(f"PDBs with both: {len(both)} -> {sorted(both)}")

print("\n--- non-peptide chains (for spot-check) ---")
for r in results:
    if not r[3]:
        print(r[0], r[1], r[2], r[4])

OUT_CSV = os.path.join(os.path.dirname(os.path.abspath(__file__)), "ligand_peptide_classification.csv")
with open(OUT_CSV, "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["pdb","chain","n_residues","is_peptide","resnames"])
    for r in results:
        w.writerow([r[0], r[1], r[2], r[3], ";".join(r[4])])
