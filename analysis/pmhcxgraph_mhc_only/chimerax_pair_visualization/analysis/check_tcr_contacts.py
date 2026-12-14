"""
Analise (Python puro, sem ChimeraX): pros residuos destacados de cada
estrutura (mesmos grupos comp/frame de view_pair_frame_colors.py), checa se
tem contato com o binder (TCR/anticorpo/receptor) daquela mesma estrutura --
contato = qualquer atomo do residuo a <= CUTOFF_A de qualquer atomo do
binder (all-atom, nao so CA/backbone).

Como rodar:
  python3 check_tcr_contacts.py

Reusa os mesmos paths/logica de deteccao de cadeia MHC/ligante/binder de
view_pair_contacts.py e view_pair_frame_colors.py (funcoes duplicadas de
proposito, convencao do projeto).
"""

import csv
import json
import math
import re

# ============================== CONFIG ==================================

MHC_COMPLEX_DIR = "/home/rocio.maidana/Documents/pMHCfold/version6/pdb_data/filter/step9/pdb/5_mhc_complex"
MHC_ONLY_DIR = "/home/rocio.maidana/Documents/pMHCfold/version6/pdb_data/filter/step9/pdb/1_mhc_only"
STEP9_ANNOTATIONS_CSV = "/home/rocio.maidana/Documents/pMHCfold/version6/pdb_data/filter/step9/pdb/step9_annotations.csv"

STRUCT1_ID = "24st"
STRUCT2_ID = "4pja"

GRAPH_JSON = (
    "/home/rocio.maidana/Documents/pMHCfold/version6/analysis/pmhcxgraph_mhc_only/"
    "output-pairwise-representatives/PAIRWISE/24ST_HLA-B_vs_4PJA_MR1/"
    "graph_representatives-pairwise_24ST_HLA-B_4PJA_MR1.json"
)

MIN_COMP = 0
MIN_FRAME = 0

MHC_CHAIN = "A"
LIGAND_MAX_RESIDUES = 30
CUTOFF_A = 5.0  # angstrom, all-atom

# ============================ FIM CONFIG =================================


def parse_atoms(pdb_path):
    """[{'chain':c,'resnum':n,'resname':r,'atom':a,'xyz':(x,y,z)}, ...] pra
    todo ATOM/HETATM do pdb."""
    atoms = []
    with open(pdb_path) as f:
        for line in f:
            if line.startswith("ATOM") or line.startswith("HETATM"):
                atoms.append({
                    "chain": line[21],
                    "resnum": int(line[22:26]),
                    "resname": line[17:20].strip(),
                    "atom": line[12:16].strip(),
                    "xyz": (float(line[30:38]), float(line[38:46]), float(line[46:54])),
                })
    return atoms


def load_ca_residues(pdb_path, chain=None):
    chains = {}
    with open(pdb_path) as f:
        for line in f:
            if line.startswith("ATOM") and line[12:16].strip() == "CA":
                c = line[21]
                resnum = int(line[22:26])
                resname = line[17:20]
                chains.setdefault(c, {})[resnum] = resname
    if chain is not None:
        return chains.get(chain, {})
    return chains


def find_mhc_chain(struct_id, mhc_complex_path, mhc_only_dir, default=MHC_CHAIN):
    import os
    mhc_only_path = os.path.join(mhc_only_dir, f"{struct_id}_mhc_groove.pdb")
    if not os.path.exists(mhc_only_path):
        return default
    ref = load_ca_residues(mhc_only_path, chain="A")
    if not ref:
        return default
    best_chain, best_score = default, 0
    for chain, resmap in load_ca_residues(mhc_complex_path).items():
        score = sum(1 for resnum, resname in ref.items() if resmap.get(resnum) == resname)
        if score > best_score:
            best_score, best_chain = score, chain
    return best_chain


def find_ligand_chain(pdb_path, mhc_chain, max_residues=LIGAND_MAX_RESIDUES):
    residues_by_chain = {}
    with open(pdb_path) as f:
        for line in f:
            if line.startswith("ATOM") or line.startswith("HETATM"):
                chain = line[21]
                if chain and chain != mhc_chain:
                    resnum = line[22:26]
                    residues_by_chain.setdefault(chain, set()).add(resnum)
    for chain, resnums in residues_by_chain.items():
        if len(resnums) <= max_residues:
            return chain
    return None


def find_binder_chains(pdb_path, mhc_chain, ligand_chain):
    chains = set()
    with open(pdb_path) as f:
        for line in f:
            if line.startswith("ATOM"):
                chain = line[21]
                if chain and chain != mhc_chain and chain != ligand_chain:
                    chains.add(chain)
    return sorted(chains)


def load_comp_frame_groups(graph_json_path, min_comp, min_frame):
    with open(graph_json_path) as f:
        data = json.load(f)
    original_graphs = data["original_graphs"]
    protein_names = {idx: g["name"] for idx, g in original_graphs.items()}
    groups = {}
    for comp_key, comp_val in data.items():
        if comp_key == "original_graphs":
            continue
        comp_idx = comp_val["comp"]
        if comp_idx <= min_comp:
            continue
        for frame_key, frame_val in comp_val["frames"].items():
            frame_idx = int(frame_key)
            if frame_idx <= min_frame:
                continue
            residues_by_protein = {name: set() for name in protein_names.values()}
            for edge in frame_val["nodes"]:
                for protein_idx_str, node in zip(protein_names.keys(), edge):
                    _, _, resnum = node.split(":")
                    resnum = int(re.sub(r"\D", "", resnum))
                    residues_by_protein[protein_names[protein_idx_str]].add(resnum)
            groups[(comp_idx, frame_idx)] = residues_by_protein
    return groups


def dist(a, b):
    return math.sqrt((a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2 + (a[2] - b[2]) ** 2)


def min_dist_residue_to_chains(atoms, chain, resnum, target_chains):
    """Menor distancia all-atom entre o residuo (chain,resnum) e qualquer
    atomo de qualquer cadeia em target_chains. Retorna (min_dist, closest_chain,
    closest_resnum, closest_resname) ou (None, None, None, None) se nao achar."""
    res_atoms = [a for a in atoms if a["chain"] == chain and a["resnum"] == resnum]
    target_atoms = [a for a in atoms if a["chain"] in target_chains]
    best = (None, None, None, None)
    best_d = float("inf")
    for ra in res_atoms:
        for ta in target_atoms:
            d = dist(ra["xyz"], ta["xyz"])
            if d < best_d:
                best_d = d
                best = (d, ta["chain"], ta["resnum"], ta["resname"])
    if best_d == float("inf"):
        return (None, None, None, None)
    return best


def analyze_structure(struct_id, groups, protein_name):
    pdb_path = f"{MHC_COMPLEX_DIR}/{struct_id}_mhc_complex.pdb"
    mhc_chain = find_mhc_chain(struct_id, pdb_path, MHC_ONLY_DIR)
    lig_chain = find_ligand_chain(pdb_path, mhc_chain)
    binder_chains = find_binder_chains(pdb_path, mhc_chain, lig_chain)

    print(f"\n=== {struct_id} (mhc_chain={mhc_chain}, binder={binder_chains}) ===")
    if not binder_chains:
        print("  Sem binder/TCR nessa estrutura -- nada a checar.")
        return

    atoms = parse_atoms(pdb_path)

    for comp_frame, group in sorted(groups.items()):
        resnums = sorted(group.get(protein_name, set()))
        if not resnums:
            continue
        comp_idx, frame_idx = comp_frame
        print(f"  comp{comp_idx} frame{frame_idx}:")
        for resnum in resnums:
            d, t_chain, t_resnum, t_resname = min_dist_residue_to_chains(
                atoms, mhc_chain, resnum, binder_chains
            )
            resname = next(
                (a["resname"] for a in atoms if a["chain"] == mhc_chain and a["resnum"] == resnum),
                "???",
            )
            if d is None:
                print(f"    {resname}{resnum}: residuo nao encontrado")
                continue
            contact = "CONTATO" if d <= CUTOFF_A else "sem contato"
            print(
                f"    {resname}{resnum}: {contact} (min_dist={d:.2f} A, "
                f"mais perto de {t_resname}{t_resnum} cadeia {t_chain})"
            )


def main():
    groups = load_comp_frame_groups(GRAPH_JSON, MIN_COMP, MIN_FRAME)
    protein_names = set()
    for g in groups.values():
        protein_names.update(g.keys())
    name1 = next((n for n in protein_names if n.lower().startswith(STRUCT1_ID)), None)
    name2 = next((n for n in protein_names if n.lower().startswith(STRUCT2_ID)), None)

    print(f"Cutoff all-atom: {CUTOFF_A} A")
    analyze_structure(STRUCT1_ID, groups, name1)
    analyze_structure(STRUCT2_ID, groups, name2)


if __name__ == "__main__":
    main()
