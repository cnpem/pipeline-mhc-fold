"""
ChimeraX script: abre os 4 pares CD1-EPCR (4V3D_EPCR contra 6D64_CD1b,
6V7Y_CD1d, 7KP0_CD1a, 9OHT_CD1c) na MESMA sessao, um par por grupo de
modelos (#1.1/#1.2, #2.1/#2.2, #3.1/#3.2, #4.1/#4.2), e usa o comando nativo
`tile` do ChimeraX pra mostrar os 4 lado a lado (cada tile = 1 par
sobreposto, com camera propria).

Mesma logica de highlight/cor/ligante/binder de `view_pair_contacts.py` e
`view_cd1_epcr_batch.py` (mesma pasta), so que sem fechar a sessao entre
pares -- pensado pra rodar COM interface grafica, pra voce poder rodar e
ajustar cada tile na mao.

Como rodar:
  ChimeraX --script view_cd1_epcr_tiled.py
  (ou dentro do ChimeraX: open view_cd1_epcr_tiled.py)

Depois de aberto: cada tile tem zoom/rotacao independentes (clique num tile
pra ativa-lo, depois mexe o mouse nele). Digite `tile` de novo a qualquer
momento se a janela for redimensionada e o layout desarrumar.
"""

import csv
import json
import os
import re
from chimerax.core.commands import run

# ============================== CONFIG ==================================

MHC_COMPLEX_DIR = "/home/rocio.maidana/Documents/pMHCfold/version6/pdb_data/filter/step9/pdb/5_mhc_complex"
MHC_ONLY_DIR = "/home/rocio.maidana/Documents/pMHCfold/version6/pdb_data/filter/step9/pdb/1_mhc_only"
STEP9_ANNOTATIONS_CSV = "/home/rocio.maidana/Documents/pMHCfold/version6/pdb_data/filter/step9/pdb/step9_annotations.csv"

PAIRWISE_DIR = (
    "/home/rocio.maidana/Documents/pMHCfold/version6/analysis/pmhcxgraph_mhc_only/"
    "output-pairwise-representatives/PAIRWISE"
)

# (struct1_id, struct2_id, pasta_no_PAIRWISE_DIR, sufixo_do_nome_do_json)
PAIRS = [
    ("4v3d", "6d64", "4V3D_EPCR_vs_6D64_CD1b", "4V3D_EPCR_6D64_CD1b"),
    ("4v3d", "6v7y", "4V3D_EPCR_vs_6V7Y_CD1d", "4V3D_EPCR_6V7Y_CD1d"),
    ("4v3d", "7kp0", "4V3D_EPCR_vs_7KP0_CD1a", "4V3D_EPCR_7KP0_CD1a"),
    ("4v3d", "9oht", "4V3D_EPCR_vs_9OHT_CD1c", "4V3D_EPCR_9OHT_CD1c"),
]

MHC_CHAIN = "A"
MIN_COMP = 0
MIN_FRAME = 0

CARTOON_TRANSPARENCY_BG_PCT = 85
CARTOON_TRANSPARENCY_HIGHLIGHT_PCT = 0

LIGAND_COLOR = "grey"
LIGAND_ATOM_RADIUS_OFFSET = -0.5
LIGAND_TRANSPARENCY_PCT = 70
LIGAND_MAX_RESIDUES = 30

SHOW_BINDER = True

COLOR_CLASS = {
    "HLA Class Ia":     "#2878C8",
    "HLA Class Ib":     "#6BAEE0",
    "HLA Class Ia SC":  "#AAD0F0",
    "CD1":              "#C84820",
    "CD SC":            "#E07860",
    "OMCP":             "#F0A890",
    "EPCR":             "#158060",
    "MR1":              "#60C0A0",
    "MR1 SC":           "#30A080",
    "ZAG":              "#A06010",
    "FcRn":             "#808078",
    "MIC":              "#6058C8",
    "ULBP":             "#9090D8",
    "HFE":              "#C04070",
    "CPXV018":          "#A0A098",
    "UL18":             "#508010",
    "2L":               "#383836",
}
FALLBACK_COLOR = "#888888"

CARTOON_WIDTH = 2.5
CARTOON_THICKNESS = 1
LABEL_HEIGHT = 1.0

# ============================ FIM CONFIG =================================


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


def get_annotation_row(struct_id, csv_path):
    with open(csv_path, newline="") as f:
        for row in csv.DictReader(f):
            if row["pdb_id"].lower() == struct_id.lower():
                return row
    return None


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


def get_mapped_class(struct_id, csv_path):
    row = get_annotation_row(struct_id, csv_path)
    return row["mapped_class"] if row else None


def load_highlight_residues(graph_json_path, min_comp, min_frame):
    with open(graph_json_path) as f:
        data = json.load(f)
    original_graphs = data["original_graphs"]
    protein_names = {idx: g["name"] for idx, g in original_graphs.items()}
    residues_by_protein = {name: set() for name in protein_names.values()}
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
            for edge in frame_val["nodes"]:
                for protein_idx_str, node in zip(protein_names.keys(), edge):
                    chain, resname, resnum = node.split(":")
                    resnum = int(re.sub(r"\D", "", resnum))
                    residues_by_protein[protein_names[protein_idx_str]].add(resnum)
    return residues_by_protein


def resnums_to_spec(model_spec, chain, resnums):
    if not resnums:
        return None
    nums = ",".join(str(n) for n in sorted(resnums))
    return f"{model_spec}/{chain}:{nums}"


def setup_pair(pair_idx, struct1_id, struct2_id, pairwise_folder, json_suffix):
    """Abre o par struct1/struct2 como submodelos #{pair_idx}.1 e
    #{pair_idx}.2, com o mesmo estilo/highlight de view_pair_contacts.py."""
    graph_json = os.path.join(
        PAIRWISE_DIR, pairwise_folder,
        f"graph_representatives-pairwise_{json_suffix}.json",
    )
    print(f"\n===== grupo #{pair_idx}: {struct1_id.upper()} vs {struct2_id.upper()} =====")

    residues_by_protein = load_highlight_residues(graph_json, MIN_COMP, MIN_FRAME)
    for name, resnums in residues_by_protein.items():
        print(f"  {name}: {len(resnums)} residuos -> {sorted(resnums)}")

    protein_names = list(residues_by_protein.keys())
    name1 = next(n for n in protein_names if n.lower().startswith(struct1_id))
    name2 = next(n for n in protein_names if n.lower().startswith(struct2_id))

    struct1_path = f"{MHC_COMPLEX_DIR}/{struct1_id}_mhc_complex.pdb"
    struct2_path = f"{MHC_COMPLEX_DIR}/{struct2_id}_mhc_complex.pdb"

    mhc_chain1 = find_mhc_chain(struct1_id, struct1_path, MHC_ONLY_DIR)
    mhc_chain2 = find_mhc_chain(struct2_id, struct2_path, MHC_ONLY_DIR)
    print(f"Cadeia MHC no 5_mhc_complex: {struct1_id}={mhc_chain1}, {struct2_id}={mhc_chain2}")

    mapped_class1 = get_mapped_class(struct1_id, STEP9_ANNOTATIONS_CSV)
    mapped_class2 = get_mapped_class(struct2_id, STEP9_ANNOTATIONS_CSV)
    struct1_color = COLOR_CLASS.get(mapped_class1, FALLBACK_COLOR)
    struct2_color = COLOR_CLASS.get(mapped_class2, FALLBACK_COLOR)

    m1_id = f"{pair_idx}.1"
    m2_id = f"{pair_idx}.2"
    run(session, f"open {struct1_path} id {m1_id}")  # noqa: F821 -- session e global do ChimeraX
    run(session, f"open {struct2_path} id {m2_id}")  # noqa: F821

    model1, model2 = f"#{m1_id}", f"#{m2_id}"

    run(session, f"cartoon {model1} {model2}")
    for spec in (model1, model2):
        run(
            session,
            f"cartoon style {spec} protein modeHelix default arrows true "
            f"width {CARTOON_WIDTH} thickness {CARTOON_THICKNESS}",
        )
        run(session, f"cartoon suppressBackboneDisplay {spec} false")
    run(session, f"color {model1} {struct1_color}")
    run(session, f"color {model2} {struct2_color}")
    run(session, f"transparency {model1} {model2} {CARTOON_TRANSPARENCY_BG_PCT} cartoons")

    run(session, f"hide {model1} {model2} atoms")

    lig_chain1 = find_ligand_chain(struct1_path, mhc_chain1)
    lig_chain2 = find_ligand_chain(struct2_path, mhc_chain2)
    for model_spec, lig_chain in ((model1, lig_chain1), (model2, lig_chain2)):
        if lig_chain is None:
            continue
        lig_spec = f"{model_spec}/{lig_chain}"
        run(session, f"show {lig_spec} atoms")
        run(session, f"style {lig_spec} sphere")
        run(session, f"size {lig_spec} atomRadius {LIGAND_ATOM_RADIUS_OFFSET}")
        run(session, f"color {lig_spec} {LIGAND_COLOR}")
        run(session, f"transparency {lig_spec} {LIGAND_TRANSPARENCY_PCT} target a")

    binder_chains1 = find_binder_chains(struct1_path, mhc_chain1, lig_chain1)
    binder_chains2 = find_binder_chains(struct2_path, mhc_chain2, lig_chain2)
    binder_specs = [
        f"{model_spec}/{c}"
        for model_spec, chains in ((model1, binder_chains1), (model2, binder_chains2))
        for c in chains
    ]
    if binder_specs:
        print(f"Binder detectado: {' '.join(binder_specs)}")
        if not SHOW_BINDER:
            run(session, f"hide {' '.join(binder_specs)} cartoons")
    else:
        print("Nenhum binder detectado nesse par.")

    spec1 = resnums_to_spec(model1, mhc_chain1, residues_by_protein[name1])
    spec2 = resnums_to_spec(model2, mhc_chain2, residues_by_protein[name2])

    for spec in (spec1, spec2):
        if spec is None:
            continue
        run(session, f"transparency {spec} {CARTOON_TRANSPARENCY_HIGHLIGHT_PCT} cartoons")
        run(session, f"select {spec}")
        run(session, "show sel atoms")
        run(session, "style sel stick")
        run(session, "transparency sel 0 atoms")
        run(session, "color sel byhetero")
        run(session, f"label sel residues height {LABEL_HEIGHT}")

    run(session, "select clear")
    run(session, f"view {model1} {model2}")


def main():
    run(session, "set bgcolor white")  # noqa: F821
    run(session, "light soft")
    run(session, "graphics silhouettes false")

    for i, (struct1_id, struct2_id, pairwise_folder, json_suffix) in enumerate(PAIRS, start=1):
        setup_pair(i, struct1_id, struct2_id, pairwise_folder, json_suffix)

    # arranja os 4 grupos (1.1+1.2, 2.1+2.2, ...) lado a lado, cada um com
    # camera propria
    run(session, "tile")
    print("4 pares abertos lado a lado. Clique num tile pra ativa-lo e "
          "girar/zoom so aquele. Digite 'tile' de novo se redimensionar a "
          "janela e o layout desarrumar. Digite 'view all' pra voltar a um "
          "unico grande.")


main()
