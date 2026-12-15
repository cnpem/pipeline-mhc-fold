"""
ChimeraX script (ANALYSIS): same as view_pair_frame_colors.py (highlighted
residues colored by comp/frame group), but ADDS dashed lines
(ChimeraX distance monitors) between the exact atoms that make all-atom
contact (<= CUTOFF_A) between each highlighted residue and the binder/TCR of
that same structure -- only draws when there is a real contact, not one per
highlighted residue.

How to run:
  ChimeraX --script view_tcr_contacts.py
  (or inside ChimeraX: open view_tcr_contacts.py)

Reuses the contact detection logic of check_tcr_contacts.py (same folder),
except that here, besides reporting the distance, it also draws it in the
scene via `distance atom1 atom2`. Functions duplicated on purpose (project
convention: analysis scripts do not import from each other)."""

import csv
import json
import math
import os
import re
from chimerax.core.commands import run

# ============================== CONFIG ==================================

MHC_COMPLEX_DIR = os.environ.get("MHC_COMPLEX_DIR", "/home/rocio.maidana/Documents/pMHCfold/version6/pdb_data/filter/step9/pdb/5_mhc_complex")
MHC_ONLY_DIR = os.environ.get("MHC_ONLY_DIR", "/home/rocio.maidana/Documents/pMHCfold/version6/pdb_data/filter/step9/pdb/1_mhc_only")
STEP9_ANNOTATIONS_CSV = os.environ.get("STEP9_ANNOTATIONS_CSV", "/home/rocio.maidana/Documents/pMHCfold/version6/pdb_data/filter/step9/pdb/step9_annotations.csv")

STRUCT1_ID = "24st"
STRUCT2_ID = "4pja"

PMHCXGRAPH_DIR = os.environ.get("PMHCXGRAPH_DIR", "/home/rocio.maidana/Documents/pMHCfold/version6/analysis/pmhcxgraph_mhc_only/")

GRAPH_JSON = (
    PMHCXGRAPH_DIR +
    "output-pairwise-representatives/PAIRWISE/24ST_HLA-B_vs_4PJA_MR1/"
    "graph_representatives-pairwise_24ST_HLA-B_4PJA_MR1.json"
)

MIN_COMP = 0
MIN_FRAME = 0

MHC_CHAIN = "A"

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

FRAME_COLOR_PALETTE = [
    "#E69F00", "#56B4E9", "#009E73", "#D55E00", "#CC79A7",
    "#0072B2", "#F0E442", "#999999",
    "#1f77b4", "#ff7f0e", "#2ca02c", "#d62728", "#9467bd",
]

CARTOON_WIDTH = 2.5
CARTOON_THICKNESS = 1

LABEL_HEIGHT = 1.0  # only residues IN CONTACT with the TCR have a label (highlighted + TCR residue)

# all-atom contact between the highlighted residue and the binder/TCR of the same structure
CUTOFF_A = 5.0
CONTACT_LINE_COLOR = "black"
CONTACT_LINE_RADIUS = 0.06
CONTACT_LINE_DASHES = 8

RENDER_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "renders")
SAVE_WIDTH = 4000
SAVE_HEIGHT = 3200
SAVE_SUPERSAMPLE = 4

SAVED_VIEWS = {
    "1T7V_1W0V": (
        "0.95664,0.2843,0.063278,9.9418,"
        "0.27127,-0.9488,0.16185,24.373,"
        "0.10605,-0.13767,-0.98479,-126.85"
    ),
}
ACTIVE_VIEW = "1T7V_1W0V"

# ============================ FIM CONFIG =================================


def parse_atoms(pdb_path):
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


def get_annotation_row(struct_id, csv_path):
    with open(csv_path, newline="") as f:
        for row in csv.DictReader(f):
            if row["pdb_id"].lower() == struct_id.lower():
                return row
    return None


def get_mapped_class(struct_id, csv_path):
    row = get_annotation_row(struct_id, csv_path)
    return row["mapped_class"] if row else None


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


def resnums_to_spec(model_num, chain, resnums):
    if not resnums:
        return None
    nums = ",".join(str(n) for n in sorted(resnums))
    return f"#{model_num}/{chain}:{nums}"


def dist3(a, b):
    return math.sqrt((a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2 + (a[2] - b[2]) ** 2)


def closest_atom_pair(atoms, chain, resnum, target_chains, cutoff):
    """Pair of atoms (highlighted residue, binder atom) with the lowest distance,
    if <= cutoff. Returns None if there is no contact within the cutoff."""
    res_atoms = [a for a in atoms if a["chain"] == chain and a["resnum"] == resnum]
    target_atoms = [a for a in atoms if a["chain"] in target_chains]
    best = None
    best_d = float("inf")
    for ra in res_atoms:
        for ta in target_atoms:
            d = dist3(ra["xyz"], ta["xyz"])
            if d < best_d:
                best_d = d
                best = (ra, ta, d)
    if best is None or best_d > cutoff:
        return None
    return best


def main():
    groups = load_comp_frame_groups(GRAPH_JSON, MIN_COMP, MIN_FRAME)
    print(f"Groups (comp>{MIN_COMP}, frame>{MIN_FRAME}): {sorted(groups.keys())}")

    struct1_path = f"{MHC_COMPLEX_DIR}/{STRUCT1_ID}_mhc_complex.pdb"
    struct2_path = f"{MHC_COMPLEX_DIR}/{STRUCT2_ID}_mhc_complex.pdb"

    mhc_chain1 = find_mhc_chain(STRUCT1_ID, struct1_path, MHC_ONLY_DIR)
    mhc_chain2 = find_mhc_chain(STRUCT2_ID, struct2_path, MHC_ONLY_DIR)
    print(f"MHC chain in the 5_mhc_complex: {STRUCT1_ID}={mhc_chain1}, {STRUCT2_ID}={mhc_chain2}")

    mapped_class1 = get_mapped_class(STRUCT1_ID, STEP9_ANNOTATIONS_CSV)
    mapped_class2 = get_mapped_class(STRUCT2_ID, STEP9_ANNOTATIONS_CSV)
    struct1_color = COLOR_CLASS.get(mapped_class1, FALLBACK_COLOR)
    struct2_color = COLOR_CLASS.get(mapped_class2, FALLBACK_COLOR)

    run(session, f"open {struct1_path}")  # noqa: F821 -- session is a ChimeraX global
    run(session, f"open {struct2_path}")  # noqa: F821

    model1, model2 = "#1", "#2"

    run(session, "set bgcolor white")
    run(session, "light soft")
    run(session, "graphics silhouettes false")

    run(session, f"cartoon {model1} {model2}")
    run(
        session,
        "cartoon style protein modeHelix default arrows true "
        f"width {CARTOON_WIDTH} thickness {CARTOON_THICKNESS}",
    )
    run(session, "cartoon suppressBackboneDisplay false")
    run(session, f"color {model1} {struct1_color}")
    run(session, f"color {model2} {struct2_color}")
    run(session, f"transparency {model1} {model2} {CARTOON_TRANSPARENCY_BG_PCT} cartoons")

    run(session, f"hide {model1} {model2} atoms")

    # ligand
    lig_chain1 = find_ligand_chain(struct1_path, mhc_chain1)
    lig_chain2 = find_ligand_chain(struct2_path, mhc_chain2)
    for model_num, lig_chain in ((1, lig_chain1), (2, lig_chain2)):
        if lig_chain is None:
            continue
        lig_spec = f"#{model_num}/{lig_chain}"
        run(session, f"show {lig_spec} atoms")
        run(session, f"style {lig_spec} sphere")
        run(session, f"size {lig_spec} atomRadius {LIGAND_ATOM_RADIUS_OFFSET}")
        run(session, f"color {lig_spec} {LIGAND_COLOR}")
        run(session, f"transparency {lig_spec} {LIGAND_TRANSPARENCY_PCT} target a")

    # binder
    binder_chains1 = find_binder_chains(struct1_path, mhc_chain1, lig_chain1)
    binder_chains2 = find_binder_chains(struct2_path, mhc_chain2, lig_chain2)
    binder_specs = [f"#{n}/{c}" for n, chains in ((1, binder_chains1), (2, binder_chains2)) for c in chains]
    if binder_specs:
        binder_spec = " ".join(binder_specs)
        if not SHOW_BINDER:
            run(session, f"hide {binder_spec} cartoons")
        run(session, f"alias binderon show {binder_spec} cartoons")
        run(session, f"alias binderoff hide {binder_spec} cartoons")

    # highlighted residues, one color per (comp, frame)
    protein_names_seen = set()
    for group in groups.values():
        protein_names_seen.update(group.keys())
    name1 = next((n for n in protein_names_seen if n.lower().startswith(STRUCT1_ID)), None)
    name2 = next((n for n in protein_names_seen if n.lower().startswith(STRUCT2_ID)), None)
    name_to_model = {}
    if name1:
        name_to_model[name1] = (1, mhc_chain1)
    if name2:
        name_to_model[name2] = (2, mhc_chain2)

    # all highlighted residues stay visible (stick, color by comp/frame),
    # but with NO LABEL at all by default -- only the ones with a real contact
    # with the TCR (contacts loop below) get a label, at LABEL_HEIGHT.
    # (user request, 2026-09-08: before it was just a smaller font, now it is
    # to remove the label of the ones that do not interact entirely.)
    no_contact_label_specs = []
    for i, (comp_frame, group) in enumerate(sorted(groups.items())):
        color = FRAME_COLOR_PALETTE[i % len(FRAME_COLOR_PALETTE)]
        for protein_name, resnums in group.items():
            if protein_name not in name_to_model:
                continue
            model_num, chain = name_to_model[protein_name]
            spec = resnums_to_spec(model_num, chain, resnums)
            if spec is None:
                continue
            no_contact_label_specs.append(spec)
            run(session, f"transparency {spec} {CARTOON_TRANSPARENCY_HIGHLIGHT_PCT} cartoons")
            run(session, f"select {spec}")
            run(session, "show sel atoms")
            run(session, "style sel stick")
            run(session, "transparency sel 0 atoms")
            run(session, f"color sel {color}")
            run(session, "color sel byhetero")
    run(session, "select clear")

    # dashed lines only between those with a real contact (<= CUTOFF_A) --
    # highlighted residue WITH contact has its label enlarged to LABEL_HEIGHT
    # (starts small, LABEL_HEIGHT_NO_CONTACT, in the previous loop); the TCR
    # residue in contact also gets LABEL_HEIGHT (never had a small label).
    contacts_drawn = []
    contact_label_specs = []
    for struct_id, model_num, mhc_chain, binder_chains, pdb_path, protein_name in (
        (STRUCT1_ID, 1, mhc_chain1, binder_chains1, struct1_path, name1),
        (STRUCT2_ID, 2, mhc_chain2, binder_chains2, struct2_path, name2),
    ):
        if not binder_chains or protein_name is None:
            continue
        atoms = parse_atoms(pdb_path)
        all_resnums = sorted({r for group in groups.values() for r in group.get(protein_name, set())})
        for resnum in all_resnums:
            pair = closest_atom_pair(atoms, mhc_chain, resnum, binder_chains, CUTOFF_A)
            if pair is None:
                continue
            ra, ta, d = pair
            spec1 = f"#{model_num}/{ra['chain']}:{ra['resnum']}@{ra['atom']}"
            spec2 = f"#{model_num}/{ta['chain']}:{ta['resnum']}@{ta['atom']}"
            mhc_res_spec = f"#{model_num}/{ra['chain']}:{ra['resnum']}"
            tcr_res_spec = f"#{model_num}/{ta['chain']}:{ta['resnum']}"
            # the atom on the binder/TCR side was never shown (only its
            # cartoon stays visible) -- without both atoms displayed ChimeraX
            # does not draw the distance line. Shows the whole TCR
            # residue as stick (not just the contact atom), colored by
            # heteroatom, same as the highlighted MHC residues.
            run(session, f"show {spec1} atoms")
            run(session, f"show {tcr_res_spec} atoms")
            run(session, f"style {tcr_res_spec} stick")
            run(session, f"color {tcr_res_spec} byhetero")
            run(session, f"label {tcr_res_spec} residues height {LABEL_HEIGHT}")
            run(session, f"label {mhc_res_spec} residues height {LABEL_HEIGHT}")
            contact_label_specs.append(tcr_res_spec)
            contact_label_specs.append(mhc_res_spec)
            run(session, f"distance {spec1} {spec2}")
            contacts_drawn.append((struct_id, ra, ta, d, spec1, spec2))

    if contacts_drawn:
        run(
            session,
            f"distance style radius {CONTACT_LINE_RADIUS} color {CONTACT_LINE_COLOR} "
            f"dashes {CONTACT_LINE_DASHES}",
        )
        # "contactsoff" removes the lines; "contactson" redraws all of them again
        # (~distance erases ALL existing distances, so it is not possible to
        # simply "re-show" them -- recreating is the way).
        distance_cmds = "; ".join(f"distance {s1} {s2}" for _, _, _, _, s1, s2 in contacts_drawn)
        run(session, "alias contactsoff ~distance")
        run(session, f"alias contactson {distance_cmds}")
        print(f"Contacts drawn (<= {CUTOFF_A} A):")
        for struct_id, ra, ta, d, _, _ in contacts_drawn:
            print(
                f"  {struct_id}: {ra['resname']}{ra['resnum']}@{ra['atom']} ({ra['chain']}) -- "
                f"{ta['resname']}{ta['resnum']}@{ta['atom']} ({ta['chain']}) = {d:.2f} A"
            )
        print("Type 'contactsoff' / 'contactson' to hide/re-show the contact lines.")
    else:
        print(f"No contact <= {CUTOFF_A} A found -- nothing drawn.")

    # "labelson"/"labelsoff" alias -- turns on/off the labels ONLY of the
    # residues that have a real contact with the TCR (highlighted + TCR
    # residue). The highlighted ones with no contact stay with no label the
    # whole time (user request, 2026-09-08) -- they remain visible as colored
    # stick, just with no text.
    if contact_label_specs:
        label_spec = " ".join(contact_label_specs)
        run(session, f"alias labelson label {label_spec} residues height {LABEL_HEIGHT}")
        run(session, f"alias labelsoff ~label {label_spec}")
        print("Type 'labelson' / 'labelsoff' to turn on/off the labels of the residues in contact with the TCR.")

    os.makedirs(RENDER_DIR, exist_ok=True)
    run(
        session,
        f"alias savehi save {RENDER_DIR}/$1.png "
        f"width {SAVE_WIDTH} height {SAVE_HEIGHT} supersample {SAVE_SUPERSAMPLE}",
    )
    print(f"Ready -- type 'savehi <name>' to save to {RENDER_DIR}/<name>.png")

    run(session, "alias getview view matrix")

    # =========================== ORIENTATION ==============================
    saved_matrix = SAVED_VIEWS.get(ACTIVE_VIEW)
    if saved_matrix:
        run(session, f"view matrix camera {saved_matrix}")
    else:
        run(session, "view orient")
    # ======================================================================


main()
