"""
ChimeraX script: visualiza um par apo (sem ligante) x bound (com ligante,
mesmo gene) da analise em apo_bound_cavity_comparison.py.

Mostra, no mesmo referencial (matriz do TMalign salva em matrices/):
  - cartoon da MHC apo (#1) e bound (#2), cores diferentes
  - a cavidade apo como pontos (#3, cavity_groove.pdb, ja no referencial de #1)
  - o ligante real do bound (sticks/esferas, cor destacada)
  - residuos coloridos por categoria (apo_only / bound_only / shared), nos
    dois modelos ao mesmo tempo, usando a numeracao correta de cada um
    (residue_apo_numbering em #1, residue_bound_native_numbering em #2)

Como rodar (dentro do ChimeraX):
    open chimerax_apo_bound_view.py
Depois de ajustar a camera na mao: digite 'getview', copie a linha
'view matrix camera ...' pra uma entrada nova em SAVED_VIEWS, aponte
ACTIVE_VIEW pra ela. 'savehi <nome>' salva um PNG em alta resolucao.
"""

import csv
import os
from chimerax.core.commands import run

# ============================== CONFIG ==================================

APO_ID = "1t80"
BOUND_ID = "1t7v"

BASE = "/home/rocio.maidana/Documents/pMHCfold/version6/analysis"
FILTER_BASE = "/home/rocio.maidana/Documents/pMHCfold/version6/pdb_data/filter"

MHC_ONLY_DIR = f"{FILTER_BASE}/step9/pdb/1_mhc_only"
MHC_ALL_DIR = f"{FILTER_BASE}/step9/pdb/3_mhc_all"
LIGANDS_CSV = f"{FILTER_BASE}/step9/pdb/modified_pdbs/step9_ligands.csv"

NO_LIG_DIR = f"{BASE}/no_binder_no_ligand"
MATRIX_FILE = f"{NO_LIG_DIR}/matrices/{APO_ID}_vs_{BOUND_ID}_matrix.txt"
DETAIL_CSV = f"{NO_LIG_DIR}/apo_bound_cavity_comparison_residue_detail.csv"

APO_KVFINDER_DIR = f"{BASE}/pykvfinder/kvfinder_results"
APO_CAVITY_PDB = f"{APO_KVFINDER_DIR}/{APO_ID}_mhc_groove/cavity_groove.pdb"

MHC_CHAIN = "A"

APO_COLOR = "#2878C8"      # azul (paleta HLA Class Ia do projeto)
BOUND_COLOR = "#AAD0F0"    # azul claro -- so pra distinguir do apo
CAVITY_COLOR = "#30C0C0"   # ciano, pontos da cavidade apo
LIGAND_COLOR = "#F0A000"   # laranja, ligante real do bound

# categorias da diferenca simetrica (residue_detail.csv)
CATEGORY_COLOR = {
    "apo_only": "#D02020",   # vermelho -- so reveste a cavidade vazia
    "bound_only": "#2020D0", # azul escuro -- so contata o ligante no bound
    "shared": "#20A020",     # verde -- reveste em ambos (bolso estavel)
}

CARTOON_TRANSPARENCY_BG_PCT = 70
CARTOON_WIDTH = 2.5
CARTOON_THICKNESS = 1

RENDER_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "renders")
SAVE_WIDTH = 4000
SAVE_HEIGHT = 3200
SAVE_SUPERSAMPLE = 4

# orientacoes salvas via 'getview' -- vazio ainda, cai no orient automatico
SAVED_VIEWS = {}
ACTIVE_VIEW = None

# ============================ FIM CONFIG =================================


def find_ligand_chains(pdb_path, mhc_chain, max_residues=30):
    residues_by_chain = {}
    with open(pdb_path) as f:
        for line in f:
            if line.startswith("ATOM") or line.startswith("HETATM"):
                chain = line[21]
                if chain and chain != mhc_chain:
                    resnum = line[22:26]
                    residues_by_chain.setdefault(chain, set()).add(resnum)
    return [c for c, resnums in residues_by_chain.items() if len(resnums) <= max_residues]


def load_ligand_chains_from_csv(pdb_id, csv_path):
    chains = []
    with open(csv_path, newline="") as f:
        for row in csv.DictReader(f):
            if row["pdb"].lower() == pdb_id.lower() and row["classification"].strip().lower() == "ligand":
                chains.append(row["chain_id"])
    return chains


def load_matrix(matrix_path):
    """Le o matrix.txt do TMalign (t[m], u[m][0..2]) e retorna os 12 numeros
    (r,r,r,t por linha) no formato esperado por 'view matrix models #N,<12
    numeros>' do ChimeraX -- SEM espaco entre o #N e os numeros (token unico,
    separado so por virgula)."""
    t = [0.0, 0.0, 0.0]
    u = [[0.0] * 3 for _ in range(3)]
    with open(matrix_path) as f:
        for line in f:
            parts = line.split()
            if len(parts) == 5 and parts[0] in ("0", "1", "2"):
                m = int(parts[0])
                t[m] = float(parts[1])
                u[m] = [float(parts[2]), float(parts[3]), float(parts[4])]
    rows = []
    for m in range(3):
        rows.append(f"{u[m][0]},{u[m][1]},{u[m][2]},{t[m]}")
    return ",".join(rows)


def load_residue_categories(detail_csv, apo_id, bound_id):
    """Retorna {categoria: {"apo": set(resnum_apo), "bound": set(resnum_bound_native)}}"""
    out = {cat: {"apo": set(), "bound": set()} for cat in CATEGORY_COLOR}
    with open(detail_csv, newline="") as f:
        for row in csv.DictReader(f):
            if row["apo_id"].lower() != apo_id.lower() or row["bound_id"].lower() != bound_id.lower():
                continue
            cat = row["side"]
            if cat not in out:
                continue
            out[cat]["apo"].add(int(row["residue_apo_numbering"]))
            if row["residue_bound_native_numbering"]:
                out[cat]["bound"].add(int(row["residue_bound_native_numbering"]))
    return out


def resnums_to_spec(model_num, chain, resnums):
    if not resnums:
        return None
    nums = ",".join(str(n) for n in sorted(resnums))
    return f"#{model_num}/{chain}:{nums}"


def main():
    apo_groove_pdb = f"{MHC_ONLY_DIR}/{APO_ID}_mhc_groove.pdb"
    bound_all_pdb = f"{MHC_ALL_DIR}/{BOUND_ID}_mhc_all.pdb"

    run(session, f"open {apo_groove_pdb}")  # noqa: F821 -- #1
    run(session, f"open {bound_all_pdb}")   # noqa: F821 -- #2
    run(session, f"open {APO_CAVITY_PDB}")  # noqa: F821 -- #3, ja no referencial de #1

    run(session, "set bgcolor white")
    run(session, "light soft")
    run(session, "graphics silhouettes false")

    # superpoe #2 (bound) no referencial de #1 (apo) via matriz do TMalign
    # (sintaxe exige tudo num token so: "#modelo,12 numeros", sem espaco)
    matrix_str = load_matrix(MATRIX_FILE)
    run(session, f"view matrix models #2,{matrix_str}")

    # cartoon base
    run(session, "cartoon #1 #2")
    run(session, "cartoon style protein modeHelix default arrows true "
                 f"width {CARTOON_WIDTH} thickness {CARTOON_THICKNESS}")
    run(session, "cartoon suppressBackboneDisplay false")
    run(session, f"color #1 {APO_COLOR}")
    run(session, f"color #2 {BOUND_COLOR}")
    run(session, f"transparency #1 #2 {CARTOON_TRANSPARENCY_BG_PCT} cartoons")
    run(session, "hide #1 #2 atoms")

    # ligante real do bound
    ligand_chains = load_ligand_chains_from_csv(BOUND_ID, LIGANDS_CSV)
    if not ligand_chains:
        ligand_chains = find_ligand_chains(bound_all_pdb, MHC_CHAIN)
    for chain in ligand_chains:
        spec = f"#2/{chain}"
        run(session, f"show {spec} atoms")
        run(session, f"style {spec} stick")
        run(session, f"color {spec} {LIGAND_COLOR}")
        run(session, f"transparency {spec} 0 atoms")
    print(f"Ligante do bound ({BOUND_ID}): cadeia(s) {ligand_chains}")

    # cavidade apo -- pontos, translucida
    run(session, "hide #3 cartoons")
    run(session, "show #3 atoms")
    run(session, "style #3 sphere")
    run(session, "size #3 atomRadius 0.3")
    run(session, f"color #3 {CAVITY_COLOR}")
    run(session, "transparency #3 60 atoms")

    # residuos por categoria (apo_only / bound_only / shared), nos dois
    # modelos ao mesmo tempo, cada um com sua propria numeracao
    categories = load_residue_categories(DETAIL_CSV, APO_ID, BOUND_ID)
    for cat, color in CATEGORY_COLOR.items():
        spec1 = resnums_to_spec(1, MHC_CHAIN, categories[cat]["apo"])
        spec2 = resnums_to_spec(2, MHC_CHAIN, categories[cat]["bound"])
        specs = [s for s in (spec1, spec2) if s is not None]
        if not specs:
            continue
        spec = " ".join(specs)
        run(session, f"transparency {spec} 0 cartoons")
        run(session, f"select {spec}")
        run(session, "show sel atoms")
        run(session, "style sel stick")
        run(session, "transparency sel 0 atoms")
        run(session, f"color sel {color}")
        n_apo = len(categories[cat]["apo"])
        n_bound = len(categories[cat]["bound"])
        print(f"{cat} ({color}): {n_apo} residuos no apo, {n_bound} no bound")
    run(session, "select clear")

    # aliases -- mesmo padrao do resto do projeto
    os.makedirs(RENDER_DIR, exist_ok=True)
    run(session, f"alias savehi save {RENDER_DIR}/$1.png "
                 f"width {SAVE_WIDTH} height {SAVE_HEIGHT} supersample {SAVE_SUPERSAMPLE}")
    run(session, "alias getview view matrix")
    print(f"Pronto -- 'savehi <nome>' salva em {RENDER_DIR}/<nome>.png; "
          "'getview' imprime a matriz da camera atual no Log.")

    saved_matrix = SAVED_VIEWS.get(ACTIVE_VIEW)
    if saved_matrix:
        run(session, f"view matrix camera {saved_matrix}")
    else:
        run(session, "view orient")


main()
