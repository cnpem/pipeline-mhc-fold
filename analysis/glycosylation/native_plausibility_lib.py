"""
Bibioteca comum pra checagem de plausibilidade biologica dos sites de
glicosilacao confirmados (Metodo 1: sistema de expressao via RCSB GraphQL;
Metodo 2: status de sequencia via SIFTS + UniProt + alinhamento proprio).

Por que alinhamento proprio, nao offset direto de numeracao SIFTS:
a cadeia MHC (chain A no pipeline) e RENUMERADA DO ZERO em step5
(`step5/step5_config_structures.py::renumber_mhc_chain`) -- a numeracao
que usamos em todo o resto do projeto (attach_resseq, helix ranges, etc)
NAO e a numeracao original do autor/RCSB. `step5/pdb/chain_map.csv` da
old_chain (letra original, a mesma usada por SIFTS/RCSB GraphQL) ->
new_chain (letra usada no pipeline a partir daqui), mas so pra LETRA da
cadeia -- a numeracao dos residuos de chain A ainda precisa ser resolvida
por alinhamento de sequencia (as outras cadeias, nao-MHC, mantem a
numeracao original do autor, sem renumeracao).

Por isso: em vez de tentar inverter a renumeracao algebricamente (frágil
com gaps/residuos nao modelados), extrai-se a sequencia da cadeia
diretamente do PDB do pipeline (step5, mesma fonte do scan de
glicosilacao) na numeracao PROPRIA do pipeline, alinha contra a sequencia
canonica do UniProt (Biopython PairwiseAligner, BLOSUM62), e usa esse
alinhamento pra mapear qualquer posicao UniProt <-> new_resseq do
pipeline. Isso fica correto para QUALQUER cadeia (MHC renumerada ou nao),
sem depender de decifrar os detalhes internos de renumeracao do step5/step3.
"""

import csv
import json
import time
from pathlib import Path

import requests
from Bio.Align import PairwiseAligner, substitution_matrices

ANALYSIS_DIR = Path("/home/rocio.maidana/Documents/pMHCfold/version6/analysis/glycosylation")
STEP5_DIR = Path("/home/rocio.maidana/Documents/pMHCfold/version6/pdb_data/filter/step5/pdb/1_mhc_configured")
CHAIN_MAP_CSV = Path("/home/rocio.maidana/Documents/pMHCfold/version6/pdb_data/filter/step5/pdb/chain_map.csv")

CACHE_DIR = ANALYSIS_DIR / "native_plausibility_cache"
CACHE_DIR.mkdir(exist_ok=True)
SIFTS_CACHE = CACHE_DIR / "sifts_cache.json"
UNIPROT_SEQ_CACHE = CACHE_DIR / "uniprot_seq_cache.json"
GRAPHQL_CACHE = CACHE_DIR / "rcsb_graphql_cache.json"

AA3TO1 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
    "MSE": "M", "SEC": "U", "PYL": "O",
}

# NOVO: substrings, nao match exato -- RCSB as vezes registra o vetor
# baculovirus usado pra infectar a celula de inseto (ex. "Spodoptera
# frugiperda granulovirus" ao inves de "Spodoptera frugiperda"/"Sf9"/"Hi5")
# como pdbx_host_org_scientific_name. Achado via 8C44 (EPCR + PfEMP1,
# ambos baculovirus-Sf9/High-Five, mas RCSB registrou "Spodoptera
# frugiperda granulovirus" -> caia em "other" com match exato).
INSECT_HOST_SUBSTRINGS = ("spodoptera frugiperda", "trichoplusia ni", "drosophila melanogaster")
BACTERIAL_HOSTS = {"escherichia coli"}


def _load_json_cache(path):
    if path.exists():
        return json.loads(path.read_text())
    return {}


def _save_json_cache(path, data):
    path.write_text(json.dumps(data, indent=2))


_sifts_cache = _load_json_cache(SIFTS_CACHE)
_uniprot_cache = _load_json_cache(UNIPROT_SEQ_CACHE)
_graphql_cache = _load_json_cache(GRAPHQL_CACHE)


# ----------------------------------------------------------------------
# chain_map.csv: (pdb_id, new_chain) -> old_chain (letra original/autor,
# a mesma usada por SIFTS e RCSB GraphQL)
# ----------------------------------------------------------------------

def load_chain_map():
    m = {}
    with open(CHAIN_MAP_CSV) as f:
        for row in csv.DictReader(f):
            m[(row["pdb"].upper(), row["new_chain"])] = row["old_chain"]
    return m


CHAIN_MAP = load_chain_map()


def new_to_old_chain(pdb_id, new_chain):
    return CHAIN_MAP.get((pdb_id.upper(), new_chain))


def clean_chain_letter(old_chain):
    """Remove sufixo de desambiguacao "-N" (Biopython, cadeias duplicadas
    dentro da mesma bioassembly, ex. "C-2") -- SIFTS e RCSB GraphQL usam
    so a letra original (sem sufixo), entao precisamos limpar antes de
    consultar essas APIs."""
    if old_chain is None:
        return None
    return old_chain.split("-")[0]


# ----------------------------------------------------------------------
# Extrai sequencia (ordem de new_resseq) de uma cadeia do PDB do pipeline
# (step5, mesma fonte do scan de glicosilacao) -- parse manual por coluna
# fixa (mesmo padrao do scan_glycosylation_pre_cleaning.py, pra lidar com
# CCD de 5 letras sem quebrar).
# ----------------------------------------------------------------------

def extract_chain_sequence(pdb_id, chain_letter):
    fname = None
    for f in STEP5_DIR.glob(f"{pdb_id.lower()}_*.pdb"):
        fname = f
        break
    if fname is None:
        return None  # arquivo nao encontrado

    residues = {}  # resseq -> resname (so ATOM, primeira ocorrencia / altloc 'A' ou ' ')
    with open(fname) as f:
        for line in f:
            rec = line[0:6].strip()
            if rec != "ATOM":
                continue
            altloc = line[16]
            if altloc not in (" ", "A"):
                continue
            resname = line[17:20].strip()
            chain = line[21]
            if chain != chain_letter:
                continue
            try:
                resseq = int(line[22:26])
            except ValueError:
                continue
            if resseq not in residues:
                residues[resseq] = resname

    if not residues:
        return None

    ordered_resseq = sorted(residues.keys())
    seq = "".join(AA3TO1.get(residues[r], "X") for r in ordered_resseq)
    return ordered_resseq, seq


# ----------------------------------------------------------------------
# SIFTS: (pdb_id, old_chain) -> uniprot_id (usa a mesma API do resto do
# projeto -- ver step2-1_record_mhc_annotations.py::get_sifts_mapping)
# ----------------------------------------------------------------------

def get_uniprot_id_for_chain(pdb_id, old_chain):
    old_chain = clean_chain_letter(old_chain)
    key = pdb_id.lower()
    if key not in _sifts_cache:
        url = f"https://www.ebi.ac.uk/pdbe/api/mappings/uniprot/{key}"
        try:
            time.sleep(0.3)
            r = requests.get(url, timeout=30)
            r.raise_for_status()
            data = r.json()
            _sifts_cache[key] = data.get(key, {}).get("UniProt", {})
        except Exception as exc:
            print(f"  [SIFTS_FAILED] {pdb_id}: {exc}")
            _sifts_cache[key] = {}
        _save_json_cache(SIFTS_CACHE, _sifts_cache)

    up = _sifts_cache[key]
    candidates = []
    for uniprot_id, info in up.items():
        for m in info.get("mappings", []):
            if m["chain_id"] == old_chain:
                candidates.append(uniprot_id)
    if not candidates:
        return None
    # se houver mais de um uniprot mapeado pra mesma cadeia (raro), pega o
    # de maior coverage
    if len(set(candidates)) > 1:
        best, best_cov = None, -1
        for uniprot_id in set(candidates):
            cov = max(
                m["coverage"] for m in up[uniprot_id]["mappings"] if m["chain_id"] == old_chain
            )
            if cov > best_cov:
                best, best_cov = uniprot_id, cov
        return best
    return candidates[0]


# ----------------------------------------------------------------------
# UniProt: sequencia canonica (cache)
# ----------------------------------------------------------------------

def get_uniprot_sequence(uniprot_id):
    if uniprot_id in _uniprot_cache:
        return _uniprot_cache[uniprot_id]
    url = f"https://rest.uniprot.org/uniprotkb/{uniprot_id}.json"
    try:
        time.sleep(0.3)
        r = requests.get(url, timeout=30)
        r.raise_for_status()
        data = r.json()
        seq = data.get("sequence", {}).get("value")
    except Exception as exc:
        print(f"  [UNIPROT_FAILED] {uniprot_id}: {exc}")
        seq = None
    _uniprot_cache[uniprot_id] = seq
    _save_json_cache(UNIPROT_SEQ_CACHE, _uniprot_cache)
    return seq


# ----------------------------------------------------------------------
# N-X-S/T sequon scan (X != Pro) -- posicoes 1-indexed na sequencia dada
# ----------------------------------------------------------------------

def find_nxs_t_sequons(seq):
    positions = []
    for i in range(len(seq) - 2):
        if seq[i] == "N" and seq[i + 1] != "P" and seq[i + 2] in ("S", "T"):
            positions.append(i + 1)  # 1-indexed
    return positions


# ----------------------------------------------------------------------
# Alinhamento PDB-chain-seq <-> UniProt-seq (Biopython, BLOSUM62, global)
# retorna dict: unp_pos(1-idx) -> new_resseq (ou None se cair em gap)
# ----------------------------------------------------------------------

_aligner = PairwiseAligner()
_aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
_aligner.open_gap_score = -10
_aligner.extend_gap_score = -0.5
_aligner.mode = "global"


def align_pdb_to_uniprot(ordered_resseq, pdb_seq, unp_seq):
    alignments = _aligner.align(pdb_seq, unp_seq)
    aln = alignments[0]
    pdb_aln, unp_aln = aln[0], aln[1]

    unp_to_resseq = {}
    pdb_idx = 0  # indice (0-based) em pdb_seq / ordered_resseq
    unp_idx = 0  # indice (0-based) em unp_seq
    for pc, uc in zip(pdb_aln, unp_aln):
        if pc != "-" and uc != "-":
            unp_to_resseq[unp_idx + 1] = ordered_resseq[pdb_idx]
        if pc != "-":
            pdb_idx += 1
        if uc != "-":
            unp_idx += 1
    return unp_to_resseq


# ----------------------------------------------------------------------
# RCSB GraphQL: host_org_category por (pdb_id, old_chain)
# ----------------------------------------------------------------------

GRAPHQL_QUERY = """
query($ids: [String!]!) {
  entries(entry_ids: $ids) {
    rcsb_id
    polymer_entities {
      rcsb_polymer_entity_container_identifiers { entity_id auth_asym_ids }
      entity_src_nat { pdbx_organism_scientific }
      entity_src_gen { pdbx_host_org_scientific_name }
    }
  }
}
"""


def fetch_host_org_batch(pdb_ids):
    """Popula _graphql_cache pra todos os pdb_ids ainda nao cacheados."""
    missing = [p for p in pdb_ids if p.upper() not in _graphql_cache]
    if not missing:
        return
    CHUNK = 25
    for i in range(0, len(missing), CHUNK):
        chunk = missing[i:i + CHUNK]
        try:
            r = requests.post(
                "https://data.rcsb.org/graphql",
                json={"query": GRAPHQL_QUERY, "variables": {"ids": chunk}},
                timeout=60,
            )
            r.raise_for_status()
            data = r.json()
        except Exception as exc:
            print(f"  [GRAPHQL_FAILED] chunk starting {chunk[0]}: {exc}")
            for pid in chunk:
                _graphql_cache[pid.upper()] = {}
            continue

        entries = {e["rcsb_id"]: e for e in (data.get("data", {}).get("entries") or []) if e}
        for pid in chunk:
            entry = entries.get(pid.upper())
            per_chain = {}
            if entry:
                for pe in entry["polymer_entities"]:
                    chains = pe["rcsb_polymer_entity_container_identifiers"]["auth_asym_ids"]
                    nat = pe.get("entity_src_nat")
                    gen = pe.get("entity_src_gen")
                    for c in chains:
                        per_chain[c] = {"nat": nat, "gen": gen}
            _graphql_cache[pid.upper()] = per_chain
    _save_json_cache(GRAPHQL_CACHE, _graphql_cache)


def classify_host_org(pdb_id, old_chain):
    old_chain = clean_chain_letter(old_chain)
    entry = _graphql_cache.get(pdb_id.upper(), {})
    info = entry.get(old_chain)
    if info is None:
        return "unknown"
    nat, gen = info.get("nat"), info.get("gen")
    if gen:
        host = (gen[0].get("pdbx_host_org_scientific_name") or "").strip().lower()
        if host == "homo sapiens":
            return "mammalian_human"
        if any(s in host for s in INSECT_HOST_SUBSTRINGS):
            return "insect"
        if host in BACTERIAL_HOSTS:
            return "bacterial"
        if host:
            return "mammalian_other" if _looks_mammalian(host) else "other"
        return "unknown"
    if nat:
        return "native"
    return "unknown"


_MAMMAL_HOSTS = {
    "cricetulus griseus", "mus musculus", "rattus norvegicus",
    "homo sapiens", "chlorocebus aethiops", "mesocricetus auratus",
    "cricetus cricetus",  # NOVO: hamster europeu (achado via 9TJX), faltava
}


def _looks_mammalian(host_lower):
    return host_lower in _MAMMAL_HOSTS
