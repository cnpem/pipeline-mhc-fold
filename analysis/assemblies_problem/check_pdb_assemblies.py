#!/usr/bin/env python3
"""
check_pdb_assemblies.py

Contexto
--------
Dado um CSV de hits do Foldseek (colunas: pdb, chain, tstart, tend, status),
onde a coluna `pdb` vem no formato "<pdbid>-assembly1" (ex.: "8rlv-assembly1"),
este script:

  1. Extrai os PDB IDs únicos do CSV.
  2. Para cada PDB ID, consulta GET /core/entry/{pdb_id} e pega
     rcsb_entry_info.assembly_count -> lista de IDs de assembly (1..N).
     NÃO filtra mais por "author_defined_assembly": o campo mmCIF que
     conteria esse rótulo (_pdbx_struct_assembly.details/method_details) só
     está populado em ~60% dos entries do PDB (é texto livre, não é
     confiável), e filtrar por ele gerava falsos negativos — entries com
     assembly biológica perfeitamente normal sendo sinalizados só porque
     aquele metadado específico estava vazio.
  3. Baixa o mmCIF completo (.cif.gz) de CADA assembly do entry (não só a 1).
  4. Para cada assembly baixado, extrai via gemmi:
       - conjunto de cadeias (categoria _struct_asym)
       - conjunto de entidades poliméricas e suas descrições (categoria _entity,
         filtrando type == "polymer", o que já exclui água/íons/crioprotetores)
  5. Compara a composição do assembly1 com a UNIÃO da composição de todas as
     assemblies do mesmo entry.
  6. Sinaliza (needs_manual_check = True) qualquer PDB ID em que:
       a) o assembly1 não existe/não pôde ser baixada, OU
       b) alguma entidade polimérica (por descrição) aparece em outra assembly
          e está ausente no assembly1 — esse é o sinal real de "peça faltando"
          (ex.: TCR que só aparece na assembly2).
     Diferença apenas no NÚMERO de cadeias (ex.: assembly1 = 1 cópia do
     complexo, outra assembly = 2 cópias por simetria cristalográfica, mesma
     composição de entidades) NÃO dispara mais o flag — é estequiometria
     diferente, não conteúdo faltando, e gerava ~190 falsos positivos.
  7. Escreve um CSV de relatório com o resultado.

Isso resolve exatamente o problema relatado: em complexos como pMHC-TCR, é comum
o entry ter uma assembly com MHC+peptídeo e outra assembly (não a 1) com o TCR.
Pegar sempre "assembly1" cegamente perde essas cadeias.

IMPORTANTE
----------
Este script faz requisições de rede para files.rcsb.org e data.rcsb.org.
Rode-o em um ambiente com acesso a esses domínios (ex.: seu cluster Sdumont/
Marvin ou sua workstation) — não funciona em sandboxes com allowlist de rede
restrita.

CACHE / RE-EXECUÇÃO
--------------------
Tudo que é baixado (mmCIF de cada assembly E o JSON de metadados de cada
assembly) fica salvo em --outdir. Se você rodar o script de novo (ex.: depois
de adicionar mais PDB IDs ao CSV, ou depois de uma queda de rede no meio do
processamento), nada que já está em disco é baixado de novo — os arquivos
existentes são reaproveitados diretamente. Se quiser forçar um re-download
de tudo, apague o --outdir (ou o(s) arquivo(s) específico(s)) antes de rodar.

Dependências:
    pip install gemmi requests --break-system-packages

Uso:
    python check_pdb_assemblies.py \
        --input hits_foldseek.csv \
        --outdir assemblies_cif \
        --report assembly_check_report.csv

    # Para gerar um relatório só com as entradas que precisam de checagem manual:
    python check_pdb_assemblies.py --input hits_foldseek.csv --flagged-only
"""

from __future__ import annotations

import argparse
import csv
import logging
import re
import time
from collections import defaultdict
from pathlib import Path
from typing import Optional

import requests

try:
    import gemmi
except ImportError as exc:  # pragma: no cover
    raise SystemExit(
        "gemmi não encontrado. Instale com: pip install gemmi --break-system-packages"
    ) from exc


RCSB_FILES_BASE = "https://files.rcsb.org/download"
RCSB_ENTRY_API_BASE = "https://data.rcsb.org/rest/v1/core/entry"
USER_AGENT = "pmhc-assembly-checker/1.0 (uso academico; LNBio/CNPEM)"
REQUEST_TIMEOUT = 30
SLEEP_BETWEEN_REQUESTS = 0.35  # ~3 req/s, dentro do limite educado da RCSB
MAX_RETRIES = 3

logging.basicConfig(level=logging.INFO, format="%(asctime)s [%(levelname)s] %(message)s")
log = logging.getLogger("check_pdb_assemblies")


# --------------------------------------------------------------------------- #
# Utilitários de rede
# --------------------------------------------------------------------------- #

def _request_with_retry(session: requests.Session, method: str, url: str, **kwargs) -> Optional[requests.Response]:
    for attempt in range(1, MAX_RETRIES + 1):
        try:
            resp = session.request(method, url, timeout=REQUEST_TIMEOUT, **kwargs)
            time.sleep(SLEEP_BETWEEN_REQUESTS)
            if resp.status_code == 404:
                return resp  # deixa quem chamou decidir o que fazer com 404
            resp.raise_for_status()
            return resp
        except requests.RequestException as exc:
            log.warning("Tentativa %d/%d falhou para %s: %s", attempt, MAX_RETRIES, url, exc)
            time.sleep(1.0 * attempt)
    return None


def download_file(url: str, dest: Path, session: requests.Session) -> bool:
    """Baixa um arquivo binário se ainda não existir localmente. Retorna True se disponível em disco."""
    if dest.exists() and dest.stat().st_size > 0:
        return True
    resp = _request_with_retry(session, "GET", url)
    if resp is None or resp.status_code == 404:
        return False
    dest.write_bytes(resp.content)
    return True


def fetch_json_cached(url: str, cache_path: Path, session: requests.Session) -> Optional[dict]:
    """
    Busca um JSON da Data API, cacheando em disco em cache_path.
    Se cache_path já existir, lê de lá em vez de bater na rede de novo
    (isso vale tanto para reruns do script quanto para pdb_ids repetidos).
    Um cache_path contendo apenas '{"__not_found__": true}' representa um
    404 anterior (entry/assembly inexistente) — também não bate na rede de novo.
    """
    if cache_path.exists():
        try:
            import json
            data = json.loads(cache_path.read_text(encoding="utf-8"))
            if data.get("__not_found__"):
                return None
            return data
        except (ValueError, OSError):
            pass  # cache corrompido, cai para buscar de novo

    resp = _request_with_retry(session, "GET", url)
    import json
    if resp is None:
        return None
    if resp.status_code == 404:
        cache_path.write_text(json.dumps({"__not_found__": True}), encoding="utf-8")
        return None
    try:
        data = resp.json()
    except ValueError:
        return None
    cache_path.write_text(json.dumps(data), encoding="utf-8")
    return data


def fetch_entry_metadata(pdb_id: str, outdir: Path, session: requests.Session) -> Optional[dict]:
    """
    GET /core/entry/{pdb_id} — usado só para pegar rcsb_entry_info.assembly_count
    (quantas assemblies o entry tem). NÃO contém pdbx_struct_assembly: essa
    categoria só existe no nível "assembly" da API (ver fetch_assembly_metadata).
    """
    url = f"{RCSB_ENTRY_API_BASE}/{pdb_id.upper()}"
    cache_path = outdir / f"{pdb_id}_entry_meta.json"
    return fetch_json_cached(url, cache_path, session)


def get_all_assembly_ids(pdb_id: str, outdir: Path, session: requests.Session) -> list:
    """
    Retorna a lista de IDs de assembly do entry (ex.: ['1', '2', '3']), baseada
    em rcsb_entry_info.assembly_count.

    Não filtra por "author_defined_assembly" (ver docstring do módulo para o
    porquê). Assemblies extras geradas por software (ex. PISA) costumam ser
    cópias por simetria cristalográfica do MESMO conjunto de entidades, então
    normalmente não introduzem falsos positivos na comparação de composição
    feita em analyze_pdb — o que importa é comparar QUAIS entidades existem,
    não de onde veio o rótulo da assembly.
    """
    entry_json = fetch_entry_metadata(pdb_id, outdir, session)
    if entry_json is None:
        return []

    entry_info = entry_json.get("rcsb_entry_info") or {}
    assembly_count = entry_info.get("assembly_count")
    if not assembly_count or int(assembly_count) < 1:
        return []

    return [str(n) for n in range(1, int(assembly_count) + 1)]


def fetch_assembly_cif(pdb_id: str, assembly_id: str, outdir: Path, session: requests.Session) -> Optional[Path]:
    dest = outdir / f"{pdb_id}-assembly{assembly_id}.cif.gz"
    url = f"{RCSB_FILES_BASE}/{pdb_id}-assembly{assembly_id}.cif.gz"
    ok = download_file(url, dest, session)
    return dest if ok else None


# --------------------------------------------------------------------------- #
# Parsing de mmCIF (gemmi)
# --------------------------------------------------------------------------- #

def read_cif_block(path: Path) -> gemmi.cif.Block:
    doc = gemmi.cif.read(str(path))  # gemmi lida com .cif e .cif.gz transparentemente
    return doc.sole_block()


def get_entity_info(block: gemmi.cif.Block) -> dict:
    """Retorna {entity_id: {'description': str, 'type': str}} a partir da categoria _entity."""
    out = {}
    tbl = block.find("_entity.", ["id", "pdbx_description", "type"])
    if tbl is None:
        return out
    for row in tbl:
        eid = row[0]
        desc = (row[1] or "").strip().strip("'\"")
        etype = (row[2] or "").strip()
        out[eid] = {"description": desc or f"entidade_{eid}_sem_descricao", "type": etype}
    return out


def get_assembly_composition(assembly_path: Path) -> dict:
    """
    Extrai a composição estrutural de um assembly já baixado:
      - chains: cadeias (_struct_asym.id) presentes no assembly
      - polymer_descriptions: descrições das entidades poliméricas presentes
        (filtra _entity.type == 'polymer', excluindo água/íons/ligantes)
    """
    block = read_cif_block(assembly_path)
    entity_info = get_entity_info(block)

    chains = set()
    entity_ids_present = set()
    tbl = block.find("_struct_asym.", ["id", "entity_id"])
    if tbl is not None:
        for row in tbl:
            chains.add(row[0])
            entity_ids_present.add(row[1])

    polymer_descriptions = set()
    for eid in entity_ids_present:
        info = entity_info.get(eid)
        if info and info["type"] == "polymer":
            polymer_descriptions.add(info["description"])

    return {"chains": chains, "polymer_descriptions": polymer_descriptions}


# --------------------------------------------------------------------------- #
# Lógica principal por PDB ID
# --------------------------------------------------------------------------- #

def extract_pdb_id(pdb_field: str) -> str:
    """Extrai o PDB ID de campos tipo '8rlv-assembly1' -> '8rlv'."""
    m = re.match(r"^([0-9a-zA-Z]{4})", pdb_field.strip())
    if not m:
        raise ValueError(f"Não consegui extrair PDB ID de: {pdb_field!r}")
    return m.group(1).lower()


EMPTY_RESULT = {
    "pdb_id": "",
    "status": "",
    "needs_manual_check": False,
    "reason": "",
    "n_assemblies_checked": "",
    "assembly_ids_checked": "",
    "assembly1_present": "",
    "assembly1_n_chains": "",
    "max_n_chains_any_assembly": "",
    "assembly1_entities": "",
    "union_entities_all_assemblies": "",
    "missing_in_assembly1": "",
}


def analyze_pdb(pdb_id: str, workdir: Path, session: requests.Session) -> dict:
    result = dict(EMPTY_RESULT)
    result["pdb_id"] = pdb_id

    entry_json = fetch_entry_metadata(pdb_id, workdir, session)
    if entry_json is None:
        result.update(
            status="erro_metadata_api",
            needs_manual_check=True,
            reason="Não foi possível consultar a RCSB Data API (/core/entry) para este entry.",
        )
        return result

    assembly_ids = get_all_assembly_ids(pdb_id, workdir, session)
    if not assembly_ids:
        result.update(
            status="sem_assembly_no_entry",
            needs_manual_check=True,
            reason=(
                "rcsb_entry_info.assembly_count veio vazio/zero para este entry. "
                "Verifique manualmente — pode ser um formato de entry atípico "
                "(ex.: modelo teórico, PDB-IHM, entry muito antigo/obsoleto)."
            ),
        )
        return result

    result["n_assemblies_checked"] = len(assembly_ids)
    result["assembly_ids_checked"] = ";".join(assembly_ids)

    compositions = {}
    for asm_id in assembly_ids:
        asm_path = fetch_assembly_cif(pdb_id, asm_id, workdir, session)
        if asm_path is None:
            log.warning("Assembly %s do PDB %s não pôde ser baixada.", asm_id, pdb_id)
            continue
        try:
            compositions[asm_id] = get_assembly_composition(asm_path)
        except Exception as exc:  # parsing de mmCIF pode falhar por formatos exóticos
            log.warning("Erro parseando assembly %s de %s: %s", asm_id, pdb_id, exc)

    if not compositions:
        result.update(
            status="erro_download_ou_parse_todas_assemblies",
            needs_manual_check=True,
            reason="Nenhuma assembly pôde ser baixada/parseada com sucesso.",
        )
        return result

    union_entities = set()
    max_n_chains = 0
    for comp in compositions.values():
        union_entities |= comp["polymer_descriptions"]
        max_n_chains = max(max_n_chains, len(comp["chains"]))

    result["union_entities_all_assemblies"] = "; ".join(sorted(union_entities))
    result["max_n_chains_any_assembly"] = max_n_chains

    if "1" not in compositions:
        result.update(
            status="assembly1_ausente",
            assembly1_present=False,
            needs_manual_check=True,
            reason=(
                f"Assembly '1' não pôde ser baixada/parseada com sucesso para este entry "
                f"(assemblies disponíveis: {sorted(compositions.keys())})."
            ),
        )
        return result

    comp1 = compositions["1"]
    result["assembly1_present"] = True
    result["assembly1_n_chains"] = len(comp1["chains"])
    result["assembly1_entities"] = "; ".join(sorted(comp1["polymer_descriptions"]))

    missing = union_entities - comp1["polymer_descriptions"]

    if missing:
        # Sinal real de "peça faltando": tipo de entidade que só aparece em
        # outra assembly (ex.: TCR ausente na assembly1).
        result.update(
            status="assembly1_incompleta",
            needs_manual_check=True,
            missing_in_assembly1="; ".join(sorted(missing)),
            reason=(
                "Entidade(s) polimérica(s) presente(s) em outra assembly e ausente(s) "
                f"na assembly1: {sorted(missing)}"
            ),
        )
    else:
        result.update(status="ok", needs_manual_check=False, reason="")
        if len(comp1["chains"]) < max_n_chains:
            # Mesma composição de entidades, só número de cópias diferente
            # (ex.: simetria cristalográfica). NÃO é sinalizado para checagem
            # manual, mas fica registrado para quem quiser auditar depois.
            result["reason"] = (
                f"[info, não sinalizado] assembly1 tem {len(comp1['chains'])} cadeia(s) vs. "
                f"{max_n_chains} em outra assembly do mesmo entry, mas com composição de "
                "entidades idêntica — aparenta ser só diferença de estequiometria/cópias."
            )

    return result


# --------------------------------------------------------------------------- #
# Main
# --------------------------------------------------------------------------- #

def main() -> None:
    parser = argparse.ArgumentParser(
        description="Verifica se assembly1 de cada PDB ID contém toda a composição "
        "de entidades poliméricas presente nas demais assemblies do mesmo entry."
    )
    parser.add_argument("--input", required=True, help="CSV de hits do Foldseek (colunas: pdb,chain,tstart,tend,status)")
    parser.add_argument(
        "--outdir",
        default="assemblies_cif",
        help="Diretório para salvar os mmCIF baixados e o cache de metadados JSON (default: assemblies_cif). "
        "Arquivos já presentes aqui são reaproveitados, não são baixados de novo.",
    )
    parser.add_argument("--report", default="assembly_check_report.csv", help="CSV de saída com o resultado da checagem")
    parser.add_argument(
        "--flagged-only",
        action="store_true",
        help="Se setado, o --report só terá as linhas com needs_manual_check=True",
    )
    args = parser.parse_args()

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    rows_by_pdb: dict[str, list[dict]] = defaultdict(list)
    with open(args.input, newline="", encoding="utf-8") as f:
        reader = csv.DictReader(f)
        for row in reader:
            pdb_id = extract_pdb_id(row["pdb"])
            rows_by_pdb[pdb_id].append(row)

    pdb_ids = sorted(rows_by_pdb.keys())
    log.info("Total de PDB IDs únicos no CSV: %d", len(pdb_ids))

    session = requests.Session()
    session.headers.update({"User-Agent": USER_AGENT})

    results = []
    for i, pdb_id in enumerate(pdb_ids, 1):
        log.info("[%d/%d] Processando %s", i, len(pdb_ids), pdb_id)
        try:
            res = analyze_pdb(pdb_id, outdir, session)
        except Exception as exc:
            log.exception("Erro inesperado processando %s", pdb_id)
            res = dict(EMPTY_RESULT)
            res.update(pdb_id=pdb_id, status="erro_inesperado", needs_manual_check=True, reason=str(exc))

        orig_chains = sorted({r.get("chain", "") for r in rows_by_pdb[pdb_id]})
        orig_status = sorted({r.get("status", "") for r in rows_by_pdb[pdb_id]})
        res["foldseek_chains_hit"] = ";".join(orig_chains)
        res["foldseek_status"] = ";".join(orig_status)
        results.append(res)

    results_out = [r for r in results if r.get("needs_manual_check")] if args.flagged_only else results

    fieldnames = [
        "pdb_id", "needs_manual_check", "status", "reason",
        "n_assemblies_checked", "assembly_ids_checked",
        "assembly1_present", "assembly1_n_chains", "max_n_chains_any_assembly",
        "missing_in_assembly1", "assembly1_entities", "union_entities_all_assemblies",
        "foldseek_chains_hit", "foldseek_status",
    ]
    with open(args.report, "w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        for r in results_out:
            writer.writerow({k: r.get(k, "") for k in fieldnames})

    n_flagged = sum(1 for r in results if r.get("needs_manual_check"))
    log.info(
        "Concluído. %d/%d PDB IDs sinalizados para checagem manual. Relatório: %s",
        n_flagged, len(pdb_ids), args.report,
    )


if __name__ == "__main__":
    main()
