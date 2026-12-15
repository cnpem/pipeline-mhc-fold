#!/usr/bin/env python3
"""
check_pdb_assemblies.py

Context
-------
Given a CSV of Foldseek hits (columns: pdb, chain, tstart, tend, status),
where the `pdb` column comes in the format "<pdbid>-assembly1" (e.g.:
"8rlv-assembly1"), this script:

  1. Extracts the unique PDB IDs from the CSV.
  2. For each PDB ID, queries GET /core/entry/{pdb_id} and gets
     rcsb_entry_info.assembly_count -> list of assembly IDs (1..N).
     No longer filters by "author_defined_assembly": the mmCIF field that
     would contain that label (_pdbx_struct_assembly.details/method_details)
     is only populated in ~60% of PDB entries (it's free text, not
     reliable), and filtering by it produced false negatives — entries with
     a perfectly normal biological assembly being flagged just because
     that specific metadata was empty.
  3. Downloads the complete mmCIF (.cif.gz) of EACH assembly of the entry
     (not just assembly 1).
  4. For each downloaded assembly, extracts via gemmi:
       - set of chains (_struct_asym category)
       - set of polymeric entities and their descriptions (_entity category,
         filtering type == "polymer", which already excludes
         water/ions/cryoprotectants)
  5. Compares the composition of assembly1 with the UNION of the
     composition of all assemblies of the same entry.
  6. Flags (needs_manual_check = True) any PDB ID where:
       a) assembly1 does not exist/could not be downloaded, OR
       b) some polymeric entity (by description) appears in another
          assembly and is absent from assembly1 — this is the real signal
          of a "missing piece" (e.g.: a TCR that only appears in
          assembly2).
     A difference only in the NUMBER of chains (e.g.: assembly1 = 1 copy of
     the complex, another assembly = 2 copies by crystallographic symmetry,
     same entity composition) no longer triggers the flag — that is
     different stoichiometry, not missing content, and produced ~190 false
     positives.
  7. Writes a report CSV with the result.

This solves exactly the reported problem: in complexes such as pMHC-TCR, it
is common for the entry to have one assembly with MHC+peptide and another
assembly (not assembly 1) with the TCR. Blindly always taking "assembly1"
loses those chains.

IMPORTANT
---------
This script makes network requests to files.rcsb.org and data.rcsb.org.
Run it in an environment with access to those domains (e.g.: your Sdumont/
Marvin cluster or your workstation) — it does not work in sandboxes with a
restricted network allowlist.

CACHE / RE-RUN
---------------
Everything that is downloaded (mmCIF of each assembly AND the metadata JSON
of each assembly) is saved to --outdir. If you run the script again (e.g.:
after adding more PDB IDs to the CSV, or after a network outage mid-run),
nothing that is already on disk is downloaded again — the existing files
are reused directly. If you want to force a re-download of everything,
delete the --outdir (or the specific file(s)) before running.

Dependencies:
    pip install gemmi requests --break-system-packages

Usage:
    python check_pdb_assemblies.py \
        --input hits_foldseek.csv \
        --outdir assemblies_cif \
        --report assembly_check_report.csv

    # To generate a report with only the entries that need manual checking:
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
        "gemmi not found. Install with: pip install gemmi --break-system-packages"
    ) from exc


RCSB_FILES_BASE = "https://files.rcsb.org/download"
RCSB_ENTRY_API_BASE = "https://data.rcsb.org/rest/v1/core/entry"
USER_AGENT = "pmhc-assembly-checker/1.0 (academic use; LNBio/CNPEM)"
REQUEST_TIMEOUT = 30
SLEEP_BETWEEN_REQUESTS = 0.35  # ~3 req/s, within RCSB's polite limit
MAX_RETRIES = 3

logging.basicConfig(level=logging.INFO, format="%(asctime)s [%(levelname)s] %(message)s")
log = logging.getLogger("check_pdb_assemblies")


# --------------------------------------------------------------------------- #
# Network utilities
# --------------------------------------------------------------------------- #

def _request_with_retry(session: requests.Session, method: str, url: str, **kwargs) -> Optional[requests.Response]:
    for attempt in range(1, MAX_RETRIES + 1):
        try:
            resp = session.request(method, url, timeout=REQUEST_TIMEOUT, **kwargs)
            time.sleep(SLEEP_BETWEEN_REQUESTS)
            if resp.status_code == 404:
                return resp  # leave it to the caller to decide what to do with a 404
            resp.raise_for_status()
            return resp
        except requests.RequestException as exc:
            log.warning("Attempt %d/%d failed for %s: %s", attempt, MAX_RETRIES, url, exc)
            time.sleep(1.0 * attempt)
    return None


def download_file(url: str, dest: Path, session: requests.Session) -> bool:
    """Downloads a binary file if it does not already exist locally. Returns True if available on disk."""
    if dest.exists() and dest.stat().st_size > 0:
        return True
    resp = _request_with_retry(session, "GET", url)
    if resp is None or resp.status_code == 404:
        return False
    dest.write_bytes(resp.content)
    return True


def fetch_json_cached(url: str, cache_path: Path, session: requests.Session) -> Optional[dict]:
    """
    Fetches a JSON from the Data API, caching it on disk at cache_path.
    If cache_path already exists, reads from there instead of hitting the
    network again (this applies both to script reruns and to repeated
    pdb_ids). A cache_path containing only '{"__not_found__": true}'
    represents a previous 404 (nonexistent entry/assembly) — this also does
    not hit the network again.
    """
    if cache_path.exists():
        try:
            import json
            data = json.loads(cache_path.read_text(encoding="utf-8"))
            if data.get("__not_found__"):
                return None
            return data
        except (ValueError, OSError):
            pass  # corrupted cache, fall through to fetch again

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
    GET /core/entry/{pdb_id} — used only to get rcsb_entry_info.assembly_count
    (how many assemblies the entry has). Does NOT contain pdbx_struct_assembly:
    that category only exists at the "assembly" level of the API (see
    fetch_assembly_metadata).
    """
    url = f"{RCSB_ENTRY_API_BASE}/{pdb_id.upper()}"
    cache_path = outdir / f"{pdb_id}_entry_meta.json"
    return fetch_json_cached(url, cache_path, session)


def get_all_assembly_ids(pdb_id: str, outdir: Path, session: requests.Session) -> list:
    """
    Returns the list of assembly IDs of the entry (e.g.: ['1', '2', '3']),
    based on rcsb_entry_info.assembly_count.

    Does not filter by "author_defined_assembly" (see the module docstring
    for why). Extra assemblies generated by software (e.g. PISA) are usually
    crystallographic-symmetry copies of the SAME set of entities, so they
    normally do not introduce false positives in the composition comparison
    done in analyze_pdb — what matters is comparing WHICH entities exist,
    not where the assembly label came from.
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
# mmCIF parsing (gemmi)
# --------------------------------------------------------------------------- #

def read_cif_block(path: Path) -> gemmi.cif.Block:
    doc = gemmi.cif.read(str(path))  # gemmi handles .cif and .cif.gz transparently
    return doc.sole_block()


def get_entity_info(block: gemmi.cif.Block) -> dict:
    """Returns {entity_id: {'description': str, 'type': str}} from the _entity category."""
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
    Extracts the structural composition of an already-downloaded assembly:
      - chains: chains (_struct_asym.id) present in the assembly
      - polymer_descriptions: descriptions of the polymeric entities present
        (filters _entity.type == 'polymer', excluding water/ions/ligands)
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
# Main logic per PDB ID
# --------------------------------------------------------------------------- #

def extract_pdb_id(pdb_field: str) -> str:
    """Extracts the PDB ID from fields like '8rlv-assembly1' -> '8rlv'."""
    m = re.match(r"^([0-9a-zA-Z]{4})", pdb_field.strip())
    if not m:
        raise ValueError(f"Could not extract PDB ID from: {pdb_field!r}")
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
            log.warning("Assembly %s of PDB %s could not be downloaded.", asm_id, pdb_id)
            continue
        try:
            compositions[asm_id] = get_assembly_composition(asm_path)
        except Exception as exc:  # mmCIF parsing can fail on exotic formats
            log.warning("Error parsing assembly %s of %s: %s", asm_id, pdb_id, exc)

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
        # Real signal of a "missing piece": entity type that only appears in
        # another assembly (e.g.: TCR absent from assembly1).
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
            # Same entity composition, only the number of copies differs
            # (e.g.: crystallographic symmetry). It is NOT flagged for manual
            # checking, but is recorded for anyone who wants to audit it later.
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
        description="Checks whether assembly1 of each PDB ID contains the full "
        "polymeric-entity composition present in the other assemblies of the same entry."
    )
    parser.add_argument("--input", required=True, help="Foldseek hits CSV (columns: pdb,chain,tstart,tend,status)")
    parser.add_argument(
        "--outdir",
        default="assemblies_cif",
        help="Directory to save the downloaded mmCIF files and the metadata JSON cache (default: assemblies_cif). "
        "Files already present here are reused, not downloaded again.",
    )
    parser.add_argument("--report", default="assembly_check_report.csv", help="Output CSV with the check result")
    parser.add_argument(
        "--flagged-only",
        action="store_true",
        help="If set, --report will only have the rows with needs_manual_check=True",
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
    log.info("Total unique PDB IDs in the CSV: %d", len(pdb_ids))

    session = requests.Session()
    session.headers.update({"User-Agent": USER_AGENT})

    results = []
    for i, pdb_id in enumerate(pdb_ids, 1):
        log.info("[%d/%d] Processing %s", i, len(pdb_ids), pdb_id)
        try:
            res = analyze_pdb(pdb_id, outdir, session)
        except Exception as exc:
            log.exception("Unexpected error processing %s", pdb_id)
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
        "Done. %d/%d PDB IDs flagged for manual checking. Report: %s",
        n_flagged, len(pdb_ids), args.report,
    )


if __name__ == "__main__":
    main()
