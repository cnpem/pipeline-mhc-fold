#!/usr/bin/env python3
"""
fetch_pdb_resolution.py

Busca rcsb_entry_info.resolution_combined (GET /core/entry/{pdb_id}) pra
cada PDB ID em step9_annotations.csv, junta com mapped_class/gene_name, e
salva um CSV pronto pra violin_universal.py.

Cache em disco (--cache_dir) -- reruns nao batem na rede de novo pros IDs
ja resolvidos.

Uso:
    python3 fetch_pdb_resolution.py \\
        --annotations /path/step9_annotations.csv \\
        --cache_dir cache_entry_meta \\
        --output pdb_resolution.csv
"""
import argparse
import csv
import json
import time
from pathlib import Path

import requests

RCSB_ENTRY_API_BASE = "https://data.rcsb.org/rest/v1/core/entry"
USER_AGENT = "pmhc-resolution-fetch/1.0 (uso academico; LNBio/CNPEM)"
REQUEST_TIMEOUT = 30
SLEEP_BETWEEN_REQUESTS = 0.35
MAX_RETRIES = 3


def fetch_json_cached(pdb_id: str, cache_dir: Path, session: requests.Session):
    cache_path = cache_dir / f"{pdb_id.lower()}_entry_meta.json"
    if cache_path.exists():
        try:
            data = json.loads(cache_path.read_text(encoding="utf-8"))
            if data.get("__not_found__"):
                return None
            return data
        except (ValueError, OSError):
            pass

    url = f"{RCSB_ENTRY_API_BASE}/{pdb_id.upper()}"
    for attempt in range(1, MAX_RETRIES + 1):
        try:
            resp = session.get(url, timeout=REQUEST_TIMEOUT)
            time.sleep(SLEEP_BETWEEN_REQUESTS)
            if resp.status_code == 404:
                cache_path.write_text(json.dumps({"__not_found__": True}))
                return None
            resp.raise_for_status()
            data = resp.json()
            cache_path.write_text(json.dumps(data))
            return data
        except requests.RequestException as exc:
            print(f"  tentativa {attempt}/{MAX_RETRIES} falhou para {pdb_id}: {exc}")
            time.sleep(1.0 * attempt)
    return None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--annotations", required=True)
    ap.add_argument("--cache_dir", default="cache_entry_meta")
    ap.add_argument("--output", default="pdb_resolution.csv")
    args = ap.parse_args()

    cache_dir = Path(args.cache_dir)
    cache_dir.mkdir(exist_ok=True)

    rows_by_pdb = {}
    with open(args.annotations, newline="") as f:
        for row in csv.DictReader(f):
            rows_by_pdb[row["pdb_id"].upper()] = row

    pdb_ids = sorted(rows_by_pdb.keys())
    print(f"Total de PDB IDs: {len(pdb_ids)}")

    session = requests.Session()
    session.headers.update({"User-Agent": USER_AGENT})

    out_rows = []
    n_not_found = 0
    n_no_resolution = 0
    for i, pdb_id in enumerate(pdb_ids, 1):
        if i % 100 == 0 or i == len(pdb_ids):
            print(f"[{i}/{len(pdb_ids)}] processando {pdb_id}")
        data = fetch_json_cached(pdb_id, cache_dir, session)
        ann = rows_by_pdb[pdb_id]
        if data is None:
            n_not_found += 1
            continue
        entry_info = data.get("rcsb_entry_info") or {}
        res_list = entry_info.get("resolution_combined")
        resolution = res_list[0] if res_list else None
        if resolution is None:
            n_no_resolution += 1
            continue
        out_rows.append({
            "pdb_id": pdb_id,
            "resolution": resolution,
            "gene_name": ann.get("gene_name", ""),
            "mapped_class": ann.get("mapped_class", ""),
            "mapped_superclass": ann.get("mapped_superclass", ""),
        })

    with open(args.output, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["pdb_id", "resolution", "gene_name", "mapped_class", "mapped_superclass"])
        w.writeheader()
        w.writerows(out_rows)

    print(f"\nConcluido. {len(out_rows)}/{len(pdb_ids)} com resolucao.")
    print(f"Entry nao encontrado (404): {n_not_found}")
    print(f"Sem resolution_combined (provavelmente predicted/theoretical model): {n_no_resolution}")
    print(f"Salvo: {args.output}")


if __name__ == "__main__":
    main()
