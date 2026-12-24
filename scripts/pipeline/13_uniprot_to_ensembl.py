"""
OGPP - Script 13: Add Ensembl Gene IDs to Master Spreadsheet
--------------------------------------------------------------
Uses the UniProt ID mapping REST API to batch-convert UniProt
accession IDs → Ensembl gene IDs, then merges the result into the
master spreadsheet (v5 → v6).

Reads:
    data/OGPP_master_spreadsheet_v5.xlsx

Writes:
    data/OGPP_master_spreadsheet_v6.xlsx

Run from the project root with the venv activated:
    python scripts\pipeline\13_uniprot_to_ensembl.py
"""

import sys
import time
from pathlib import Path

import pandas as pd
import requests

PROJECT_ROOT = Path(__file__).resolve().parents[2]
MASTER_V5_PATH = PROJECT_ROOT / "data" / "OGPP_master_spreadsheet_v5.xlsx"
MASTER_V6_PATH = PROJECT_ROOT / "data" / "OGPP_master_spreadsheet_v6.xlsx"

UNIPROT_ID_COL = "UniProt accession ID"

UNIPROT_IDMAPPING_URL = "https://rest.uniprot.org/idmapping/run"
UNIPROT_STATUS_URL = "https://rest.uniprot.org/idmapping/status"
POLL_INTERVAL = 2


def submit_idmapping(uniprot_ids):
    resp = requests.post(
        UNIPROT_IDMAPPING_URL,
        data={
            "from": "UniProtKB_AC-ID",
            "to": "Ensembl",
            "ids": ",".join(uniprot_ids),
        },
        timeout=30,
    )
    resp.raise_for_status()
    job_id = resp.json().get("jobId")
    if not job_id:
        sys.exit(f"ERROR: UniProt ID mapping did not return a jobId. Response: {resp.text}")
    return job_id


def poll_results(job_id):
    url = f"{UNIPROT_STATUS_URL}/{job_id}"
    for _ in range(60):
        resp = requests.get(url, timeout=30)
        resp.raise_for_status()
        data = resp.json()
        if "results" in data:
            return data["results"]
        if "failedIds" in data:
            print(f"WARNING: Some IDs failed to map: {data['failedIds']}")
            return data.get("results", [])
        time.sleep(POLL_INTERVAL)
    sys.exit("ERROR: Timed out waiting for UniProt ID mapping results.")


def build_mapping(results):
    mapping = {}
    for entry in results:
        from_id = entry.get("from", "")
        to_val = entry.get("to", "")
        if isinstance(to_val, dict):
            gene_id = to_val.get("gene") or to_val.get("id") or ""
        else:
            gene_id = str(to_val)
        mapping[from_id] = gene_id
    return mapping


def main():
    if not MASTER_V5_PATH.exists():
        sys.exit(f"ERROR: {MASTER_V5_PATH} not found.")

    df = pd.read_excel(MASTER_V5_PATH)
    if UNIPROT_ID_COL not in df.columns:
        sys.exit(f"ERROR: Column '{UNIPROT_ID_COL}' not found.")

    uniprot_ids = df[UNIPROT_ID_COL].dropna().unique().tolist()
    print(f"Querying UniProt ID mapping for {len(uniprot_ids)} accessions...")

    job_id = submit_idmapping(uniprot_ids)
    print(f"Job submitted: {job_id}")

    results = poll_results(job_id)
    print(f"Received {len(results)} mapping result(s).")

    mapping = build_mapping(results)

    df["Ensembl_Gene_ID"] = df[UNIPROT_ID_COL].map(mapping).fillna("")

    missing = df[df["Ensembl_Gene_ID"] == ""]
    if len(missing) > 0:
        print(f"\nWARNING: {len(missing)} accession(s) had no Ensembl mapping:")
        for uid in missing[UNIPROT_ID_COL]:
            print(f"   - {uid}")

    df.to_excel(MASTER_V6_PATH, index=False)
    print(f"\nSaved: {MASTER_V6_PATH}")
    print(f"Rows: {len(df)} | Columns: {len(df.columns)}")


if __name__ == "__main__":
    main()
