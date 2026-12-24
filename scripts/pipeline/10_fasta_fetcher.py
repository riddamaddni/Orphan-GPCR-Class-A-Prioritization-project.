"""
OGPP - Script 10: UniProt FASTA Fetcher (BLAST query prep)
--------------------------------------------------------------
Pulls the canonical FASTA sequence for each receptor's UniProt accession
ID directly from the UniProt REST API, and concatenates them into a
single multi-FASTA file for use as BLAST query input (Step 1 of the
paralog-check workflow).

Reads:
    data/OGPP_master_spreadsheet_v4.xlsx   (must contain UniProt accession ID column)

Writes:
    data/blast/query_sequences.fasta        (all 21 sequences, one file)
    data/blast/fasta_fetch_log.csv          (per-receptor fetch status)

Run from the project root with the venv activated:
    python scripts\pipeline\10_fasta_fetcher.py
"""

import sys
import time
from pathlib import Path

import pandas as pd
import requests

# ---------------------------------------------------------------
# CONFIG - adjust paths/column names here if your setup differs
# ---------------------------------------------------------------
PROJECT_ROOT = Path(__file__).resolve().parents[2]
MASTER_V4_PATH = PROJECT_ROOT / "data" / "OGPP_master_spreadsheet_v4.xlsx"
BLAST_DIR = PROJECT_ROOT / "data" / "blast"
OUTPUT_FASTA_PATH = BLAST_DIR / "query_sequences.fasta"
LOG_PATH = BLAST_DIR / "fasta_fetch_log.csv"

UNIPROT_ID_COL = "UniProt accession ID"   # column name in your master spreadsheet
GENE_NAME_COL = "Gene name"                # used to label sequences readably

UNIPROT_FASTA_URL = "https://rest.uniprot.org/uniprotkb/{}.fasta"
REQUEST_TIMEOUT_SECONDS = 15
SLEEP_BETWEEN_REQUESTS = 0.5   # be polite to the API, avoid hammering it


def load_receptor_list():
    if not MASTER_V4_PATH.exists():
        sys.exit(f"ERROR: {MASTER_V4_PATH} not found. Run this after Script 06b.")

    df = pd.read_excel(MASTER_V4_PATH)

    if UNIPROT_ID_COL not in df.columns:
        sys.exit(
            f"ERROR: Column '{UNIPROT_ID_COL}' not found in {MASTER_V4_PATH.name}. "
            f"Available columns: {list(df.columns)}"
        )

    return df[[UNIPROT_ID_COL, GENE_NAME_COL]].dropna(subset=[UNIPROT_ID_COL])


def fetch_fasta(uniprot_id):
    """Returns raw FASTA text for one UniProt ID, or None on failure."""
    url = UNIPROT_FASTA_URL.format(uniprot_id.strip())
    try:
        resp = requests.get(url, timeout=REQUEST_TIMEOUT_SECONDS)
        if resp.status_code == 200 and resp.text.startswith(">"):
            return resp.text.strip()
        else:
            return None
    except requests.exceptions.RequestException:
        return None


def relabel_header(fasta_text, gene_name, uniprot_id):
    """
    Replaces UniProt's default header with a cleaner one so BLAST output
    is easier to read later, e.g. '>Q99678|GPR20' instead of the full
    UniProt description line.
    """
    lines = fasta_text.splitlines()
    lines[0] = f">{uniprot_id}|{gene_name}"
    return "\n".join(lines)


def main():
    BLAST_DIR.mkdir(parents=True, exist_ok=True)

    receptors = load_receptor_list()
    print(f"Fetching FASTA sequences for {len(receptors)} receptors...\n")

    fasta_records = []
    log_rows = []

    for _, row in receptors.iterrows():
        uniprot_id = str(row[UNIPROT_ID_COL]).strip()
        gene_name = str(row[GENE_NAME_COL]).strip()

        fasta_text = fetch_fasta(uniprot_id)

        if fasta_text:
            cleaned = relabel_header(fasta_text, gene_name, uniprot_id)
            fasta_records.append(cleaned)
            status = "OK"
            print(f"  [OK]     {uniprot_id}  ({gene_name})")
        else:
            status = "FAILED"
            print(f"  [FAILED] {uniprot_id}  ({gene_name}) - check ID or network/manual download")

        log_rows.append({
            "UniProt_ID": uniprot_id,
            "Gene_Name": gene_name,
            "Status": status,
        })

        time.sleep(SLEEP_BETWEEN_REQUESTS)

    # Write combined FASTA file
    if fasta_records:
        with open(OUTPUT_FASTA_PATH, "w") as f:
            f.write("\n\n".join(fasta_records) + "\n")
        print(f"\nSaved {len(fasta_records)} sequences to: {OUTPUT_FASTA_PATH}")
    else:
        print("\nWARNING: No sequences were fetched successfully. FASTA file not written.")

    # Write log
    log_df = pd.DataFrame(log_rows)
    log_df.to_csv(LOG_PATH, index=False)
    print(f"Fetch log saved to: {LOG_PATH}")

    failed = log_df[log_df["Status"] == "FAILED"]
    if not failed.empty:
        print(f"\n{len(failed)} receptor(s) failed to fetch:")
        for _, r in failed.iterrows():
            print(f"   - {r['UniProt_ID']} ({r['Gene_Name']})")
        print(
            "   If this is a network block (like alphafold.ebi.ac.uk earlier), "
            "manually download these FASTA files from uniprot.org and append them "
            "to query_sequences.fasta by hand."
        )


if __name__ == "__main__":
    main()