import pandas as pd
import requests
import os
import time

# ── Paths ──────────────────────────────────────────────────────────────────────
SPREADSHEET_PATH = "data/OGPP_master_spreadsheet.xlsx"
STRUCTURES_DIR   = "structures"
LOG_PATH         = "data/alphafold_download_log.csv"

# ── AlphaFold URL template ─────────────────────────────────────────────────────
def build_url(uniprot_id):
    return f"https://alphafold.ebi.ac.uk/files/AF-{uniprot_id}-F1-model_v4.pdb"

# ── Main downloader ────────────────────────────────────────────────────────────
def download_structures():
    # Load spreadsheet
    df = pd.read_excel(SPREADSHEET_PATH, engine='openpyxl')

    # Confirm column exists
    col = "UniProt accession ID"
    if col not in df.columns:
        print(f"ERROR: Column '{col}' not found.")
        print(f"Columns in your spreadsheet: {list(df.columns)}")
        return

    uniprot_ids = df[col].dropna().str.strip().tolist()
    print(f"Found {len(uniprot_ids)} UniProt IDs to download.\n")

    os.makedirs(STRUCTURES_DIR, exist_ok=True)

    log = []

    for uid in uniprot_ids:
        url      = build_url(uid)
        out_path = os.path.join(STRUCTURES_DIR, f"{uid}.pdb")

        # Skip if already downloaded
        if os.path.exists(out_path):
            print(f"[SKIP]    {uid} — already exists")
            log.append({"UniProt_ID": uid, "Status": "Already exists", "File": out_path})
            continue

        try:
            response = requests.get(url, timeout=30)

            if response.status_code == 200:
                with open(out_path, "wb") as f:
                    f.write(response.content)
                print(f"[OK]      {uid} — downloaded")
                log.append({"UniProt_ID": uid, "Status": "Downloaded", "File": out_path})

            elif response.status_code == 404:
                print(f"[MISSING] {uid} — not found on AlphaFold DB")
                log.append({"UniProt_ID": uid, "Status": "Not found (404)", "File": ""})

            else:
                print(f"[ERROR]   {uid} — HTTP {response.status_code}")
                log.append({"UniProt_ID": uid, "Status": f"HTTP error {response.status_code}", "File": ""})

        except requests.exceptions.Timeout:
            print(f"[TIMEOUT] {uid} — request timed out, skipping")
            log.append({"UniProt_ID": uid, "Status": "Timeout", "File": ""})

        except requests.exceptions.ConnectionError:
            print(f"[CONN ERR] {uid} — connection failed, check internet")
            log.append({"UniProt_ID": uid, "Status": "Connection error", "File": ""})

        time.sleep(0.5)  # polite delay between requests

    # ── Save log ───────────────────────────────────────────────────────────────
    log_df = pd.DataFrame(log)
    log_df.to_csv(LOG_PATH, index=False)

    # ── Summary ────────────────────────────────────────────────────────────────
    downloaded = log_df[log_df["Status"] == "Downloaded"].shape[0]
    skipped    = log_df[log_df["Status"] == "Already exists"].shape[0]
    failed     = log_df[~log_df["Status"].isin(["Downloaded", "Already exists"])].shape[0]

    print(f"\n{'─'*50}")
    print(f"DONE — {downloaded} downloaded | {skipped} skipped | {failed} failed")
    print(f"Log saved to: {LOG_PATH}")
    print(f"{'─'*50}")

if __name__ == "__main__":
    download_structures()