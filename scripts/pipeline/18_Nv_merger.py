"""
OGPP - Script 18: Merge Novelty (Nv) into Master Spreadsheet
---------------------------------------------------------------
Reads the Nv columns produced by Script 17 (Novelty Normalizer)
and merges them into the current master spreadsheet.

Per Master Plan Section 6:
    raw  = log10(PubMed_count + 1)
    Nv   = (max(raw) - raw) / (max(raw) - min(raw))

High Nv (near 1.0) = very few papers = highly unexplored / novel.
Low Nv  (near 0.0) = heavily studied = not really "orphan" in the
                     novelty sense.

Reads:
    data/OGPP_master_spreadsheet_v7.xlsx    (from Script 17, contains Nv)
    data/OGPP_master_spreadsheet_v7.xlsx    (current master spreadsheet)

Writes:
    data/OGPP_master_spreadsheet_v7.xlsx    (updated with Nv columns)

Run from the project root with the venv activated:
    py -3.11 scripts\pipeline/18_Nv_merger.py
"""

import sys
from pathlib import Path

import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parents[2]
DATA_DIR = PROJECT_ROOT / "data"

SOURCE_PATH = DATA_DIR / "OGPP_master_spreadsheet_v7.xlsx"
MASTER_V7_PATH = DATA_DIR / "OGPP_master_spreadsheet_v7.xlsx"

KEY_COL = "UniProt accession ID"
NV_COL = "Nv"
NV_RAW_COL = "Nv_log_raw"


def main():
    if not SOURCE_PATH.exists():
        sys.exit(f"ERROR: {SOURCE_PATH} not found. Run Script 17 first.")
    if not MASTER_V7_PATH.exists():
        sys.exit(f"ERROR: {MASTER_V7_PATH} not found.")

    source = pd.read_excel(SOURCE_PATH)
    master = pd.read_excel(MASTER_V7_PATH)

    if NV_COL not in source.columns:
        sys.exit(
            f"ERROR: Column '{NV_COL}' not found in {SOURCE_PATH.name}. "
            f"Run Script 17 first."
        )
    if KEY_COL not in source.columns or KEY_COL not in master.columns:
        sys.exit(f"ERROR: Key column '{KEY_COL}' missing from one of the spreadsheets.")

    nv_data = source[[KEY_COL, NV_RAW_COL, NV_COL]].copy()

    for col in [NV_RAW_COL, NV_COL]:
        if col in master.columns:
            master.drop(columns=[col], inplace=True)

    master = master.merge(nv_data, on=KEY_COL, how="left")

    missing = master[master[NV_COL].isna()]
    if len(missing) > 0:
        print(f"WARNING: {len(missing)} receptor(s) had no Nv value:")
        for uid in missing[KEY_COL]:
            print(f"   - {uid}")

    master.to_excel(MASTER_V7_PATH, index=False)

    nv = pd.to_numeric(master[NV_COL], errors="coerce")
    print(f"\nSaved: {MASTER_V7_PATH}")
    print(f"Rows: {len(master)} | Columns: {len(master.columns)}")
    print(f"\nNv summary: mean={nv.mean():.4f}  min={nv.min():.4f}  max={nv.max():.4f}")
    print(f"\nTop 5 by Nv (most novel / least studied):")
    top5 = master.nlargest(5, NV_COL)
    for _, r in top5.iterrows():
        pubmed = r.get("PubMed count", "?")
        print(f"  {r['Gene name']:12s}  Nv={r[NV_COL]:.4f}  PubMed={pubmed}")

    low_nv = master[master[NV_COL] < 0.15]
    if len(low_nv) > 0:
        print(f"\nLow-novelty flags (Nv < 0.15):")
        for _, r in low_nv.iterrows():
            print(f"  {r['Gene name']:12s}  Nv={r[NV_COL]:.4f}  PubMed={r['PubMed count']}")


if __name__ == "__main__":
    main()
