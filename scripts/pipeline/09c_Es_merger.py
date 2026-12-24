"""
OGPP - Script 09c: Merge Expression Selectivity (Es) into Master Spreadsheet (v7)
-----------------------------------------------------------------------------------
Reads the Es column produced by Script 09b (Expression Selectivity Normalizer)
and merges it into the current master spreadsheet v7.

Es = (Max_Breadth - Breadth) / (Max_Breadth - Min_Breadth)

High Es (near 1.0) = narrow/restricted tissue expression = better predicted
                      therapeutic window.
Low Es  (near 0.0) = broad/ubiquitous expression = higher predicted
                      off-target toxicity risk.

Reads:
    data/OGPP_master_spreadsheet_v6.xlsx    (from Script 09b, contains Es)
    data/OGPP_master_spreadsheet_v7.xlsx    (current master spreadsheet)

Writes:
    data/OGPP_master_spreadsheet_v7.xlsx    (updated with Es column)

Run from the project root with the venv activated:
    py -3.11 scripts\pipeline\09c_Es_merger.py
"""

import sys
from pathlib import Path

import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parents[2]
DATA_DIR = PROJECT_ROOT / "data"

SOURCE_PATH = DATA_DIR / "OGPP_master_spreadsheet_v6.xlsx"
MASTER_V7_PATH = DATA_DIR / "OGPP_master_spreadsheet_v7.xlsx"

KEY_COL = "UniProt accession ID"
ES_COL = "Es"
BREADTH_COL = "Expression_Breadth"


def main():
    if not SOURCE_PATH.exists():
        sys.exit(f"ERROR: {SOURCE_PATH} not found. Run Script 09b first.")
    if not MASTER_V7_PATH.exists():
        sys.exit(f"ERROR: {MASTER_V7_PATH} not found.")

    source = pd.read_excel(SOURCE_PATH)
    master = pd.read_excel(MASTER_V7_PATH)

    if ES_COL not in source.columns:
        sys.exit(
            f"ERROR: Column '{ES_COL}' not found in {SOURCE_PATH.name}. "
            f"Run Script 09b first."
        )
    if KEY_COL not in source.columns or KEY_COL not in master.columns:
        sys.exit(f"ERROR: Key column '{KEY_COL}' missing from one of the spreadsheets.")

    es_data = source[[KEY_COL, ES_COL]].copy()

    if ES_COL in master.columns:
        master.drop(columns=[ES_COL], inplace=True)

    master = master.merge(es_data, on=KEY_COL, how="left")

    missing = master[master[ES_COL].isna()]
    if len(missing) > 0:
        print(f"WARNING: {len(missing)} receptor(s) had no Es value:")
        for uid in missing[KEY_COL]:
            print(f"   - {uid}")

    master.to_excel(MASTER_V7_PATH, index=False)

    es = pd.to_numeric(master[ES_COL], errors="coerce")
    print(f"\nSaved: {MASTER_V7_PATH}")
    print(f"Rows: {len(master)} | Columns: {len(master.columns)}")
    print(f"\nEs summary: mean={es.mean():.4f}  min={es.min():.4f}  max={es.max():.4f}")
    print(f"\nTop 5 by Es (most selective expression):")
    top5 = master.nlargest(5, ES_COL)
    for _, r in top5.iterrows():
        breadth = r.get(BREADTH_COL, "?")
        print(f"  {r['Gene name']:12s}  Es={r[ES_COL]:.4f}  Breadth={breadth}")


if __name__ == "__main__":
    main()
