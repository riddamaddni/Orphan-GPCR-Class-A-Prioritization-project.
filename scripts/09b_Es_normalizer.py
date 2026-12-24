"""
OGPP — Script 06c: Expression Selectivity (Es) Normalizer
------------------------------------------------------------
Reads the current master spreadsheet, computes the Es component
(Expression Selectivity) from Expression_Breadth via min-max
normalization, and writes an updated spreadsheet with the Es
column added.

Es = (Max_Breadth - Breadth) / (Max_Breadth - Min_Breadth)

High Es (near 1.0) = narrow/restricted tissue expression = better
predicted therapeutic window.
Low Es (near 0.0) = broad/ubiquitous expression = higher predicted
off-target toxicity risk.

This follows the same min-max normalization convention already
used for Dn and Ga, so all composite components are on the same
0-1 scale before the Week 5 composite score is computed.

Input:  data/OGPP_master_spreadsheet_v5.xlsx  (edit INPUT_FILE below
        if your current version differs)
Output: data/OGPP_master_spreadsheet_v6.xlsx
"""

import pandas as pd
from pathlib import Path

# ---------------------------------------------------------------
# CONFIG — adjust paths if your project structure differs
# ---------------------------------------------------------------
PROJECT_ROOT = Path(r"C:\Users\haroo\OneDrive\Desktop\OGPP")
DATA_DIR = PROJECT_ROOT / "data"

INPUT_FILE = DATA_DIR / "OGPP_master_spreadsheet_v5.xlsx"
OUTPUT_FILE = DATA_DIR / "OGPP_master_spreadsheet_v6.xlsx"

BREADTH_COL = "Expression_Breadth"
ES_COL = "Es"


def compute_es(df: pd.DataFrame) -> pd.DataFrame:
    """Add a min-max normalized Es column derived from Expression_Breadth."""
    if BREADTH_COL not in df.columns:
        raise KeyError(
            f"Column '{BREADTH_COL}' not found in spreadsheet. "
            f"Available columns: {list(df.columns)}"
        )

    breadth = pd.to_numeric(df[BREADTH_COL], errors="coerce")

    n_missing = breadth.isna().sum()
    if n_missing > 0:
        print(f"WARNING: {n_missing} receptor(s) have missing/non-numeric "
              f"{BREADTH_COL} values. Their Es will be left blank — "
              f"fix the source data or fill manually before scoring.")

    min_b = breadth.min()
    max_b = breadth.max()

    if max_b == min_b:
        # Degenerate case: everyone has identical breadth.
        print("WARNING: Max and min Expression_Breadth are equal — "
              "cannot normalize. Setting Es = 1.0 for all receptors.")
        df[ES_COL] = 1.0
        return df

    df[ES_COL] = (max_b - breadth) / (max_b - min_b)
    df[ES_COL] = df[ES_COL].round(4)

    print(f"Breadth range used for normalization: min={min_b}, max={max_b}")
    return df


def main():
    if not INPUT_FILE.exists():
        raise FileNotFoundError(
            f"Input file not found: {INPUT_FILE}\n"
            f"Edit INPUT_FILE at the top of this script to point at your "
            f"current master spreadsheet version."
        )

    print(f"Reading: {INPUT_FILE}")
    df = pd.read_excel(INPUT_FILE)

    df = compute_es(df)

    # Quick sanity summary to the console
    print("\n--- Es summary ---")
    print(df[["Gene name", BREADTH_COL, ES_COL]].sort_values(
        ES_COL, ascending=False).to_string(index=False))

    OUTPUT_FILE.parent.mkdir(parents=True, exist_ok=True)
    df.to_excel(OUTPUT_FILE, index=False)
    print(f"\nSaved: {OUTPUT_FILE}")
    print(f"Rows: {len(df)} | Columns: {len(df.columns)}")


if __name__ == "__main__":
    main()