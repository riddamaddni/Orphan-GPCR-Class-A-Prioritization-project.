"""
OGPP — Script 06d: Novelty (Nv) Normalizer
------------------------------------------------------------
Reads the current master spreadsheet, computes the Nv component
(Novelty) from PubMed count, and writes an updated spreadsheet
with the Nv column added.

Per Master Plan Section 6:
    raw  = log10(PubMed_count + 1)
    Nv   = (max(raw) - raw) / (max(raw) - min(raw))

High Nv (near 1.0) = very few papers = highly unexplored / novel.
Low Nv (near 0.0)  = heavily studied = not really "orphan" in the
                     novelty sense (e.g. a characterized receptor).

The +1 inside the log avoids log10(0) for receptors with zero
PubMed hits. This follows the same min-max convention already
used for Es, Dn, and Ga so every composite component sits on a
comparable 0-1 scale.

Input:  data/OGPP_master_spreadsheet_v6.xlsx  (edit INPUT_FILE below
        if your current version differs)
Output: data/OGPP_master_spreadsheet_v7.xlsx
"""

import numpy as np
import pandas as pd
from pathlib import Path

# ---------------------------------------------------------------
# CONFIG — adjust paths if your project structure differs
# ---------------------------------------------------------------
PROJECT_ROOT = Path(r"C:\Users\haroo\OneDrive\Desktop\OGPP")
DATA_DIR = PROJECT_ROOT / "data"

INPUT_FILE = DATA_DIR / "OGPP_master_spreadsheet_v7.xlsx"
OUTPUT_FILE = DATA_DIR / "OGPP_master_spreadsheet_v7.xlsx"

PUBMED_COL = "PubMed count"
NV_RAW_COL = "Nv_log_raw"   # diagnostic column, kept for transparency
NV_COL = "Nv"


def compute_nv(df: pd.DataFrame) -> pd.DataFrame:
    """Add Nv_log_raw (diagnostic) and Nv (0-1 normalized) columns."""
    if PUBMED_COL not in df.columns:
        raise KeyError(
            f"Column '{PUBMED_COL}' not found in spreadsheet. "
            f"Available columns: {list(df.columns)}"
        )

    counts = pd.to_numeric(df[PUBMED_COL], errors="coerce")

    n_missing = counts.isna().sum()
    if n_missing > 0:
        print(f"WARNING: {n_missing} receptor(s) have missing/non-numeric "
              f"{PUBMED_COL} values. Their Nv will be left blank — "
              f"fix the source data or fill manually before scoring.")

    n_negative = (counts < 0).sum()
    if n_negative > 0:
        print(f"WARNING: {n_negative} receptor(s) have negative "
              f"{PUBMED_COL} values, which shouldn't be possible. "
              f"Check the source data.")

    raw = np.log10(counts + 1)
    df[NV_RAW_COL] = raw.round(4)

    min_raw = raw.min()
    max_raw = raw.max()

    if max_raw == min_raw:
        print("WARNING: Max and min log-PubMed values are equal — "
              "cannot normalize. Setting Nv = 1.0 for all receptors.")
        df[NV_COL] = 1.0
        return df

    df[NV_COL] = (max_raw - raw) / (max_raw - min_raw)
    df[NV_COL] = df[NV_COL].round(4)

    print(f"log10(count+1) range used for normalization: "
          f"min={min_raw:.4f}, max={max_raw:.4f}")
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

    df = compute_nv(df)

    # Quick sanity summary to the console, most novel first
    print("\n--- Nv summary ---")
    print(df[["Gene name", PUBMED_COL, NV_RAW_COL, NV_COL]]
          .sort_values(NV_COL, ascending=False)
          .to_string(index=False))

    # Flag the low end explicitly — these are your "not really orphan
    # by novelty" receptors, worth a note in Discussion if they place
    # highly on other components.
    low_nv = df[df[NV_COL] < 0.15][["Gene name", PUBMED_COL, NV_COL]]
    if not low_nv.empty:
        print("\n--- Low-novelty flags (Nv < 0.15) — heavily studied, "
              "consider noting in Discussion ---")
        print(low_nv.to_string(index=False))

    OUTPUT_FILE.parent.mkdir(parents=True, exist_ok=True)
    df.to_excel(OUTPUT_FILE, index=False)
    print(f"\nSaved: {OUTPUT_FILE}")
    print(f"Rows: {len(df)} | Columns: {len(df.columns)}")


if __name__ == "__main__":
    main()