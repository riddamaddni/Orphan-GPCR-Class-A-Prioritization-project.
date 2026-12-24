"""
OGPP - Script 15: Merge Genetic Association (GWAS) Scores into Master Spreadsheet (v6 -> v7)
---------------------------------------------------------------------------------------------
Reads the genetic association scores produced by Script 14 and merges them
into the OGPP master spreadsheet v6, producing v7.

New columns added:
    OT_disease_count        number of associated diseases in Open Targets
    OT_top_disease_1        highest-scoring associated disease
    OT_top_disease_2        second-highest associated disease
    OT_top_disease_3        third-highest associated disease
    Ga_raw_score            raw genetic association score (rank-weighted mean)
    Ga                      min-max normalised Ga (0-1)
    Ga_flag                 OK / No genetic evidence found / NO_ENSEMBL_MAPPING

Reads:
    data/genetic_association_scores.csv     (from Script 14)
    data/OGPP_master_spreadsheet_v6.xlsx    (current master spreadsheet)

Writes:
    data/OGPP_master_spreadsheet_v7.xlsx

Run from the project root with the venv activated:
    python scripts\pipeline\15_spreadsheet_merger_GWAS.py
"""

import sys
from pathlib import Path

import pandas as pd

# ---------------------------------------------------------------
# CONFIG
# ---------------------------------------------------------------
PROJECT_ROOT = Path(__file__).resolve().parents[2]
SCORES_PATH = PROJECT_ROOT / "data" / "genetic_association_scores.csv"
MASTER_V6_PATH = PROJECT_ROOT / "data" / "OGPP_master_spreadsheet_v6.xlsx"
MASTER_V7_PATH = PROJECT_ROOT / "data" / "OGPP_master_spreadsheet_v7.xlsx"

MASTER_KEY_COL = "UniProt accession ID"
SCORES_KEY_COL = "UniProt accession ID"

COLUMNS_TO_MERGE = [
    "OT_disease_count",
    "OT_top_disease_1",
    "OT_top_disease_2",
    "OT_top_disease_3",
    "Ga_raw_score",
    "Ga",
    "Ga_flag",
]


def load_inputs():
    if not SCORES_PATH.exists():
        sys.exit(f"ERROR: {SCORES_PATH} not found. Run Script 14 first.")
    if not MASTER_V6_PATH.exists():
        sys.exit(f"ERROR: {MASTER_V6_PATH} not found.")

    scores = pd.read_csv(SCORES_PATH)
    master = pd.read_excel(MASTER_V6_PATH)

    if SCORES_KEY_COL not in scores.columns:
        sys.exit(
            f"ERROR: Column '{SCORES_KEY_COL}' not found in {SCORES_PATH.name}. "
            f"Available columns: {list(scores.columns)}"
        )
    if MASTER_KEY_COL not in master.columns:
        sys.exit(
            f"ERROR: Column '{MASTER_KEY_COL}' not found in {MASTER_V6_PATH.name}. "
            f"Available columns: {list(master.columns)}"
        )

    for col in COLUMNS_TO_MERGE:
        if col not in scores.columns:
            sys.exit(
                f"ERROR: Expected column '{col}' not found in {SCORES_PATH.name}. "
                f"Available columns: {list(scores.columns)}"
            )

    return scores, master


def merge_and_save(scores, master):
    merge_cols = [SCORES_KEY_COL] + COLUMNS_TO_MERGE
    scores_subset = scores[merge_cols].rename(columns={SCORES_KEY_COL: MASTER_KEY_COL})

    merged = master.merge(scores_subset, on=MASTER_KEY_COL, how="left")

    unmatched = merged[merged["Ga"].isna()][MASTER_KEY_COL].tolist()
    if unmatched:
        print(f"WARNING: {len(unmatched)} receptor(s) had no genetic association score:")
        for uid in unmatched:
            print(f"   - {uid}")

    ga_flag_col = "Ga_flag"
    no_evidence = merged[merged[ga_flag_col] == "No genetic evidence found"]
    if len(no_evidence) > 0:
        print(f"\n{len(no_evidence)} receptor(s) had Open Targets data but no genetic evidence (Ga=0).")

    no_mapping = merged[merged[ga_flag_col] == "NO_ENSEMBL_MAPPING"]
    if len(no_mapping) > 0:
        print(f"{len(no_mapping)} receptor(s) had no Ensembl gene mapping.")

    merged.to_excel(MASTER_V7_PATH, index=False)
    print(f"\nSaved: {MASTER_V7_PATH}")
    print(f"Rows: {len(merged)} | Columns: {len(merged.columns)}")

    ga_present = merged["Ga"].notna().sum()
    print(f"Receptors with Ga score: {ga_present}/{len(merged)}")


def main():
    scores, master = load_inputs()
    print(f"Loaded {len(scores)} scores from {SCORES_PATH.name}")
    print(f"Loaded {len(master)} receptors from {MASTER_V6_PATH.name}")

    merge_and_save(scores, master)


if __name__ == "__main__":
    main()
