"""
OGPP — Script 19: Composite Priority Score + Ranking + Sensitivity Analysis
----------------------------------------------------------------------------
WHAT THIS SCRIPT DOES:

1. Reads the v9 master spreadsheet (multi-sheet format with separate
   tabs for each score component). All scores are disease-filtered:
   - Dn from Script 06b (EFO therapeutic area filtered)
   - Ga from Script 14b (EFO therapeutic area filtered)
   - Es from Script 09b
   - Nv_adj from Script 17b (paralogy-adjusted novelty)
   - Ps from DogSiteScorer

2. Computes the composite priority score using the 5-term formula:
       Composite = 0.20*Ps + 0.20*Dn + 0.20*Es + 0.20*Nv + 0.20*Ga
   (weights are configurable below — see WEIGHT_SCHEMES)

3. Ranks all receptors by composite score (Rank 1 = highest priority).

4. Runs a sensitivity analysis: recomputes the ranking under five
   additional weight schemes and reports whether the top-5 receptors
   stay the same across all schemes.

5. Saves:
   - Full ranked table (all schemes' composite scores + base rank)
   - A separate sensitivity summary

Input:  data/OGPP_master_spreadsheet_v9.xlsx  (multi-sheet)
Output: data/OGPP_composite_ranked_table.xlsx
        data/OGPP_sensitivity_analysis.xlsx
"""

import pandas as pd
from pathlib import Path

# ---------------------------------------------------------------
# CONFIG
# ---------------------------------------------------------------
PROJECT_ROOT = Path(r"C:\Users\haroo\OneDrive\Desktop\OGPP")
DATA_DIR = PROJECT_ROOT / "data"

INPUT_FILE = DATA_DIR / "OGPP_master_spreadsheet_v9.xlsx"
RANKED_OUTPUT = DATA_DIR / "OGPP_composite_ranked_table.xlsx"
SENSITIVITY_OUTPUT = DATA_DIR / "OGPP_sensitivity_analysis.xlsx"

PS_COL = "Ps_Drug_Score"
DN_COL = "Dn_score_700"
ES_COL = "Es"
NV_COLUMN = "Nv_adj"
GA_COL = "Ga"

TOP_N = 5

WEIGHT_SCHEMES = {
    "Base (equal)":         (0.20, 0.20, 0.20, 0.20, 0.20),
    "Disease-focused":      (0.15, 0.40, 0.15, 0.15, 0.15),
    "Structure-focused":    (0.40, 0.15, 0.15, 0.15, 0.15),
    "Novelty-focused":      (0.15, 0.15, 0.15, 0.40, 0.15),
    "Genetic-focused":      (0.15, 0.15, 0.15, 0.15, 0.40),
    "Expression-focused":   (0.15, 0.15, 0.40, 0.15, 0.15),
}


def validate_weights():
    for name, w in WEIGHT_SCHEMES.items():
        total = round(sum(w), 4)
        if total != 1.0:
            raise ValueError(f"Weight scheme '{name}' sums to {total}, not 1.0")


def compute_composite(df: pd.DataFrame) -> pd.DataFrame:
    required = [PS_COL, DN_COL, ES_COL, NV_COLUMN, GA_COL]
    missing = [c for c in required if c not in df.columns]
    if missing:
        raise KeyError(
            f"Missing required column(s): {missing}. "
            f"Run the Es, Nv/Nv_adj, and Dn/Ga scripts first."
        )

    for name, (w_ps, w_dn, w_es, w_nv, w_ga) in WEIGHT_SCHEMES.items():
        col = f"Composite_{name.split(' ')[0]}"  # e.g. Composite_Base
        df[col] = (
            w_ps * df[PS_COL]
            + w_dn * df[DN_COL]
            + w_es * df[ES_COL]
            + w_nv * df[NV_COLUMN]
            + w_ga * df[GA_COL]
        ).round(4)

    return df


def rank_by_base_scheme(df: pd.DataFrame) -> pd.DataFrame:
    df = df.sort_values("Composite_Base", ascending=False).reset_index(drop=True)
    if "Rank" in df.columns:
        df["Rank"] = range(1, len(df) + 1)
    else:
        df.insert(0, "Rank", range(1, len(df) + 1))
    return df


def sensitivity_summary(df: pd.DataFrame) -> pd.DataFrame:
    """For each weight scheme, find the top-N gene names, then report
    which receptors appear in the top-N across all schemes vs only some."""
    top_sets = {}
    for name in WEIGHT_SCHEMES:
        col = f"Composite_{name.split(' ')[0]}"
        top_genes = (
            df.sort_values(col, ascending=False)
            .head(TOP_N)["Gene name"]
            .tolist()
        )
        top_sets[name] = set(top_genes)

    all_genes = df["Gene name"].tolist()
    rows = []
    for gene in all_genes:
        appearances = [name for name, s in top_sets.items() if gene in s]
        if appearances:
            rows.append({
                "Gene name": gene,
                "Times in top-{}".format(TOP_N): len(appearances),
                "Schemes": ", ".join(appearances),
            })

    summary = pd.DataFrame(rows).sort_values(
        "Times in top-{}".format(TOP_N), ascending=False
    ).reset_index(drop=True)

    return summary


def main():
    validate_weights()

    if not INPUT_FILE.exists():
        raise FileNotFoundError(
            f"Input file not found: {INPUT_FILE}\n"
            f"Edit INPUT_FILE at the top of this script to point at your "
            f"current master spreadsheet version."
        )

    print(f"Reading: {INPUT_FILE}")
    print(f"Using novelty column: {NV_COLUMN}")

    sheets = pd.read_excel(INPUT_FILE, sheet_name=None)

    if "Ranked_table" in sheets:
        df = sheets["Ranked_table"]
    else:
        df = pd.read_excel(INPUT_FILE)

    df = compute_composite(df)
    df = rank_by_base_scheme(df)

    print("\n--- Composite ranking (Base/equal weights) ---")
    display_cols = ["Rank", "Gene name", PS_COL, DN_COL, ES_COL, NV_COLUMN,
                     GA_COL, "Composite_Base"]
    print(df[display_cols].to_string(index=False))

    summary = sensitivity_summary(df)
    print(f"\n--- Sensitivity analysis: appearances in top-{TOP_N} "
          f"across {len(WEIGHT_SCHEMES)} weight schemes ---")
    print(summary.to_string(index=False))

    stable_top5 = summary[summary["Times in top-{}".format(TOP_N)]
                           == len(WEIGHT_SCHEMES)]["Gene name"].tolist()
    print(f"\nReceptors in the top-{TOP_N} under EVERY weight scheme "
          f"(most robust candidates): {stable_top5 if stable_top5 else 'None — see summary table for partial overlaps'}")

    RANKED_OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    df.to_excel(RANKED_OUTPUT, index=False)
    summary.to_excel(SENSITIVITY_OUTPUT, index=False)

    print(f"\nSaved ranked table: {RANKED_OUTPUT}")
    print(f"Saved sensitivity summary: {SENSITIVITY_OUTPUT}")


if __name__ == "__main__":
    main()