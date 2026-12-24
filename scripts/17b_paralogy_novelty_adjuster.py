"""
OGPP — Script 06e: Paralogy-Adjusted Novelty (Nv_adj) Normalizer
------------------------------------------------------------------
WHAT THIS SCRIPT DOES (step by step):

1. Reads the master spreadsheet (must already have Nv, and the
   paralogy/BLAST columns: Best_Non_Self_Hit, Identity_Pct, Band).

2. For each receptor, looks at its Best_Non_Self_Hit gene and asks:
   "does this paralog itself have known pharmacology, or is it also
   an orphan?" Three possible answers, three tiers:

     TIER 1 — CHARACTERIZED_PARALOG_HITS
         The paralog has a confirmed ligand / established function
         (e.g. MRGPRX3's best hit is MRGPRX1, which has a known
         ligand). Function is plausibly inferable by homology, so
         novelty is penalized the most.

     TIER 2 — EMERGING_PHARMACOLOGY_HITS
         The paralog is still technically orphan, but has candidate
         ligands / emerging functional leads in the literature (not
         a confirmed deorphanization). Partial novelty penalty —
         half the weight of Tier 1 — because there's *some* erosion
         of "blank slate" status, but nowhere near as much as a
         fully characterized paralog.

     TIER 3 — everything else (Isolated, Clustered-Orphan i.e. both
         receptors in the pair are orphan, or no meaningful hit)
         No penalty. Low PubMed count genuinely means unexplored.

3. Converts each hit's Band (Strong/Moderate/Below-threshold) into a
   base weight, scales it by Identity_Pct and by the tier multiplier
   (1.0 for Tier 1, 0.5 for Tier 2, 0 for Tier 3), and caps the
   result so novelty is never wiped out entirely (max penalty 0.9).

4. Applies the penalty to Nv: Nv_raw_adj = Nv * (1 - penalty)

5. Min-max renormalizes Nv_raw_adj across all 21 receptors into
   Nv_adj, so it stays on a comparable 0-1 scale to your other
   composite components (Ps, Dn, Es, Ga).

6. Writes everything to a new spreadsheet version, keeping the
   original Nv column untouched alongside the new Nv_adj — so you
   can compare both and justify whichever you use in Week 5 scoring.

Formula:
    base_weight(Band):  Strong -> 0.50 | Moderate -> 0.25 | else -> 0.0
    tier_multiplier:     Tier 1 -> 1.0 | Tier 2 -> 0.5 | Tier 3 -> 0.0
    penalty = base_weight * (Identity_Pct / 100) * tier_multiplier
    Nv_raw_adj = Nv * (1 - penalty)
    Nv_adj = min-max normalize(Nv_raw_adj) across all receptors

IMPORTANT: The two gene sets below are your calls to make, not a
database lookup — I am not verifying pharmacology status against
IUPHAR/GPCRdb myself. They're labeled by what each hit IS (a best
BLAST hit gene symbol), not by an assumed orphan/non-orphan status,
so you can correct them without the variable name itself implying
a conclusion. Edit freely; nothing else in the script needs to
change.

Input:  data/OGPP_master_spreadsheet_v7.xlsx
Output: data/OGPP_master_spreadsheet_v8.xlsx
"""

import pandas as pd
from pathlib import Path

# ---------------------------------------------------------------
# CONFIG — adjust paths if your project structure differs
# ---------------------------------------------------------------
PROJECT_ROOT = Path(r"C:\Users\haroo\OneDrive\Desktop\OGPP")
DATA_DIR = PROJECT_ROOT / "data"

INPUT_FILE = DATA_DIR / "OGPP_master_spreadsheet_v7.xlsx"
OUTPUT_FILE = DATA_DIR / "OGPP_master_spreadsheet_v8.xlsx"

NV_COL = "Nv"
BEST_HIT_COL = "Best_Non_Self_Hit"
IDENTITY_COL = "Identity_Pct"
BAND_COL = "Band"

PENALTY_COL = "Paralogy_Penalty"
TIER_COL = "Paralogy_Tier"
NV_RAW_ADJ_COL = "Nv_raw_adj"
NV_ADJ_COL = "Nv_adj"

# ---------------------------------------------------------------
# EDIT THESE SETS — plain lists of Best_Non_Self_Hit gene symbols,
# grouped by what you've confirmed about THAT hit gene's own
# pharmacology status. Match the spelling used in your spreadsheet
# (matching is case-insensitive).
# ---------------------------------------------------------------

# Hit genes with a CONFIRMED ligand / established function.
CHARACTERIZED_PARALOG_HITS = {
    "MRGX1",   # MRGPRX1 — confirmed ligand (BAM8-22, chloroquine)
    "MTR1A",   # MTNR1A — melatonin receptor, confirmed ligand
    "LPAR6",   # lysophosphatidic acid receptor, confirmed ligand
    "LPAR4",   # lysophosphatidic acid receptor, confirmed ligand
    "V2R",     # vasopressin receptor 2, confirmed ligand
    "GALR1",   # galanin receptor 1, confirmed ligand
    "PAR2",    # protease-activated receptor 2, confirmed ligand
    "P2RY6",   # purinergic receptor, confirmed ligand
    "MRGRD",   # MRGPRD, confirmed ligand (beta-alanine)
    "5HT1A",   # serotonin receptor 1A, confirmed ligand
    "5HT5A",   # serotonin receptor 5A, confirmed ligand
    "ACM4",    # muscarinic acetylcholine receptor M4, confirmed ligand
    "LT4R1",   # leukotriene B4 receptor, confirmed ligand
    "ADA1A",   # alpha-1A adrenergic receptor, confirmed ligand
}

# Hit genes that are still orphan, but with emerging / candidate
# pharmacology reported in the literature (not a confirmed
# deorphanization) — confirmed by student review, Aug 2026.
EMERGING_PHARMACOLOGY_HITS = {
    "GP162",   # GPR162 — orphan, emerging pharmacology
    "GPR63",   # orphan, emerging pharmacology
    "GPR61",   # orphan, emerging pharmacology
}


def classify_tier(hit_gene_upper: str) -> str:
    if hit_gene_upper in CHARACTERIZED_PARALOG_HITS:
        return "Tier 1 — characterized paralog"
    if hit_gene_upper in EMERGING_PHARMACOLOGY_HITS:
        return "Tier 2 — emerging pharmacology"
    return "Tier 3 — no penalty"


def tier_multiplier(tier: str) -> float:
    if tier.startswith("Tier 1"):
        return 1.0
    if tier.startswith("Tier 2"):
        return 0.5
    return 0.0


def base_weight(band: str) -> float:
    if not isinstance(band, str):
        return 0.0
    band = band.strip().lower()
    if band == "strong":
        return 0.50
    if band == "moderate":
        return 0.25
    return 0.0  # Below-threshold or anything else


def compute_paralogy_adjustment(df: pd.DataFrame) -> pd.DataFrame:
    required = [NV_COL, BEST_HIT_COL, IDENTITY_COL, BAND_COL]
    missing = [c for c in required if c not in df.columns]
    if missing:
        raise KeyError(
            f"Missing required column(s): {missing}. "
            f"Run the Es and Nv scripts first, and make sure the "
            f"paralogy/BLAST columns are already merged in."
        )

    identity = pd.to_numeric(df[IDENTITY_COL], errors="coerce").fillna(0)
    hit_gene_upper = df[BEST_HIT_COL].astype(str).str.strip().str.upper()

    tiers = hit_gene_upper.apply(classify_tier)
    tier_mult = tiers.apply(tier_multiplier)
    band_weight = df[BAND_COL].apply(base_weight)

    penalty = (band_weight * (identity / 100.0) * tier_mult).clip(0, 0.9)

    df[TIER_COL] = tiers
    df[PENALTY_COL] = penalty.round(4)

    nv = pd.to_numeric(df[NV_COL], errors="coerce")
    df[NV_RAW_ADJ_COL] = (nv * (1 - penalty)).round(4)

    min_v = df[NV_RAW_ADJ_COL].min()
    max_v = df[NV_RAW_ADJ_COL].max()
    if max_v == min_v:
        df[NV_ADJ_COL] = 1.0
    else:
        df[NV_ADJ_COL] = ((df[NV_RAW_ADJ_COL] - min_v) / (max_v - min_v)).round(4)

    return df


def main():
    if not INPUT_FILE.exists():
        raise FileNotFoundError(
            f"Input file not found: {INPUT_FILE}\n"
            f"Edit INPUT_FILE at the top of this script to point at your "
            f"current master spreadsheet version (must already have Nv "
            f"and the paralogy/BLAST columns merged in)."
        )

    print(f"Reading: {INPUT_FILE}")
    df = pd.read_excel(INPUT_FILE)

    df = compute_paralogy_adjustment(df)

    print("\n--- Paralogy-adjusted Novelty summary ---")
    cols = ["Gene name", NV_COL, BEST_HIT_COL, IDENTITY_COL, BAND_COL,
            TIER_COL, PENALTY_COL, NV_ADJ_COL]
    print(df[cols].sort_values(NV_ADJ_COL, ascending=False).to_string(index=False))

    for tier_label in ["Tier 1 — characterized paralog",
                        "Tier 2 — emerging pharmacology"]:
        subset = df[df[TIER_COL] == tier_label]
        if not subset.empty:
            print(f"\n{tier_label} — {len(subset)} receptor(s):")
            print(subset[["Gene name", BEST_HIT_COL, IDENTITY_COL,
                           BAND_COL, PENALTY_COL]].to_string(index=False))

    OUTPUT_FILE.parent.mkdir(parents=True, exist_ok=True)
    df.to_excel(OUTPUT_FILE, index=False)
    print(f"\nSaved: {OUTPUT_FILE}")
    print(f"Rows: {len(df)} | Columns: {len(df.columns)}")
    print("\nNOTE: Both Nv (original) and Nv_adj (paralogy-aware) are now "
          "in the spreadsheet. Decide which one feeds the Week 5 composite "
          "score and state that choice explicitly in your Methods section.")


if __name__ == "__main__":
    main()