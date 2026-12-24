import pandas as pd
import os

# ── Paths ──────────────────────────────────────────────────────────────────────
MASTER_V1   = "data/OGPP_master_spreadsheet.xlsx"
POCKET_CSV  = "data/pocket_profile_table.csv"
PLDDT_CSV   = "data/plddt_filter_results.csv"
OUTPUT_V3   = "data/OGPP_master_spreadsheet_v3.xlsx"

def merge_spreadsheet():
    # ── Load all sources ───────────────────────────────────────────────────────
    if not os.path.exists(MASTER_V1):
        print(f"ERROR: {MASTER_V1} not found")
        print("Make sure you have the master spreadsheet in data/")
        return

    master = pd.read_excel(MASTER_V1, engine='openpyxl')
    pocket = pd.read_csv(POCKET_CSV)
    plddt  = pd.read_csv(PLDDT_CSV)

    print(f"Master spreadsheet rows  : {len(master)}")
    print(f"Pocket profile rows      : {len(pocket)}")
    print(f"pLDDT results rows       : {len(plddt)}")

    master_col = "UniProt accession ID"

    # ── Verify master column exists ────────────────────────────────────────────
    if master_col not in master.columns:
        print(f"\nERROR: Column '{master_col}' not found in master spreadsheet")
        print(f"Columns found: {list(master.columns)}")
        return

    # ── Merge pLDDT results ────────────────────────────────────────────────────
    plddt_merge = plddt[[
        "UniProt_ID", "Avg_TM_pLDDT", "Flag"
    ]].rename(columns={
        "UniProt_ID"   : master_col,
        "Flag"         : "pLDDT_Flag"
    })
    master = pd.merge(master, plddt_merge, on=master_col, how="left")
    print(f"\npLDDT columns merged     : Avg_TM_pLDDT, pLDDT_Flag")

    # ── Merge pocket data ──────────────────────────────────────────────────────
    pocket_merge = pocket[[
        "UniProt_ID", "Volume_A3", "Depth_A",
        "Hydrophobicity", "Drug_Score", "Modality"
    ]].rename(columns={
        "UniProt_ID"  : master_col,
        "Drug_Score"  : "Ps_Drug_Score"
    })
    master = pd.merge(master, pocket_merge, on=master_col, how="left")
    print(f"Pocket columns merged    : Volume_A3, Depth_A, "
          f"Hydrophobicity, Ps_Drug_Score, Modality")

    # ── Sort by Drug Score descending ──────────────────────────────────────────
    master = master.sort_values("Ps_Drug_Score", ascending=False)
    master = master.reset_index(drop=True)

    # ── Save v3 ────────────────────────────────────────────────────────────────
    master.to_excel(OUTPUT_V3, index=False, engine='openpyxl')

    # ── Summary ────────────────────────────────────────────────────────────────
    print(f"\n{'-'*55}")
    print(f"MASTER SPREADSHEET v3 SUMMARY")
    print(f"{'-'*55}")
    print(f"Total receptors          : {len(master)}")
    print(f"Total columns            : {len(master.columns)}")
    print(f"Columns: {list(master.columns)}")

    print(f"\nTop 5 by Ps_Drug_Score:")
    top5 = master.head(5)
    for _, row in top5.iterrows():
        print(f"  {row[master_col]:10s} | "
              f"DrugScore: {row['Ps_Drug_Score']:.4f} | "
              f"pLDDT: {row['Avg_TM_pLDDT']} | "
              f"Modality: {row['Modality']}")

    print(f"\n{'-'*55}")
    print(f"Saved: {OUTPUT_V3}")
    print(f"{'-'*55}")

if __name__ == "__main__":
    merge_spreadsheet()