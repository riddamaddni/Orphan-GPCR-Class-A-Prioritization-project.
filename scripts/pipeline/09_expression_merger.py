"""
OGPP - Script 06b: Expression Breadth + Tissue Flag Merger
------------------------------------------------------------
Reads:
    data/gtex_expression_raw.csv        (filtered GTEx median TPM, from bulk .gct file)
    data/OGPP_master_spreadsheet_v3.xlsx (current master spreadsheet)

Computes:
    Expression_Breadth  = number of tissues with median TPM > 1
    Tissue_Flag          = CNS / Gut / Immune / Ubiquitous / Restricted

Writes:
    data/OGPP_master_spreadsheet_v4.xlsx

Run from the project root with the venv activated:
    python scripts\pipeline\09_expression_merger.py
"""

import pandas as pd
import sys
from pathlib import Path

# ---------------------------------------------------------------
# CONFIG - adjust paths/thresholds here if your setup differs
# ---------------------------------------------------------------
PROJECT_ROOT = Path(__file__).resolve().parents[2]
GTEX_RAW_PATH = PROJECT_ROOT / "data" / "gtex_expression_raw.csv"
MASTER_V3_PATH = PROJECT_ROOT / "data" / "OGPP_master_spreadsheet_v3.xlsx"
MASTER_V4_PATH = PROJECT_ROOT / "data" / "OGPP_master_spreadsheet_v4.xlsx"

TPM_BREADTH_THRESHOLD = 1.0   # tissue counts toward "breadth" if TPM > this
CNS_TPM_THRESHOLD = 5.0       # brain tissue TPM above this -> CNS flag

# Tissue name keywords (GTEx column names typically look like
# "Brain_Cortex", "Colon_Sigmoid", "Whole_Blood", etc. - adjust if your
# bulk file uses different column naming.)
CNS_KEYWORDS = ["Brain", "Nerve", "Pituitary"]
GUT_KEYWORDS = ["Colon", "Small_Intestine", "Esophagus", "Stomach"]
IMMUNE_KEYWORDS = ["Blood", "Spleen"]

# Gene symbol column name in each file - adjust if yours differs
GTEX_GENE_COL = "Description"      # from the .gct file (gene symbol column)
MASTER_GENE_COL = "Gene name"      # from your v3 spreadsheet


def load_inputs():
    if not GTEX_RAW_PATH.exists():
        sys.exit(f"ERROR: {GTEX_RAW_PATH} not found. Run the GTEx processor step first.")
    if not MASTER_V3_PATH.exists():
        sys.exit(f"ERROR: {MASTER_V3_PATH} not found.")

    gtex = pd.read_csv(GTEX_RAW_PATH)
    master = pd.read_excel(MASTER_V3_PATH)
    master.columns = master.columns.str.strip()
    for col in master.select_dtypes(include=["object", "string"]).columns:
        master[col] = master[col].astype(str).str.replace("\xa0", "", regex=False).str.strip()
    return gtex, master


def identify_tissue_columns(gtex_df):
    """Everything except gene_id / Description / Name-type columns is a tissue TPM column."""
    non_tissue_cols = {GTEX_GENE_COL, "gene_id", "Name", "id"}
    tissue_cols = [c for c in gtex_df.columns if c not in non_tissue_cols]
    if not tissue_cols:
        sys.exit("ERROR: No tissue columns detected in gtex_expression_raw.csv. "
                  "Check GTEX_GENE_COL / column names against your actual file.")
    return tissue_cols


def compute_breadth_and_flags(gtex_df, tissue_cols):
    records = []
    for _, row in gtex_df.iterrows():
        gene = row[GTEX_GENE_COL]
        tpm_values = row[tissue_cols].astype(float)

        breadth = int((tpm_values > TPM_BREADTH_THRESHOLD).sum())

        # Determine tissue flag by checking category-specific max TPM
        def max_tpm_for(keywords):
            cols = [c for c in tissue_cols if any(k.lower() in c.lower() for k in keywords)]
            return tpm_values[cols].max() if cols else 0.0

        cns_max = max_tpm_for(CNS_KEYWORDS)
        gut_max = max_tpm_for(GUT_KEYWORDS)
        immune_max = max_tpm_for(IMMUNE_KEYWORDS)

        if cns_max > CNS_TPM_THRESHOLD:
            flag = "CNS"
        elif gut_max > TPM_BREADTH_THRESHOLD:
            flag = "Gut"
        elif immune_max > TPM_BREADTH_THRESHOLD:
            flag = "Immune"
        elif breadth >= len(tissue_cols) * 0.75:
            flag = "Ubiquitous"
        else:
            flag = "Restricted"

        records.append({
            MASTER_GENE_COL: gene,
            "Expression_Breadth": breadth,
            "Tissue_Flag": flag,
        })

    return pd.DataFrame(records)


def merge_and_save(master_df, expression_df):
    merged = master_df.merge(expression_df, on=MASTER_GENE_COL, how="left")

    missing = merged[merged["Expression_Breadth"].isna()][MASTER_GENE_COL].tolist()
    if missing:
        print(f"WARNING: {len(missing)} gene(s) had no GTEx match and were left blank:")
        for g in missing:
            print(f"   - {g}")
        print("   Check symbol spelling/aliases against GeneCards or NCBI Gene.")

    merged.to_excel(MASTER_V4_PATH, index=False)
    print(f"\nSaved: {MASTER_V4_PATH}")
    print(f"Rows: {len(merged)} | Columns: {len(merged.columns)}")


def main():
    gtex, master = load_inputs()
    tissue_cols = identify_tissue_columns(gtex)
    print(f"Detected {len(tissue_cols)} tissue columns in GTEx file.")

    expression_df = compute_breadth_and_flags(gtex, tissue_cols)
    merge_and_save(master, expression_df)


if __name__ == "__main__":
    main()