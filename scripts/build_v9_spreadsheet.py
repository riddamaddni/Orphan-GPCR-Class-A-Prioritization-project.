"""
OGPP — Build v9 Master Spreadsheet (Consistent, Disease-Filtered)
------------------------------------------------------------------
WHAT THIS DOES:
1. Reads the v8 multi-sheet workbook (individual score sheets are correct,
   but the Composite sheet was built from old unfiltered Dn values).
2. Merges Ps, Dn (06b disease-filtered), Es, Ga (14b disease-filtered),
   Nv_adj from the individual sheets.
3. Recomputes all 6 composite weight schemes from the correct values.
4. Ranks receptors and runs sensitivity analysis.
5. Writes OGPP_master_spreadsheet_v9.xlsx with 7 sheets.

Input:  data/OGPP_master_spreadsheet_v8.xlsx  (multi-sheet, individual sheets correct)
Output: data/OGPP_master_spreadsheet_v9.xlsx
"""

import pandas as pd
from pathlib import Path

PROJECT_ROOT = Path(r"C:\Users\haroo\OneDrive\Desktop\OGPP")
DATA_DIR = PROJECT_ROOT / "data"

INPUT_FILE = DATA_DIR / "OGPP_master_spreadsheet_v8.xlsx"
OUTPUT_FILE = DATA_DIR / "OGPP_master_spreadsheet_v9.xlsx"

WEIGHT_SCHEMES = {
    "Base (equal)":         (0.20, 0.20, 0.20, 0.20, 0.20),
    "Disease-focused":      (0.15, 0.40, 0.15, 0.15, 0.15),
    "Structure-focused":    (0.40, 0.15, 0.15, 0.15, 0.15),
    "Novelty-focused":      (0.15, 0.15, 0.15, 0.40, 0.15),
    "Genetic-focused":      (0.15, 0.15, 0.15, 0.15, 0.40),
    "Expression-focused":   (0.15, 0.15, 0.40, 0.15, 0.15),
}

TOP_N = 5


def main():
    sheets = pd.read_excel(INPUT_FILE, sheet_name=None)
    print("Read %d sheets from %s" % (len(sheets), INPUT_FILE.name))

    ps = sheets["Pocket_score"][["UniProt accession ID", "GPCR_ID", "Gene name",
                                  "Ps_Drug_Score", "Modality", "pLDDT_Flag",
                                  "Avg_TM_pLDDT", "TM residue range",
                                  "Volume_A3", "Depth_A", "Hydrophobicity"]].copy()

    dn = sheets["Disease_neighbourhood"][["UniProt accession ID",
                                           "Partners_score700", "Dn_raw_score",
                                           "Dn_score700", "Network_silent"]].copy()
    dn = dn.rename(columns={"Dn_score700": "Dn_score_700"})

    es = sheets["Expression_score"][["UniProt accession ID",
                                      "Expression_Breadth", "Tissue_Flag", "Es"]].copy()

    ga = sheets["Genetic_association_score"][["UniProt accession ID",
                                               "OT_disease_count", "OT_top_disease_1",
                                               "OT_top_disease_2", "OT_top_disease_3",
                                               "Ga_raw_score", "Ga", "Ga_flag"]].copy()

    nv = sheets["Novelty_score"][["UniProt accession ID", "PubMed count",
                                   "Novelty tier", "Nv_log_raw", "Nv",
                                   "Best_Non_Self_Hit", "Identity_Pct", "Band",
                                   "Paralogy_Tier", "Paralogy_Penalty",
                                   "Nv_raw_adj", "Nv_adj"]].copy()

    master = ps.merge(dn, on="UniProt accession ID", how="left")
    master = master.merge(es, on="UniProt accession ID", how="left")
    master = master.merge(ga, on="UniProt accession ID", how="left")
    master = master.merge(nv, on="UniProt accession ID", how="left")

    master.insert(0, "S.no", range(1, len(master) + 1))

    required = ["Ps_Drug_Score", "Dn_score_700", "Es", "Ga", "Nv_adj"]
    for c in required:
        assert c in master.columns, "Missing column: %s" % c
        nulls = master[c].isna().sum()
        if nulls > 0:
            print("WARNING: %d nulls in %s" % (nulls, c))

    print("\n--- Score ranges (should all be 0-1) ---")
    for c in required:
        vals = pd.to_numeric(master[c], errors="coerce")
        print("  %s: min=%.4f max=%.4f" % (c, vals.min(), vals.max()))

    for name, (w_ps, w_dn, w_es, w_nv, w_ga) in WEIGHT_SCHEMES.items():
        total = round(w_ps + w_dn + w_es + w_nv + w_ga, 4)
        assert total == 1.0, "Weight scheme '%s' sums to %s" % (name, total)
        col = "Composite_%s" % name.split(" ")[0]
        master[col] = (
            w_ps * master["Ps_Drug_Score"]
            + w_dn * master["Dn_score_700"]
            + w_es * master["Es"]
            + w_nv * master["Nv_adj"]
            + w_ga * master["Ga"]
        ).round(4)

    master = master.sort_values("Composite_Base", ascending=False).reset_index(drop=True)
    master.insert(0, "Rank", range(1, len(master) + 1))

    print("\n--- Composite ranking (Base/equal weights, disease-filtered Dn + Ga) ---")
    disp = ["Rank", "Gene name", "Ps_Drug_Score", "Dn_score_700", "Es", "Nv_adj", "Ga", "Composite_Base"]
    print(master[disp].to_string(index=False))

    top_sets = {}
    for name in WEIGHT_SCHEMES:
        col = "Composite_%s" % name.split(" ")[0]
        top_genes = master.sort_values(col, ascending=False).head(TOP_N)["Gene name"].tolist()
        top_sets[name] = set(top_genes)

    sens_rows = []
    for gene in master["Gene name"].tolist():
        appearances = [n for n, s in top_sets.items() if gene in s]
        if appearances:
            sens_rows.append({
                "Gene name": gene,
                "Times in top-%d" % TOP_N: len(appearances),
                "Schemes": ", ".join(appearances),
            })
    sens = pd.DataFrame(sens_rows).sort_values(
        "Times in top-%d" % TOP_N, ascending=False
    ).reset_index(drop=True)

    print("\n--- Sensitivity analysis: appearances in top-%d across %d schemes ---" % (TOP_N, len(WEIGHT_SCHEMES)))
    print(sens.to_string(index=False))

    stable = sens[sens["Times in top-%d" % TOP_N] == len(WEIGHT_SCHEMES)]["Gene name"].tolist()
    print("\nStable top-%d under EVERY scheme: %s" % (TOP_N, stable if stable else "None"))

    out_cols_ranked = ["Rank", "S.no", "GPCR_ID", "Gene name",
                       "Ps_Drug_Score", "Modality", "pLDDT_Flag", "Avg_TM_pLDDT",
                       "TM residue range", "Volume_A3", "Depth_A", "Hydrophobicity",
                       "Partners_score700", "Dn_raw_score", "Dn_score_700", "Network_silent",
                       "Expression_Breadth", "Tissue_Flag", "Es",
                       "OT_disease_count", "OT_top_disease_1", "OT_top_disease_2", "OT_top_disease_3",
                       "Ga_raw_score", "Ga", "Ga_flag",
                       "PubMed count", "Novelty tier", "Nv_log_raw", "Nv",
                       "Best_Non_Self_Hit", "Identity_Pct", "Band",
                       "Paralogy_Tier", "Paralogy_Penalty", "Nv_raw_adj", "Nv_adj",
                       "Composite_Base", "Composite_Disease-focused",
                       "Composite_Structure-focused", "Composite_Novelty-focused",
                       "Composite_Genetic-focused", "Composite_Expression-focused"]
    master_ordered = master[[c for c in out_cols_ranked if c in master.columns]]

    with pd.ExcelWriter(OUTPUT_FILE, engine="openpyxl") as writer:
        master_ordered.to_excel(writer, sheet_name="Ranked_table", index=False)

        ps_out = master[["S.no", "UniProt accession ID", "GPCR_ID", "Gene name",
                         "Ps_Drug_Score", "Modality", "pLDDT_Flag", "Avg_TM_pLDDT",
                         "TM residue range", "Volume_A3", "Depth_A", "Hydrophobicity"]]
        ps_out.to_excel(writer, sheet_name="Pocket_score", index=False)

        dn_out = master[["S.no", "UniProt accession ID", "GPCR_ID", "Gene name",
                         "Partners_score700", "Dn_raw_score", "Dn_score_700", "Network_silent"]]
        dn_out.to_excel(writer, sheet_name="Disease_neighbourhood", index=False)

        es_out = master[["S.no", "UniProt accession ID", "GPCR_ID", "Gene name",
                         "Expression_Breadth", "Tissue_Flag", "Es"]]
        es_out.to_excel(writer, sheet_name="Expression_score", index=False)

        ga_out = master[["S.no", "UniProt accession ID", "GPCR_ID", "Gene name",
                         "OT_disease_count", "OT_top_disease_1", "OT_top_disease_2",
                         "OT_top_disease_3", "Ga_raw_score", "Ga", "Ga_flag"]]
        ga_out.to_excel(writer, sheet_name="Genetic_association_score", index=False)

        nv_out = master[["S.no", "UniProt accession ID", "GPCR_ID", "Gene name",
                         "PubMed count", "Novelty tier", "Nv_log_raw", "Nv",
                         "Best_Non_Self_Hit", "Identity_Pct", "Band",
                         "Paralogy_Tier", "Paralogy_Penalty", "Nv_raw_adj", "Nv_adj"]]
        nv_out.to_excel(writer, sheet_name="Novelty_score", index=False)

        comp_out = master[["Rank", "UniProt accession ID", "GPCR_ID", "Gene name",
                           "Composite_Base", "Composite_Disease-focused",
                           "Composite_Structure-focused", "Composite_Novelty-focused",
                           "Composite_Genetic-focused", "Composite_Expression-focused"]]
        comp_out.to_excel(writer, sheet_name="Composite_score", index=False)

        sens.to_excel(writer, sheet_name="Sensitivity_analysis", index=False)

    print("\nSaved: %s" % OUTPUT_FILE)
    print("Sheets: Ranked_table, Pocket_score, Disease_neighbourhood, Expression_score, "
          "Genetic_association_score, Novelty_score, Composite_score, Sensitivity_analysis")


if __name__ == "__main__":
    main()
