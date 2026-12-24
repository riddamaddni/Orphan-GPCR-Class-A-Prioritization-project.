import os
import pandas as pd

# -- Paths -------------------------------------------------------------------
MASTER_XLSX    = "data/OGPP_master_spreadsheet.xlsx"
PLDDT_CSV      = "data/plddt_filter_results.csv"
POCKET_CSV     = "data/pocket_profile_table.csv"
STRUCTURES_DIR = "Structures"
DOGSITE_DIR    = "data/dogsitescorer_results"

# -- Quality thresholds ------------------------------------------------------
PLDDT_WARN     = 70
DRUG_SCORE_MIN = 0.5
VOLUME_MIN     = 50
VOLUME_MAX     = 10000


def check_file_exists(path, label):
    if not os.path.exists(path):
        print(f"  [FAIL] {label} not found: {path}")
        return False
    return True


def run_quality_check():
    print("=" * 60)
    print("OGPP PIPELINE QUALITY CHECK")
    print("=" * 60)
    print()

    issues = []
    warnings = []

    # -- 1. File existence ----------------------------------------------------
    print("1. Checking pipeline files...")
    all_files_ok = True
    for path, label in [
        (MASTER_XLSX, "Master spreadsheet"),
        (PLDDT_CSV,   "pLDDT filter results"),
        (POCKET_CSV,  "Pocket profile table"),
    ]:
        if not check_file_exists(path, label):
            all_files_ok = False

    if not all_files_ok:
        print("\nCannot continue -- missing required files.")
        return

    if not os.path.isdir(STRUCTURES_DIR):
        print(f"  [FAIL] Structures directory not found: {STRUCTURES_DIR}")
        return

    if not os.path.isdir(DOGSITE_DIR):
        print(f"  [FAIL] DoGSiteScorer results not found: {DOGSITE_DIR}")
        return

    print("  [OK] All pipeline files present")
    print()

    # -- Load data ------------------------------------------------------------
    master_df = pd.read_excel(MASTER_XLSX, engine="openpyxl")
    plddt_df  = pd.read_csv(PLDDT_CSV)
    pocket_df = pd.read_csv(POCKET_CSV)

    master_ids = set(master_df["UniProt accession ID"].astype(str).str.strip())
    plddt_ids  = set(plddt_df["UniProt_ID"].astype(str).str.strip())
    pocket_ids = set(pocket_df["UniProt_ID"].astype(str).str.strip())

    pdb_files = {f for f in os.listdir(STRUCTURES_DIR) if f.endswith(".pdb")}
    dogsite_folders = {
        f for f in os.listdir(DOGSITE_DIR)
        if os.path.isdir(os.path.join(DOGSITE_DIR, f))
    }

    # -- 2. Cross-reference IDs -----------------------------------------------
    print("2. Cross-referencing UniProt IDs across pipeline stages...")

    missing_from_plddt = master_ids - plddt_ids
    missing_from_pocket = plddt_ids - pocket_ids
    missing_from_dogsitescorer = plddt_ids - dogsite_folders

    if missing_from_plddt:
        issues.append(
            f"{len(missing_from_plddt)} IDs in master but not in pLDDT: "
            f"{sorted(missing_from_plddt)}"
        )
        print(f"  [FAIL] {len(missing_from_plddt)} IDs missing from pLDDT filter")

    if missing_from_pocket:
        issues.append(
            f"{len(missing_from_pocket)} IDs in pLDDT but not in pocket profile: "
            f"{sorted(missing_from_pocket)}"
        )
        print(f"  [FAIL] {len(missing_from_pocket)} IDs missing from pocket profile")

    if missing_from_dogsitescorer:
        issues.append(
            f"{len(missing_from_dogsitescorer)} IDs in pLDDT but not in DoGSiteScorer: "
            f"{sorted(missing_from_dogsitescorer)}"
        )
        print(f"  [FAIL] {len(missing_from_dogsitescorer)} IDs missing from DoGSiteScorer")

    if not any([missing_from_plddt, missing_from_pocket, missing_from_dogsitescorer]):
        print(f"  [OK] All {len(master_ids)} IDs consistent across pipeline")
    print()

    # -- 3. PDB file check ----------------------------------------------------
    print("3. Checking PDB structure files...")

    missing_pdbs = []
    empty_pdbs = []
    for _, row in plddt_df.iterrows():
        pdb_file = row["PDB_File"]
        pdb_path = os.path.join(STRUCTURES_DIR, pdb_file)
        if not os.path.exists(pdb_path):
            missing_pdbs.append(pdb_file)
        elif os.path.getsize(pdb_path) == 0:
            empty_pdbs.append(pdb_file)

    if missing_pdbs:
        issues.append(f"{len(missing_pdbs)} PDB files missing: {missing_pdbs}")
        print(f"  [FAIL] {len(missing_pdbs)} PDB files not found")
    if empty_pdbs:
        issues.append(f"{len(empty_pdbs)} PDB files are empty: {empty_pdbs}")
        print(f"  [FAIL] {len(empty_pdbs)} PDB files are empty (0 bytes)")
    if not missing_pdbs and not empty_pdbs:
        print(f"  [OK] All {len(plddt_df)} PDB files present and non-empty")
    print()

    # -- 4. DoGSiteScorer desc files ------------------------------------------
    print("4. Checking DoGSiteScorer desc files...")

    missing_desc = []
    empty_desc = []
    for uid in plddt_ids:
        folder = os.path.join(DOGSITE_DIR, uid)
        if not os.path.isdir(folder):
            missing_desc.append(uid)
            continue
        desc_files = [f for f in os.listdir(folder) if f.endswith("_desc.txt")]
        if not desc_files:
            missing_desc.append(uid)
        else:
            desc_path = os.path.join(folder, desc_files[0])
            if os.path.getsize(desc_path) == 0:
                empty_desc.append(uid)

    if missing_desc:
        issues.append(
            f"{len(missing_desc)} receptors missing desc files: {sorted(missing_desc)}"
        )
        print(f"  [FAIL] {len(missing_desc)} receptors missing _desc.txt")
    if empty_desc:
        issues.append(
            f"{len(empty_desc)} desc files are empty: {sorted(empty_desc)}"
        )
        print(f"  [FAIL] {len(empty_desc)} desc files are empty")
    if not missing_desc and not empty_desc:
        print(f"  [OK] All {len(plddt_ids)} receptors have desc files")
    print()

    # -- 5. pLDDT score validation --------------------------------------------
    print("5. Validating pLDDT scores...")

    plddt_nulls = plddt_df[plddt_df["Avg_TM_pLDDT"].isna()]
    plddt_low   = plddt_df[plddt_df["Avg_TM_pLDDT"] < PLDDT_WARN]
    plddt_oob   = plddt_df[
        (plddt_df["Avg_TM_pLDDT"] < 0) | (plddt_df["Avg_TM_pLDDT"] > 100)
    ]

    if len(plddt_nulls) > 0:
        issues.append(f"{len(plddt_nulls)} receptors have null pLDDT scores")
        print(f"  [FAIL] {len(plddt_nulls)} null pLDDT scores")
    if len(plddt_oob) > 0:
        issues.append(f"{len(plddt_oob)} pLDDT scores out of 0-100 range")
        print(f"  [FAIL] {len(plddt_oob)} pLDDT scores out of valid range")
    if len(plddt_low) > 0:
        for _, row in plddt_low.iterrows():
            warnings.append(
                f"{row['UniProt_ID']} has low pLDDT: {row['Avg_TM_pLDDT']}"
            )
        print(f"  [WARN] {len(plddt_low)} receptors below pLDDT {PLDDT_WARN}")
    if len(plddt_nulls) == 0 and len(plddt_oob) == 0 and len(plddt_low) == 0:
        print(f"  [OK] All pLDDT scores in valid range (>= {PLDDT_WARN})")
    print()

    # -- 6. Pocket profile validation -----------------------------------------
    print("6. Validating pocket profile metrics...")

    pp = pocket_df.copy()
    pp_valid = pp[pp["Modality"].isin([
        "Small molecule", "Peptide / Lipid",
        "Fragment / Allosteric probe", "Small molecule (borderline)",
    ])]
    pp_errors = pp[pp["Modality"].isin(["Parse error", "Missing data"])]

    if len(pp_errors) > 0:
        issues.append(
            f"{len(pp_errors)} receptors had parse errors: "
            f"{sorted(pp_errors['UniProt_ID'].tolist())}"
        )
        print(f"  [FAIL] {len(pp_errors)} receptors with parse/missing errors")

    vol_nulls = pp_valid[pp_valid["Volume_A3"].isna()]
    if len(vol_nulls) > 0:
        issues.append(f"{len(vol_nulls)} receptors have null volume")
        print(f"  [FAIL] {len(vol_nulls)} null volume values")

    vol_oob = pp_valid[
        (pp_valid["Volume_A3"] < VOLUME_MIN) | (pp_valid["Volume_A3"] > VOLUME_MAX)
    ]
    if len(vol_oob) > 0:
        for _, row in vol_oob.iterrows():
            warnings.append(
                f"{row['UniProt_ID']} unusual volume: {row['Volume_A3']} A^3"
            )
        print(f"  [WARN] {len(vol_oob)} volumes outside {VOLUME_MIN}-{VOLUME_MAX} A^3")

    ds_nulls = pp_valid[pp_valid["Drug_Score"].isna()]
    if len(ds_nulls) > 0:
        issues.append(f"{len(ds_nulls)} receptors have null drug scores")
        print(f"  [FAIL] {len(ds_nulls)} null drug scores")

    if len(pp_errors) == 0 and len(vol_nulls) == 0 and len(ds_nulls) == 0 and len(vol_oob) == 0:
        print(f"  [OK] All {len(pp_valid)} pocket profiles valid")
    print()

    # -- 7. Modality distribution ---------------------------------------------
    print("7. Modality distribution:")
    modality_counts = pp["Modality"].value_counts()
    for mod, count in modality_counts.items():
        print(f"     {mod:30s} : {count}")
    print()

    # -- 8. Drug score ranking ------------------------------------------------
    print("8. Top 5 by Drug Score:")
    ranked = pp_valid.sort_values("Drug_Score", ascending=False)
    for i, (_, row) in enumerate(ranked.head(5).iterrows(), 1):
        print(
            f"     {i}. {row['UniProt_ID']}  "
            f"DrugScore={row['Drug_Score']:.4f}  "
            f"Vol={row['Volume_A3']:.0f} A^3  "
            f"{row['Modality']}"
        )
    print()

    # -- Final report ---------------------------------------------------------
    print("=" * 60)
    print("QUALITY CHECK SUMMARY")
    print("=" * 60)
    print(f"Total receptors in pipeline : {len(master_ids)}")
    print(f"PDB files                   : {len(pdb_files)}")
    print(f"pLDDT-filtered              : {len(plddt_ids)}")
    print(f"DoGSiteScorer results       : {len(dogsite_folders)}")
    print(f"Pocket profiles generated   : {len(pocket_ids)}")
    print("-" * 60)
    print(f"Issues  (must fix)          : {len(issues)}")
    print(f"Warnings (review)           : {len(warnings)}")
    print("-" * 60)

    if issues:
        print("\nISSUES:")
        for i, issue in enumerate(issues, 1):
            print(f"  {i}. {issue}")

    if warnings:
        print("\nWARNINGS:")
        for i, w in enumerate(warnings, 1):
            print(f"  {i}. {w}")

    if not issues and not warnings:
        print("\nAll checks passed. Pipeline data is consistent and complete.")


if __name__ == "__main__":
    run_quality_check()
