"""
OGPP - Full Dataset Quality Check (v7 master spreadsheet)
----------------------------------------------------------
Audits the entire OGPP pipeline end-to-end:

  1. File & directory existence
  2. Master spreadsheet v7 structure and completeness
  3. Cross-referencing UniProt IDs across all data sources
  4. PDB structure files
  5. DoGSiteScorer descriptor files
  6. pLDDT score validation
  7. Pocket profile metrics
  8. Expression breadth & tissue flags
  9. BLAST paralog classification
 10. Genetic association (Ga) scores
 11. Network / disease (Dn) scores & STRING partners
 12. Value-range checks on all normalised scores
 13. Cross-column consistency flags
 14. Summary statistics & leaderboard

Reads:
    data/OGPP_master_spreadsheet_v7.xlsx
    data/plddt_filter_results.csv
    data/pocket_profile_table.csv
    data/gtex_expression_raw.csv
    data/genetic_association_scores.csv
    data/network_disease_scores.csv
    data/blast/paralog_classification.csv
    data/blast/best_hit_summary.csv
    data/silent_receptor_crosscheck.csv
    Structures/  (PDB files)
    data/dogsitescorer_results/

Run:
    py -3.11 scripts/pipeline/16_quality_check_full.py
"""

import os
import sys
from pathlib import Path

import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parents[2]
DATA = PROJECT_ROOT / "data"

MASTER_XLSX = DATA / "OGPP_master_spreadsheet_v7.xlsx"

PLDDT_CSV   = DATA / "plddt_filter_results.csv"
POCKET_CSV  = DATA / "pocket_profile_table.csv"
GTEX_CSV    = DATA / "gtex_expression_raw.csv"
GA_CSV      = DATA / "genetic_association_scores.csv"
DN_CSV      = DATA / "network_disease_scores.csv"
PARALOG_CSV = DATA / "blast" / "paralog_classification.csv"
BLAST_CSV   = DATA / "blast" / "best_hit_summary.csv"
SILENT_CSV  = DATA / "silent_receptor_crosscheck.csv"

STRUCTURES_DIR = DATA.parent / "Structures"
DOGSITE_DIR    = DATA / "dogsitescorer_results"

MASTER_KEY = "UniProt accession ID"

PLDDT_WARN      = 70
VOLUME_MIN      = 50
VOLUME_MAX      = 10000
DRUG_SCORE_MIN  = 0.0


def section(n, title):
    print(f"\n{'=' * 65}")
    print(f"  {n}. {title}")
    print(f"{'=' * 65}")


def check_file(path, label):
    if not Path(path).exists():
        print(f"  [FAIL] Missing: {label} -> {path}")
        return False
    return True


def run_quality_check():
    issues   = []
    warnings = []

    def fail(msg):
        issues.append(msg)
        print(f"  [FAIL] {msg}")

    def warn(msg):
        warnings.append(msg)
        print(f"  [WARN] {msg}")

    def ok(msg):
        print(f"  [OK]   {msg}")

    print("=" * 65)
    print("   OGPP FULL DATASET QUALITY CHECK  (v7)")
    print("=" * 65)

    # ------------------------------------------------------------------
    # 1. File & directory existence
    # ------------------------------------------------------------------
    section(1, "File & Directory Existence")
    required_files = [
        (MASTER_XLSX, "Master spreadsheet v7"),
        (PLDDT_CSV,   "pLDDT filter results"),
        (POCKET_CSV,  "Pocket profile table"),
        (GTEX_CSV,    "GTEx expression raw"),
        (GA_CSV,      "Genetic association scores"),
        (DN_CSV,      "Network / disease scores"),
        (PARALOG_CSV, "Paralog classification"),
        (SILENT_CSV,  "Silent receptor crosscheck"),
    ]
    all_files_ok = True
    for path, label in required_files:
        if not check_file(path, label):
            all_files_ok = False
    if not Path(STRUCTURES_DIR).is_dir():
        fail(f"Structures directory missing: {STRUCTURES_DIR}")
        all_files_ok = False
    if not Path(DOGSITE_DIR).is_dir():
        fail(f"DoGSiteScorer directory missing: {DOGSITE_DIR}")
        all_files_ok = False
    if all_files_ok:
        ok("All required files and directories present")

    # ------------------------------------------------------------------
    # 2. Load master spreadsheet
    # ------------------------------------------------------------------
    section(2, "Master Spreadsheet v7 Structure")
    master = pd.read_excel(MASTER_XLSX)
    master.columns = master.columns.str.strip()
    n_rows, n_cols = master.shape
    print(f"  Rows: {n_rows}  |  Columns: {n_cols}")

    if MASTER_KEY not in master.columns:
        fail(f"Key column '{MASTER_KEY}' missing from master")
        print("  Cannot continue.")
        return

    dupes = master[MASTER_KEY].duplicated().sum()
    if dupes > 0:
        fail(f"{dupes} duplicate UniProt IDs in master")
    else:
        ok("No duplicate UniProt IDs")

    nulls_per_col = master.isnull().sum()
    null_cols = nulls_per_col[nulls_per_col > 0]
    if len(null_cols) > 0:
        print("\n  Null counts per column:")
        for col, cnt in null_cols.items():
            pct = cnt / n_rows * 100
            print(f"    {col:30s}  {cnt:>3} null  ({pct:5.1f}%)")
    else:
        ok("No null values in any column")

    master_ids = set(master[MASTER_KEY].astype(str).str.strip())
    print(f"\n  Unique receptor IDs: {len(master_ids)}")

    # ------------------------------------------------------------------
    # 3. Cross-referencing IDs across data sources
    # ------------------------------------------------------------------
    section(3, "Cross-Referencing UniProt IDs")

    def load_ids(csv_path, col="UniProt_ID"):
        if not Path(csv_path).exists():
            return None
        df = pd.read_csv(csv_path)
        if col not in df.columns:
            col = "UniProt accession ID"
        if col not in df.columns:
            warn(f"Neither 'UniProt_ID' nor 'UniProt accession ID' found in {Path(csv_path).name}")
            return None
        return set(df[col].astype(str).str.strip())

    sources = {
        "pLDDT":              (PLDDT_CSV,   "UniProt_ID"),
        "Pocket":             (POCKET_CSV,  "UniProt_ID"),
        "Genetic Assoc":      (GA_CSV,      "UniProt_ID"),
        "Network/Disease":    (DN_CSV,      "UniProt_ID"),
        "Paralog class":      (PARALOG_CSV, "UniProt_ID"),
    }
    for name, (path, col) in sources.items():
        ids = load_ids(path, col)
        if ids is None:
            warn(f"{name} file not found -- skipped")
            continue
        missing = master_ids - ids
        extra   = ids - master_ids
        if missing:
            fail(f"{name}: {len(missing)} master ID(s) missing -> {sorted(missing)}")
        else:
            ok(f"{name}: all {len(master_ids)} IDs present")
        if extra:
            warn(f"{name}: {len(extra)} extra ID(s) not in master -> {sorted(extra)}")

    # PDB files
    pdb_files = {f.stem.split("-")[1] for f in Path(STRUCTURES_DIR).glob("*.pdb")} if Path(STRUCTURES_DIR).is_dir() else set()
    missing_pdbs = master_ids - pdb_files
    if missing_pdbs:
        fail(f"PDB files: {len(missing_pdbs)} missing -> {sorted(missing_pdbs)}")
    else:
        ok(f"PDB files: all {len(master_ids)} structures present")

    # DoGSiteScorer folders
    dogsite_ids = {f.name for f in Path(DOGSITE_DIR).iterdir() if f.is_dir()} if Path(DOGSITE_DIR).is_dir() else set()
    missing_dog = master_ids - dogsite_ids
    if missing_dog:
        fail(f"DoGSiteScorer: {len(missing_dog)} missing -> {sorted(missing_dog)}")
    else:
        ok(f"DoGSiteScorer: all {len(master_ids)} result folders present")

    # ------------------------------------------------------------------
    # 4. PDB file integrity
    # ------------------------------------------------------------------
    section(4, "PDB Structure File Integrity")
    empty_pdbs = []
    for pdb_path in Path(STRUCTURES_DIR).glob("*.pdb"):
        if pdb_path.stat().st_size == 0:
            empty_pdbs.append(pdb_path.name)
    if empty_pdbs:
        fail(f"{len(empty_pdbs)} empty PDB file(s): {empty_pdbs}")
    else:
        ok(f"All {len(list(Path(STRUCTURES_DIR).glob('*.pdb')))} PDB files non-empty")

    # ------------------------------------------------------------------
    # 5. DoGSiteScorer descriptor files
    # ------------------------------------------------------------------
    section(5, "DoGSiteScorer Descriptor Files")
    missing_desc = []
    empty_desc = []
    for uid in master_ids:
        folder = Path(DOGSITE_DIR) / uid
        if not folder.is_dir():
            missing_desc.append(uid)
            continue
        desc_files = list(folder.glob("*_desc.txt"))
        if not desc_files:
            missing_desc.append(uid)
        elif desc_files[0].stat().st_size == 0:
            empty_desc.append(uid)
    if missing_desc:
        fail(f"{len(missing_desc)} receptor(s) missing desc files: {sorted(missing_desc)}")
    if empty_desc:
        fail(f"{len(empty_desc)} empty desc files: {sorted(empty_desc)}")
    if not missing_desc and not empty_desc:
        ok(f"All {len(master_ids)} receptors have valid desc files")

    # ------------------------------------------------------------------
    # 6. pLDDT score validation
    # ------------------------------------------------------------------
    section(6, "pLDDT Score Validation")
    if PLDDT_CSV.exists():
        plddt = pd.read_csv(PLDDT_CSV)
        plddt["Avg_TM_pLDDT"] = pd.to_numeric(plddt["Avg_TM_pLDDT"], errors="coerce")
        nulls = plddt["Avg_TM_pLDDT"].isna().sum()
        oob   = ((plddt["Avg_TM_pLDDT"] < 0) | (plddt["Avg_TM_pLDDT"] > 100)).sum()
        low   = (plddt["Avg_TM_pLDDT"] < PLDDT_WARN).sum()
        if nulls:
            fail(f"{nulls} null pLDDT scores")
        if oob:
            fail(f"{oob} pLDDT scores outside 0-100 range")
        if low:
            for _, r in plddt[plddt["Avg_TM_pLDDT"] < PLDDT_WARN].iterrows():
                warn(f"Low pLDDT: {r['UniProt_ID']} = {r['Avg_TM_pLDDT']:.1f}")
        if not nulls and not oob and not low:
            ok(f"All pLDDT scores valid (>= {PLDDT_WARN})")
        print(f"  Mean pLDDT: {plddt['Avg_TM_pLDDT'].mean():.1f}  "
              f"Min: {plddt['Avg_TM_pLDDT'].min():.1f}  "
              f"Max: {plddt['Avg_TM_pLDDT'].max():.1f}")

    # ------------------------------------------------------------------
    # 7. Pocket profile metrics
    # ------------------------------------------------------------------
    section(7, "Pocket Profile Metrics")
    if POCKET_CSV.exists():
        pocket = pd.read_csv(POCKET_CSV)
        pocket["Volume_A3"]   = pd.to_numeric(pocket["Volume_A3"], errors="coerce")
        pocket["Drug_Score"]  = pd.to_numeric(pocket["Drug_Score"], errors="coerce")
        pocket["Hydrophobicity"] = pd.to_numeric(pocket["Hydrophobicity"], errors="coerce")

        parse_errors = pocket[pocket["Modality"].isin(["Parse error", "Missing data"])]
        if len(parse_errors) > 0:
            fail(f"{len(parse_errors)} pocket parse/missing errors: "
                 f"{sorted(parse_errors['UniProt_ID'].tolist())}")

        vol_nulls = pocket["Volume_A3"].isna().sum()
        if vol_nulls:
            fail(f"{vol_nulls} null volume values")

        vol_oob = pocket[(pocket["Volume_A3"] < VOLUME_MIN) | (pocket["Volume_A3"] > VOLUME_MAX)]
        if len(vol_oob) > 0:
            for _, r in vol_oob.iterrows():
                warn(f"Unusual volume: {r['UniProt_ID']} = {r['Volume_A3']:.0f} A^3")

        ds_nulls = pocket["Drug_Score"].isna().sum()
        if ds_nulls:
            fail(f"{ds_nulls} null Drug_Score values")

        if not len(parse_errors) and not vol_nulls and not ds_nulls and not len(vol_oob):
            ok("All pocket profiles valid")

        print(f"\n  Modality distribution:")
        for mod, cnt in pocket["Modality"].value_counts().items():
            print(f"    {mod:35s} : {cnt}")

        print(f"\n  Volume  mean={pocket['Volume_A3'].mean():.0f}  "
              f"min={pocket['Volume_A3'].min():.0f}  "
              f"max={pocket['Volume_A3'].max():.0f} A^3")
        print(f"  DrugScore mean={pocket['Drug_Score'].mean():.4f}  "
              f"min={pocket['Drug_Score'].min():.4f}  "
              f"max={pocket['Drug_Score'].max():.4f}")

    # ------------------------------------------------------------------
    # 8. Expression breadth & tissue flags
    # ------------------------------------------------------------------
    section(8, "Expression Breadth & Tissue Flags")
    if "Expression_Breadth" in master.columns:
        breadth = master["Expression_Breadth"]
        breadth_nulls = breadth.isna().sum()
        if breadth_nulls:
            warn(f"{breadth_nulls} receptors have null Expression_Breadth")
        else:
            ok("Expression_Breadth present for all receptors")
        print(f"  Breadth  mean={breadth.mean():.1f}  "
              f"min={breadth.min()}  max={breadth.max()}")
    else:
        warn("Column 'Expression_Breadth' not in master")

    if "Tissue_Flag" in master.columns:
        print(f"\n  Tissue flag distribution:")
        for flag, cnt in master["Tissue_Flag"].value_counts(dropna=False).items():
            print(f"    {str(flag):20s} : {cnt}")
    else:
        warn("Column 'Tissue_Flag' not in master")

    if GTEX_CSV.exists():
        gtex = pd.read_csv(GTEX_CSV)
        gtex_ids = set(gtex["Description"].astype(str).str.strip()) if "Description" in gtex.columns else set()
        # Try mapping gene names
        gene_col = "Gene name"
        if gene_col in master.columns:
            master_genes = set(master[gene_col].astype(str).str.strip())
            missing_gtex = master_genes - gtex_ids
            if missing_gtex:
                warn(f"GTEx: {len(missing_gtex)} gene(s) not found -> {sorted(missing_gtex)}")
            else:
                ok(f"GTEx: all {len(master_genes)} gene symbols present")

    # ------------------------------------------------------------------
    # 9. BLAST paralog classification
    # ------------------------------------------------------------------
    section(9, "BLAST Paralog Classification")
    if PARALOG_CSV.exists():
        paralog = pd.read_csv(PARALOG_CSV)
        missing_para = master_ids - set(paralog["UniProt_ID"].astype(str).str.strip())
        if missing_para:
            warn(f"Paralog: {len(missing_para)} master ID(s) missing -> {sorted(missing_para)}")

        print(f"\n  Identity band distribution:")
        if "Identity_Band" in paralog.columns:
            for band, cnt in paralog["Identity_Band"].value_counts().items():
                print(f"    {band:25s} : {cnt}")

        if "Paralog_Orphan_Status" in paralog.columns:
            print(f"\n  Orphan status distribution:")
            for status, cnt in paralog["Paralog_Orphan_Status"].value_counts().items():
                print(f"    {status:25s} : {cnt}")

        print(f"\n  Identity %  mean={paralog['Paralog_Identity_Pct'].mean():.1f}  "
              f"min={paralog['Paralog_Identity_Pct'].min():.1f}  "
              f"max={paralog['Paralog_Identity_Pct'].max():.1f}")
    else:
        warn("Paralog classification file not found")

    if "Best_Non_Self_Hit" in master.columns:
        none_hits = (master["Best_Non_Self_Hit"] == "None").sum()
        print(f"\n  Best_Non_Self_Hit = 'None': {none_hits}/{n_rows}")
        if "Band" in master.columns:
            print(f"  Band distribution in master:")
            for band, cnt in master["Band"].value_counts(dropna=False).items():
                print(f"    {str(band):25s} : {cnt}")

    # ------------------------------------------------------------------
    # 10. Genetic association (Ga) scores
    # ------------------------------------------------------------------
    section(10, "Genetic Association (Ga) Scores")
    if "Ga" in master.columns:
        ga = pd.to_numeric(master["Ga"], errors="coerce")
        ga_nulls = ga.isna().sum()
        ga_oob   = ((ga < 0) | (ga > 1)).sum()
        if ga_nulls:
            warn(f"{ga_nulls} receptors have null Ga")
        if ga_oob:
            fail(f"{ga_oob} Ga scores outside 0-1 range")
        if not ga_nulls and not ga_oob:
            ok("All Ga scores in valid range [0, 1]")
        print(f"  Ga  mean={ga.mean():.4f}  min={ga.min():.4f}  max={ga.max():.4f}")

    if "Ga_raw_score" in master.columns:
        ga_raw = pd.to_numeric(master["Ga_raw_score"], errors="coerce")
        print(f"  Ga_raw  mean={ga_raw.mean():.4f}  min={ga_raw.min():.4f}  max={ga_raw.max():.4f}")

    if "Ga_flag" in master.columns:
        print(f"\n  Ga_flag distribution:")
        for flag, cnt in master["Ga_flag"].value_counts(dropna=False).items():
            print(f"    {str(flag):30s} : {cnt}")

        ga_flag_ok = master["Ga_flag"] == "OK"
        ga_but_zero = ga_flag_ok & (ga == 0)
        if ga_but_zero.sum() > 0:
            warn(f"{ga_but_zero.sum()} receptor(s) flagged OK but Ga=0")

    if "OT_disease_count" in master.columns:
        ot_dc = pd.to_numeric(master["OT_disease_count"], errors="coerce")
        print(f"\n  OT_disease_count  mean={ot_dc.mean():.1f}  "
              f"min={ot_dc.min():.0f}  max={ot_dc.max():.0f}")
        zero_disease = (ot_dc == 0).sum()
        if zero_disease:
            print(f"  Receptors with 0 diseases: {zero_disease}")

    # ------------------------------------------------------------------
    # 11. Network / disease (Dn) scores
    # ------------------------------------------------------------------
    section(11, "Network / Disease (Dn) Scores")
    if DN_CSV.exists():
        dn = pd.read_csv(DN_CSV)
        for col in ["Dn_score_700"]:
            if col in dn.columns:
                vals = pd.to_numeric(dn[col], errors="coerce")
                vals_oob = ((vals < 0) | (vals > 1)).sum()
                if vals_oob:
                    fail(f"{col}: {vals_oob} scores outside [0,1]")
                else:
                    ok(f"{col}: all in [0, 1]")
                print(f"  {col:25s}  mean={vals.mean():.4f}  min={vals.min():.4f}  max={vals.max():.4f}")

        if "Network_silent" in dn.columns:
            silent = dn[dn["Network_silent"] == "YES"]
            print(f"\n  Network-silent receptors (STRING combined >= 0.70): {len(silent)}/{len(dn)}")
            if len(silent) > 0:
                for _, r in silent.iterrows():
                    print(f"    - {r['Gene']}")

        if "Partners_score700" in dn.columns:
            p700 = pd.to_numeric(dn["Partners_score700"], errors="coerce")
            print(f"\n  Partners (combined>=0.70)  mean={p700.mean():.1f}  max={p700.max():.0f}")
    else:
        warn("Network/disease scores file not found")

    # ------------------------------------------------------------------
    # 12. Value-range checks on normalised scores in master
    # ------------------------------------------------------------------
    section(12, "Normalised Score Range Audit")
    score_cols_01 = ["Ga"]
    if "Dn_score_700" in master.columns:
        score_cols_01.append("Dn_score_700")
    for col in score_cols_01:
        if col not in master.columns:
            continue
        vals = pd.to_numeric(master[col], errors="coerce").dropna()
        below = (vals < -0.001).sum()
        above = (vals > 1.001).sum()
        if below or above:
            fail(f"{col}: {below} below 0, {above} above 1")
        else:
            ok(f"{col}: all {len(vals)} values in [0, 1]")

    # ------------------------------------------------------------------
    # 13. Cross-column consistency
    # ------------------------------------------------------------------
    section(13, "Cross-Column Consistency Checks")

    if "Ga_flag" in master.columns and "Ga" in master.columns:
        ga = pd.to_numeric(master["Ga"], errors="coerce")
        flag_no_ev = master["Ga_flag"] == "No genetic evidence found"
        ga_nonzero = ga > 0
        inconsistent = flag_no_ev & ga_nonzero
        if inconsistent.sum() > 0:
            fail(f"{inconsistent.sum()} receptor(s) flagged 'No genetic evidence' but Ga > 0")
        else:
            ok("Ga_flag vs Ga consistency OK")

    if "pLDDT_Flag" in master.columns and "Avg_TM_pLDDT" in master.columns:
        plddt_val = pd.to_numeric(master["Avg_TM_pLDDT"], errors="coerce")
        flag_low = master["pLDDT_Flag"].astype(str).str.lower().isin(["low", "fail", "warning"])
        val_high = plddt_val >= PLDDT_WARN
        plddt_inconsistent = flag_low & val_high
        if plddt_inconsistent.sum() > 0:
            warn(f"{plddt_inconsistent.sum()} receptor(s) pLDDT flag says low but score >= {PLDDT_WARN}")

    if "Band" in master.columns and "Identity_Pct" in master.columns:
        ident = pd.to_numeric(master["Identity_Pct"], errors="coerce")
        band_strong = master["Band"] == "Strong"
        ident_low = ident < 60
        band_inconsistent = band_strong & ident_low
        if band_inconsistent.sum() > 0:
            fail(f"{band_inconsistent.sum()} receptor(s) marked 'Strong' band but Identity < 60%")
        band_below = master["Band"] == "Below-threshold"
        ident_high = ident >= 30
        band_inconsistent2 = band_below & ident_high
        if band_inconsistent2.sum() > 0:
            fail(f"{band_inconsistent2.sum()} receptor(s) marked 'Below-threshold' but Identity >= 30%")
        if not band_inconsistent.sum() and not band_inconsistent2.sum():
            ok("Band vs Identity_Pct consistency OK")

    # ------------------------------------------------------------------
    # 14. Summary leaderboard
    # ------------------------------------------------------------------
    section(14, "Top 5 Receptors by Drug Score")
    if "Ps_Drug_Score" in master.columns:
        top5 = master.nlargest(5, "Ps_Drug_Score")
        for i, (_, r) in enumerate(top5.iterrows(), 1):
            uid   = r.get(MASTER_KEY, "?")
            gene  = r.get("Gene name", "?")
            ds    = r.get("Ps_Drug_Score", 0)
            plddt = r.get("Avg_TM_pLDDT", "?")
            ga    = r.get("Ga", "?")
            mod   = r.get("Modality", "?")
            print(f"  {i}. {gene:12s} ({uid})  "
                  f"DrugScore={ds:.4f}  pLDDT={plddt}  Ga={ga}  {mod}")

    # ------------------------------------------------------------------
    # Final summary
    # ------------------------------------------------------------------
    print(f"\n{'=' * 65}")
    print("   QUALITY CHECK SUMMARY")
    print(f"{'=' * 65}")
    print(f"  Total receptors       : {n_rows}")
    print(f"  Total columns         : {n_cols}")
    print(f"  PDB structures        : {len(list(Path(STRUCTURES_DIR).glob('*.pdb')))}")
    print(f"  DoGSiteScorer folders : {len(list(Path(DOGSITE_DIR).iterdir()))}")
    print(f"{'-' * 65}")
    print(f"  Issues   (must fix)   : {len(issues)}")
    print(f"  Warnings (review)     : {len(warnings)}")
    print(f"{'-' * 65}")

    if issues:
        print("\n  ISSUES:")
        for i, issue in enumerate(issues, 1):
            print(f"    {i}. {issue}")

    if warnings:
        print("\n  WARNINGS:")
        for i, w in enumerate(warnings, 1):
            print(f"    {i}. {w}")

    if not issues and not warnings:
        print("\n  All checks passed. Pipeline data is consistent and complete.")


if __name__ == "__main__":
    run_quality_check()
