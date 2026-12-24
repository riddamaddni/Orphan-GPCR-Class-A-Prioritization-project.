import os
import pandas as pd

# ── Paths ──────────────────────────────────────────────────────────────────────
RESULTS_DIR  = "data/dogsitescorer_results"
OUTPUT_CSV   = "data/pocket_profile_table.csv"

# ── Modality classifier ────────────────────────────────────────────────────────
def classify_modality(volume, hydrophobicity):
    if volume is None:
        return "Unknown"
    if volume > 600:
        return "Peptide / Lipid"
    elif 300 <= volume <= 600 and hydrophobicity is not None and hydrophobicity >= 0.5:
        return "Small molecule"
    elif volume < 300:
        return "Fragment / Allosteric probe"
    else:
        return "Small molecule (borderline)"

# ── Parse the _desc.txt file ───────────────────────────────────────────────────
def parse_desc_file(filepath):
    """
    DoGSiteScorer result_table is tab-separated, one row per pocket.
    Columns: name, lig_cov, poc_cov, lig_name, volume, enclosure, surface,
             depth, surf/vol, lid/hull, ellVol, ell c/a, ell b/a,
             siteAtms, accept, donor, hydrophobic_interactions,
             hydrophobicity, metal, Cs, Ns, Os, Ss, Xs,
             negAA, posAA, polarAA, apolarAA,
             ALA, ARG, ASN, ASP, CYS, GLN, GLU, GLY, HIS,
             ILE, LEU, LYS, MET, PHE, PRO, SER, THR, TRP, TYR, VAL,
             simpleScore, drugScore
    """
    with open(filepath, 'r') as f:
        content = f.read()

    lines = content.strip().split('\n')

    header_line = None
    header_idx = None
    for i, line in enumerate(lines):
        if line.strip().startswith('name'):
            header_line = line
            header_idx = i
            break

    if header_line is None:
        print(f"  ERROR: Could not find header line in {filepath}")
        return None

    headers = header_line.split('\t')
    data_lines = [l for l in lines[header_idx + 1:] if l.strip()]

    if not data_lines:
        print(f"  ERROR: No data lines found in {filepath}")
        return None

    first_row = data_lines[0].split('\t')

    def get_float(idx):
        if idx < len(first_row):
            try:
                return float(first_row[idx])
            except ValueError:
                return None
        return None

    col = {h.strip(): i for i, h in enumerate(headers)}

    pocket_name    = first_row[col.get('name', 0)]
    volume         = get_float(col.get('volume', 4))
    depth          = get_float(col.get('depth', 7))
    hydrophobicity = get_float(col.get('hydrophobicity', 17))
    simple_score   = get_float(col.get('simpleScore', 47))
    drug_score     = get_float(col.get('drugScore', 48))

    return {
        "Pocket"         : pocket_name,
        "Volume_A3"      : round(volume, 2)         if volume         is not None else None,
        "Depth_A"        : round(depth, 2)          if depth          is not None else None,
        "Hydrophobicity" : round(hydrophobicity, 2) if hydrophobicity is not None else None,
        "Drug_Score"     : round(drug_score, 6)     if drug_score     is not None else None,
        "Simple_Score"   : round(simple_score, 6)   if simple_score   is not None else None,
    }

# ── Find desc file inside a receptor folder ────────────────────────────────────
def find_desc_file(folder_path):
    for fname in os.listdir(folder_path):
        if fname.endswith('_desc.txt'):
            return os.path.join(folder_path, fname)
    return None

# ── Main ───────────────────────────────────────────────────────────────────────
def build_pocket_profile():
    if not os.path.exists(RESULTS_DIR):
        print(f"ERROR: Folder not found: {RESULTS_DIR}")
        print("Make sure your folder structure is:")
        print("  data/dogsitescorer_results/Q99678/af..._desc.txt")
        return

    receptor_folders = [
        f for f in os.listdir(RESULTS_DIR)
        if os.path.isdir(os.path.join(RESULTS_DIR, f))
    ]

    if not receptor_folders:
        print("No receptor folders found inside data/dogsitescorer_results/")
        return

    print(f"Found {len(receptor_folders)} receptor folders\n")

    results = []

    for uniprot_id in sorted(receptor_folders):
        folder_path = os.path.join(RESULTS_DIR, uniprot_id)
        desc_file   = find_desc_file(folder_path)

        if desc_file is None:
            print(f"[MISSING] {uniprot_id} — no _desc.txt file found in folder")
            results.append({
                "UniProt_ID"    : uniprot_id,
                "Pocket"        : None,
                "Volume_A3"     : None,
                "Depth_A"       : None,
                "Hydrophobicity": None,
                "Drug_Score"    : None,
                "Simple_Score"  : None,
                "Modality"      : "Missing data",
                "Notes"         : "No _desc.txt found"
            })
            continue

        metrics = parse_desc_file(desc_file)

        if metrics is None:
            print(f"[ERROR]   {uniprot_id} — could not parse desc file")
            results.append({
                "UniProt_ID"    : uniprot_id,
                "Pocket"        : None,
                "Volume_A3"     : None,
                "Depth_A"       : None,
                "Hydrophobicity": None,
                "Drug_Score"    : None,
                "Simple_Score"  : None,
                "Modality"      : "Parse error",
                "Notes"         : "Check desc file manually"
            })
            continue

        modality = classify_modality(
            metrics.get("Volume_A3"),
            metrics.get("Hydrophobicity")
        )

        print(f"[OK] {uniprot_id} | "
              f"Vol: {metrics['Volume_A3']} Å³ | "
              f"Depth: {metrics['Depth_A']} Å | "
              f"Hydrophob: {metrics['Hydrophobicity']} | "
              f"DrugScore: {metrics['Drug_Score']} | "
              f"{modality}")

        results.append({
            "UniProt_ID"    : uniprot_id,
            "Pocket"        : metrics["Pocket"],
            "Volume_A3"     : metrics["Volume_A3"],
            "Depth_A"       : metrics["Depth_A"],
            "Hydrophobicity": metrics["Hydrophobicity"],
            "Drug_Score"    : metrics["Drug_Score"],
            "Simple_Score"  : metrics.get("Simple_Score"),
            "Modality"      : modality,
            "Notes"         : ""
        })

    # ── Save ───────────────────────────────────────────────────────────────────
    out_df = pd.DataFrame(results)
    out_df.to_csv(OUTPUT_CSV, index=False)

    # ── Summary ────────────────────────────────────────────────────────────────
    parsed    = out_df[out_df["Modality"].isin(
                    ["Small molecule", "Peptide / Lipid",
                     "Fragment / Allosteric probe", "Small molecule (borderline)"]
                )].shape[0]
    sm        = out_df[out_df["Modality"].str.contains("Small molecule", na=False)].shape[0]
    pep       = out_df[out_df["Modality"].str.contains("Peptide", na=False)].shape[0]
    frag      = out_df[out_df["Modality"].str.contains("Fragment", na=False)].shape[0]
    errors    = out_df[out_df["Modality"].isin(["Parse error", "Missing data"])].shape[0]

    print(f"\n{'─'*60}")
    print(f"POCKET PROFILE SUMMARY")
    print(f"{'─'*60}")
    print(f"Successfully parsed    : {parsed} / {len(receptor_folders)}")
    print(f"Small molecule targets : {sm}")
    print(f"Peptide / Lipid        : {pep}")
    print(f"Fragment / Allosteric  : {frag}")
    print(f"Errors / Missing       : {errors}")
    print(f"{'─'*60}")
    print(f"Saved to: {OUTPUT_CSV}")

    # Top 5 by drug score
    valid = out_df[out_df["Drug_Score"].notna()].sort_values(
                "Drug_Score", ascending=False)
    if len(valid) > 0:
        print(f"\nTop 5 by Drug Score (Ps):")
        for _, row in valid.head(5).iterrows():
            print(f"  {row['UniProt_ID']} — DrugScore: {row['Drug_Score']} "
                  f"| Vol: {row['Volume_A3']} Å³ | {row['Modality']}")

if __name__ == "__main__":
    build_pocket_profile()