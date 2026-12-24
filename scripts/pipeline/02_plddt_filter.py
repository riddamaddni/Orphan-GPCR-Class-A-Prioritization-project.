import os
import pandas as pd

# ── Paths ──────────────────────────────────────────────────────────────────────
STRUCTURES_DIR   = "structures"
SPREADSHEET_PATH = "data/OGPP_master_spreadsheet.xlsx"
OUTPUT_CSV       = "data/plddt_filter_results.csv"

# ── TM region approximation ────────────────────────────────────────────────────
# For a typical Class A GPCR, TM helices span roughly residues 30-310
# This is a well-accepted approximation when UniProt topology is unavailable
TM_START = 30
TM_END   = 310
PLDDT_THRESHOLD = 70  # Below this = use structure cautiously

# ── Parse pLDDT from PDB file ──────────────────────────────────────────────────
def extract_plddt(pdb_path):
    """
    In AlphaFold PDB files, pLDDT scores are stored in the B-factor column.
    This function reads all CA (alpha carbon) atoms within the TM region
    and returns the average pLDDT score for that region.
    """
    scores = []

    with open(pdb_path, 'r') as f:
        for line in f:
            # Only read ATOM records (not HETATM)
            if not line.startswith("ATOM"):
                continue

            # Only take alpha carbons — one per residue, avoids duplicates
            atom_name = line[12:16].strip()
            if atom_name != "CA":
                continue

            # Extract residue number
            try:
                res_num = int(line[22:26].strip())
            except ValueError:
                continue

            # Only include TM region residues
            if not (TM_START <= res_num <= TM_END):
                continue

            # Extract B-factor column (pLDDT in AlphaFold files)
            try:
                bfactor = float(line[60:66].strip())
                scores.append(bfactor)
            except ValueError:
                continue

    if not scores:
        return None  # No TM region residues found

    return round(sum(scores) / len(scores), 2)


# ── Main filter ────────────────────────────────────────────────────────────────
def run_plddt_filter():
    # Load master spreadsheet
    df = pd.read_excel(SPREADSHEET_PATH, engine='openpyxl')

    results = []

    # Get list of PDB files in structures folder
    pdb_files = [f for f in os.listdir(STRUCTURES_DIR) if f.endswith('.pdb')]
    print(f"Found {len(pdb_files)} PDB files in structures/\n")

    for pdb_file in sorted(pdb_files):
        pdb_path = os.path.join(STRUCTURES_DIR, pdb_file)

        # Extract UniProt ID from filename
        # AlphaFold filenames look like: AF-Q99678-F1-model_v4.pdb
        parts = pdb_file.split('-')
        if len(parts) >= 2:
            uniprot_id = parts[1]
        else:
            uniprot_id = pdb_file.replace('.pdb', '')

        # Calculate average TM pLDDT
        avg_plddt = extract_plddt(pdb_path)

        if avg_plddt is None:
            status = "NO TM RESIDUES FOUND"
            flag   = "EXCLUDE"
            print(f"[WARNING] {uniprot_id} — no TM region residues found in PDB")

        elif avg_plddt >= PLDDT_THRESHOLD:
            status = f"PASS ({avg_plddt})"
            flag   = "PASS"
            print(f"[PASS]    {uniprot_id} — TM pLDDT: {avg_plddt}")

        else:
            status = f"LOW CONFIDENCE ({avg_plddt})"
            flag   = "CAUTION"
            print(f"[CAUTION] {uniprot_id} — TM pLDDT: {avg_plddt} (below {PLDDT_THRESHOLD})")

        results.append({
            "UniProt_ID"       : uniprot_id,
            "PDB_File"         : pdb_file,
            "Avg_TM_pLDDT"    : avg_plddt,
            "Status"           : status,
            "Flag"             : flag
        })

    # ── Save results ───────────────────────────────────────────────────────────
    results_df = pd.DataFrame(results)

    if results_df.empty:
        print("\nNo PDB files found. Run 01_alphafold_downloader.py first.")
        return

    results_df.to_csv(OUTPUT_CSV, index=False)

    # ── Summary ────────────────────────────────────────────────────────────────
    passed  = results_df[results_df["Flag"] == "PASS"].shape[0]
    caution = results_df[results_df["Flag"] == "CAUTION"].shape[0]
    exclude = results_df[results_df["Flag"] == "EXCLUDE"].shape[0]

    print(f"\n{'─'*50}")
    print(f"RESULTS SUMMARY")
    print(f"{'─'*50}")
    print(f"PASS     (pLDDT ≥ 70) : {passed} receptors — safe to use")
    print(f"CAUTION  (pLDDT < 70) : {caution} receptors — use carefully, note in report")
    print(f"EXCLUDE  (no TM data) : {exclude} receptors — check PDB manually")
    print(f"{'─'*50}")
    print(f"Results saved to: {OUTPUT_CSV}")

    # ── Caution list ───────────────────────────────────────────────────────────
    if caution > 0:
        print(f"\nReceptors flagged as CAUTION:")
        for _, row in results_df[results_df["Flag"] == "CAUTION"].iterrows():
            print(f"  → {row['UniProt_ID']} (pLDDT: {row['Avg_TM_pLDDT']})")
        print("  Action: Note these in your methods section.")
        print("  They are not excluded — just flagged for transparency.")

    if exclude > 0:
        print(f"\nReceptors flagged as EXCLUDE:")
        for _, row in results_df[results_df["Flag"] == "EXCLUDE"].iterrows():
            print(f"  → {row['UniProt_ID']}")
        print("  Action: Check if PDB file downloaded correctly.")


if __name__ == "__main__":
    run_plddt_filter()