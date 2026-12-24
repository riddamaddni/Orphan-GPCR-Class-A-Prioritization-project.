"""
OGPP - Script 07d: Merge Best Non-Self Hit into Master Spreadsheet (v4 -> v5)
---------------------------------------------------------------------------------
Reads the raw BLAST results, computes the best non-self hit per receptor
(same logic as Script 07c), and merges just three new columns into the
master spreadsheet:
    Best_Non_Self_Hit
    Identity_Pct
    Band

Reads:
    data/blast/blast_results.tsv            (blastp -outfmt 6 output)
    data/OGPP_master_spreadsheet_v4.xlsx

Writes:
    data/OGPP_master_spreadsheet_v5.xlsx

Run from the project root with the venv activated:
    python scripts\pipeline\12_blast_paralog_merger.py
"""

import re
import sys
from pathlib import Path

import pandas as pd

# ---------------------------------------------------------------
# CONFIG
# ---------------------------------------------------------------
PROJECT_ROOT = Path(__file__).resolve().parents[2]
BLAST_RESULTS_PATH = PROJECT_ROOT / "data" / "blast" / "blast_results.tsv"
MASTER_V4_PATH = PROJECT_ROOT / "data" / "OGPP_master_spreadsheet_v4.xlsx"
MASTER_V5_PATH = PROJECT_ROOT / "data" / "OGPP_master_spreadsheet_v5.xlsx"

UNIPROT_ID_COL = "UniProt accession ID"   # key column in master spreadsheet

STRONG_IDENTITY_THRESHOLD = 60.0
MODERATE_IDENTITY_THRESHOLD = 30.0
MIN_ALIGNMENT_LENGTH = 200   # discard short/spurious motif-only hits


def load_inputs():
    if not BLAST_RESULTS_PATH.exists():
        sys.exit(f"ERROR: {BLAST_RESULTS_PATH} not found. Run blastp first.")
    if not MASTER_V4_PATH.exists():
        sys.exit(f"ERROR: {MASTER_V4_PATH} not found.")

    std_cols = [
        "qseqid", "sseqid", "pident", "length",
        "mismatch", "gapopen", "qstart", "qend",
        "sstart", "send", "evalue", "bitscore",
    ]
    blast_df = pd.read_csv(BLAST_RESULTS_PATH, sep="\t", names=std_cols)
    for c in ["pident", "length", "evalue", "bitscore"]:
        blast_df[c] = pd.to_numeric(blast_df[c], errors="coerce")
    master_df = pd.read_excel(MASTER_V4_PATH)

    if UNIPROT_ID_COL not in master_df.columns:
        sys.exit(
            f"ERROR: Column '{UNIPROT_ID_COL}' not found in {MASTER_V4_PATH.name}. "
            f"Available columns: {list(master_df.columns)}"
        )

    return blast_df, master_df


def parse_uniprot_id(seq_id_field, is_query=True):
    parts = str(seq_id_field).split("|")
    if is_query:
        return parts[0].strip()
    return parts[1].strip() if len(parts) > 1 else parts[0].strip()


def parse_gene_symbol(sseqid):
    """Extract gene entry name from sseqid. Format: sp|Q86SP6|GP149_HUMAN"""
    parts = str(sseqid).split("|")
    if len(parts) >= 3:
        entry = parts[2].split("_")[0]
        return entry
    return "UNKNOWN"


def classify_band(pident):
    if pident >= STRONG_IDENTITY_THRESHOLD:
        return "Strong"
    elif pident >= MODERATE_IDENTITY_THRESHOLD:
        return "Moderate"
    else:
        return "Below-threshold"


def build_best_hit_table(blast_df):
    blast_df = blast_df.copy()
    blast_df["query_uniprot"] = blast_df["qseqid"].apply(lambda x: parse_uniprot_id(x, True))
    blast_df["subject_uniprot"] = blast_df["sseqid"].apply(lambda x: parse_uniprot_id(x, False))
    blast_df["hit_gene"] = blast_df["sseqid"].apply(parse_gene_symbol)

    # Remove self-hits
    blast_df = blast_df[blast_df["query_uniprot"] != blast_df["subject_uniprot"]]

    # Filter short/spurious alignments
    blast_df = blast_df[blast_df["length"] >= MIN_ALIGNMENT_LENGTH]

    # Keep top hit per query (highest % identity)
    blast_df = blast_df.sort_values(["query_uniprot", "pident"], ascending=[True, False])
    top_hits = blast_df.groupby("query_uniprot").first().reset_index()

    top_hits["Band"] = top_hits["pident"].apply(classify_band)

    result = top_hits[["query_uniprot", "hit_gene", "pident", "Band"]].rename(columns={
        "query_uniprot": UNIPROT_ID_COL,
        "hit_gene": "Best_Non_Self_Hit",
        "pident": "Identity_Pct",
    })
    result["Identity_Pct"] = result["Identity_Pct"].round(1)

    return result


def merge_and_save(master_df, best_hit_df):
    merged = master_df.merge(best_hit_df, on=UNIPROT_ID_COL, how="left")

    # Receptors with no qualifying hit at all (filtered out entirely, e.g.
    # nothing passed MIN_ALIGNMENT_LENGTH) won't appear in best_hit_df -
    # fill these in explicitly rather than leaving blank/NaN
    missing_mask = merged["Best_Non_Self_Hit"].isna()
    merged.loc[missing_mask, "Best_Non_Self_Hit"] = "None"
    merged.loc[missing_mask, "Band"] = "Below-threshold"

    merged.to_excel(MASTER_V5_PATH, index=False)
    print(f"Saved: {MASTER_V5_PATH}")
    print(f"Rows: {len(merged)} | Columns: {len(merged.columns)}")

    if missing_mask.any():
        print(f"\n{missing_mask.sum()} receptor(s) had no qualifying BLAST hit "
              f"(auto-filled as Isolated/None):")
        for gene in merged.loc[missing_mask, "Gene name"]:
            print(f"   - {gene}")


def main():
    blast_df, master_df = load_inputs()
    best_hit_df = build_best_hit_table(blast_df)
    merge_and_save(master_df, best_hit_df)


if __name__ == "__main__":
    main()