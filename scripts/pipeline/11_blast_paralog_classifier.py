"""
OGPP - Script 07c: Best Non-Self Hit Summary Table
------------------------------------------------------
Standalone script - reads the raw BLAST results and produces a clean,
one-row-per-receptor summary: best non-self hit, % identity, identity
band, and an auto-generated note explaining what that hit likely means.

Reads:
    data/blast/blast_results.tsv            (blastp -outfmt 6 output)
    data/OGPP_master_spreadsheet_v4.xlsx     (optional - used to flag
                                               mutual pairs within your
                                               own 21-receptor study list)

Writes:
    data/blast/best_hit_summary.csv

Run from the project root with the venv activated:
    python scripts\pipeline\11_blast_paralog_classifier.py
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
OUTPUT_PATH = PROJECT_ROOT / "data" / "blast" / "best_hit_summary.csv"

GENE_NAME_COL = "Gene name"

STRONG_IDENTITY_THRESHOLD = 60.0
MODERATE_IDENTITY_THRESHOLD = 30.0
MIN_ALIGNMENT_LENGTH = 200   # discard short/spurious motif-only hits


def load_blast_results():
    if not BLAST_RESULTS_PATH.exists():
        sys.exit(f"ERROR: {BLAST_RESULTS_PATH} not found. Run blastp first.")

    std_cols = [
        "qseqid", "sseqid", "pident", "length",
        "mismatch", "gapopen", "qstart", "qend",
        "sstart", "send", "evalue", "bitscore",
    ]
    df = pd.read_csv(BLAST_RESULTS_PATH, sep="\t", names=std_cols)
    for c in ["pident", "length", "evalue", "bitscore"]:
        df[c] = pd.to_numeric(df[c], errors="coerce")
    return df


def load_own_gene_list():
    """Optional - used only to note mutual pairs within your own 21 receptors."""
    if not MASTER_V4_PATH.exists():
        print(f"NOTE: {MASTER_V4_PATH.name} not found - skipping study-list cross-check.")
        return set()
    df = pd.read_excel(MASTER_V4_PATH)
    if GENE_NAME_COL not in df.columns:
        return set()
    return {str(g).upper() for g in df[GENE_NAME_COL].dropna()}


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


def parse_query_gene(qseqid):
    """qseqid format: 'UNIPROTID|GENENAME'"""
    parts = str(qseqid).split("|")
    return parts[1].strip() if len(parts) > 1 else "UNKNOWN"


def classify_band(pident):
    if pident >= STRONG_IDENTITY_THRESHOLD:
        return "Strong"
    elif pident >= MODERATE_IDENTITY_THRESHOLD:
        return "Moderate"
    else:
        return "Below-threshold"


def shares_name_stem(gene_a, gene_b):
    """
    Crude but useful check: do the two gene names share an alphabetic
    prefix (e.g. GPR62 vs GPR61, MRGPRG vs MRGPRX3)? Flags likely
    same-family membership by naming convention alone.
    """
    stem_a = re.match(r"[A-Za-z]+", str(gene_a))
    stem_b = re.match(r"[A-Za-z]+", str(gene_b))
    if not stem_a or not stem_b:
        return False
    return stem_a.group().upper() == stem_b.group().upper()


def build_note(band, query_gene, hit_gene, own_gene_set):
    if band == "Below-threshold":
        return "No significant paralog found - isolated receptor"

    is_mutual = hit_gene.upper() in own_gene_set
    is_same_family_name = shares_name_stem(query_gene, hit_gene)

    parts = []
    if band == "Strong":
        parts.append("Close paralog")
    else:
        parts.append("Distant family relative")

    if is_same_family_name:
        parts.append("same naming family")

    if is_mutual:
        parts.append("also in your study list (mutual pair - both likely orphan)")
    else:
        parts.append("verify ligand/orphan status on IUPHAR")

    return " - ".join(parts)


def main():
    blast_df = load_blast_results()
    own_gene_set = load_own_gene_list()

    # Parse IDs and remove self-hits
    blast_df["query_uniprot"] = blast_df["qseqid"].apply(lambda x: parse_uniprot_id(x, True))
    blast_df["subject_uniprot"] = blast_df["sseqid"].apply(lambda x: parse_uniprot_id(x, False))
    blast_df["query_gene"] = blast_df["qseqid"].apply(parse_query_gene)
    blast_df["hit_gene"] = blast_df["sseqid"].apply(parse_gene_symbol)

    blast_df = blast_df[blast_df["query_uniprot"] != blast_df["subject_uniprot"]]

    # Filter short/spurious alignments
    blast_df = blast_df[blast_df["length"] >= MIN_ALIGNMENT_LENGTH]

    # Keep top hit per query (highest % identity)
    blast_df = blast_df.sort_values(["query_uniprot", "pident"], ascending=[True, False])
    top_hits = blast_df.groupby("query_uniprot").first().reset_index()

    # Also capture receptors with NO hits passing the length filter at all
    all_queries = pd.Series(
        pd.concat([blast_df["query_uniprot"]]).unique(), name="query_uniprot"
    )

    rows = []
    for _, row in top_hits.iterrows():
        band = classify_band(row["pident"])
        note = build_note(band, row["query_gene"], row["hit_gene"], own_gene_set)
        rows.append({
            "UniProt_ID": row["query_uniprot"],
            "Query_Gene": row["query_gene"],
            "Best_Non_Self_Hit": row["hit_gene"],
            "Identity_Pct": round(row["pident"], 1),
            "Alignment_Length": int(row["length"]),
            "Band": band,
            "Notes": note,
        })

    summary_df = pd.DataFrame(rows).sort_values("Identity_Pct", ascending=False)

    # Receptors with no qualifying non-self hit at all (e.g. only self-hits)
    scored_ids = set(summary_df["UniProt_ID"])
    master_df = pd.read_excel(MASTER_V4_PATH)
    master_ids = set(master_df["UniProt accession ID"].astype(str).str.strip())
    missing_ids = master_ids - scored_ids
    if missing_ids:
        gene_lookup = dict(zip(
            master_df["UniProt accession ID"].astype(str).str.strip(),
            master_df[GENE_NAME_COL].astype(str).str.strip(),
        ))
        fallback_rows = []
        for uid in sorted(missing_ids):
            gene = gene_lookup.get(uid, "UNKNOWN")
            fallback_rows.append({
                "UniProt_ID": uid,
                "Query_Gene": gene,
                "Best_Non_Self_Hit": "None",
                "Identity_Pct": 0.0,
                "Alignment_Length": 0,
                "Band": "Below-threshold",
                "Notes": "No significant paralog found - isolated receptor (no non-self BLAST hits)",
            })
            print(f"  NOTE: {uid} ({gene}) had no non-self BLAST hits - added as Below-threshold")
        fallback_df = pd.DataFrame(fallback_rows)
        summary_df = pd.concat([summary_df, fallback_df], ignore_index=True)

    summary_df.to_csv(OUTPUT_PATH, index=False)
    print(f"Saved: {OUTPUT_PATH}\n")
    print(summary_df.to_string(index=False))

    print(f"\nTotal receptors summarised: {len(summary_df)}")
    print(summary_df["Band"].value_counts().to_string())


if __name__ == "__main__":
    main()