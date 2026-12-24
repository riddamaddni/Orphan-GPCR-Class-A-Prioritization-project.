"""
06_opentargets_scorer.py
-------------------------
OGPP Layer 4 - Genetic Association (Ga) Scorer

Queries the Open Targets Platform GraphQL API for each receptor's
associated diseases (GWAS / functional genomics evidence), computes a
raw genetic association score, normalises it 0-1 across all receptors,
and writes an output table that can be merged into the master
spreadsheet (same pattern as Script 04's merge step).

Pipeline:
  1. Read UniProt accessions from the master spreadsheet.
  2. Map UniProt -> Ensembl Gene ID via the UniProt REST API (cached).
  3. Query Open Targets for associatedDiseases per Ensembl ID (cached).
  4. Compute Ga_raw = rank-weighted mean of top-N disease association scores
     (rank 1 counts most, weights decay linearly to rank N).
  5. Min-max normalise Ga_raw -> Ga (0-1).
  6. Write data/genetic_association_scores.csv

Run:
    python scripts/pipeline/14_gene_association_scorer.py

Requires: requests, pandas, openpyxl  (already in your venv per handoff doc)
"""

import json
import time
from pathlib import Path

import pandas as pd
import requests

# --------------------------------------------------------------------------
# CONFIG - adjust paths if your folder layout differs
# --------------------------------------------------------------------------
PROJECT_ROOT = Path(__file__).resolve().parents[2]
MASTER_SPREADSHEET = PROJECT_ROOT / "data" / "OGPP_master_spreadsheet_v3.xlsx"
UNIPROT_ID_COLUMN = "UniProt accession ID"

CACHE_DIR = PROJECT_ROOT / "cache" / "opentargets"
MAPPING_CACHE = PROJECT_ROOT / "data" / "uniprot_to_ensembl.csv"
OUTPUT_CSV = PROJECT_ROOT / "data" / "genetic_association_scores.csv"

UNIPROT_API = "https://rest.uniprot.org/uniprotkb/{accession}.json"
OPENTARGETS_ENDPOINT = "https://api.platform.opentargets.org/api/v4/graphql"

TOP_N_DISEASES = 5          # how many top disease scores to average for Ga_raw
SLEEP_BETWEEN_CALLS = 1.0   # seconds, be polite to both APIs
PAGE_SIZE = 25              # associatedDiseases page size

OPENTARGETS_QUERY = """
query targetDiseases($ensemblId: String!) {
  target(ensemblId: $ensemblId) {
    id
    approvedSymbol
    associatedDiseases(page: {index: 0, size: %d}) {
      count
      rows {
        disease { id name }
        score
      }
    }
  }
}
""" % PAGE_SIZE


# --------------------------------------------------------------------------
# STEP 1 - UniProt -> Ensembl Gene ID mapping (cached to CSV)
# --------------------------------------------------------------------------
def load_or_build_ensembl_mapping(uniprot_ids: list[str]) -> pd.DataFrame:
    if MAPPING_CACHE.exists():
        print(f"[mapping] Using cached mapping: {MAPPING_CACHE}")
        return pd.read_csv(MAPPING_CACHE)

    print("[mapping] No cache found - querying UniProt for Ensembl Gene IDs...")
    records = []
    for acc in uniprot_ids:
        ensembl_id = None
        for attempt in range(3):  # retry transient network errors (DNS blips etc.)
            try:
                resp = requests.get(UNIPROT_API.format(accession=acc), timeout=15)
                resp.raise_for_status()
                entry = resp.json()
                for xref in entry.get("uniProtKBCrossReferences", []):
                    if xref.get("database") == "Ensembl":
                        for prop in xref.get("properties", []):
                            if prop.get("key") == "GeneId":
                                # UniProt includes a version suffix (e.g. ENSG00000187037.10)
                                # but Open Targets expects the unversioned base ID.
                                ensembl_id = prop.get("value").split(".")[0]
                                break
                    if ensembl_id:
                        break
                break  # success, no need to retry
            except requests.RequestException as e:
                print(f"  ! UniProt lookup failed for {acc} (attempt {attempt + 1}/3): {e}")
                if attempt < 2:
                    time.sleep(2)

        status = ensembl_id if ensembl_id else "NOT_FOUND"
        print(f"  {acc} -> {status}")
        records.append({"UniProt_ID": acc, "Ensembl_Gene_ID": ensembl_id})
        time.sleep(SLEEP_BETWEEN_CALLS)

    mapping_df = pd.DataFrame(records)
    MAPPING_CACHE.parent.mkdir(parents=True, exist_ok=True)
    mapping_df.to_csv(MAPPING_CACHE, index=False)
    print(f"[mapping] Saved mapping to {MAPPING_CACHE}")
    return mapping_df


# --------------------------------------------------------------------------
# STEP 2 - Query Open Targets for one Ensembl ID (cached per-gene)
# --------------------------------------------------------------------------
def query_opentargets(ensembl_id: str) -> dict | None:
    cache_file = CACHE_DIR / f"{ensembl_id}.json"
    if cache_file.exists():
        with open(cache_file, "r") as f:
            return json.load(f)

    try:
        resp = requests.post(
            OPENTARGETS_ENDPOINT,
            json={"query": OPENTARGETS_QUERY, "variables": {"ensemblId": ensembl_id}},
            timeout=20,
        )
        resp.raise_for_status()
        data = resp.json()
    except requests.RequestException as e:
        print(f"  ! Open Targets query failed for {ensembl_id}: {e}")
        return None

    CACHE_DIR.mkdir(parents=True, exist_ok=True)
    with open(cache_file, "w") as f:
        json.dump(data, f, indent=2)
    return data


# --------------------------------------------------------------------------
# STEP 3 - Parse response -> raw score + top disease names
# --------------------------------------------------------------------------
def parse_response(data: dict | None) -> dict:
    empty_result = {
        "OT_disease_count": 0,
        "OT_top_disease_1": None,
        "OT_top_disease_2": None,
        "OT_top_disease_3": None,
        "Ga_raw_score": 0.0,
        "Ga_flag": "No genetic evidence found",
    }

    if not data or "data" not in data or data["data"].get("target") is None:
        return empty_result

    target = data["data"]["target"]
    assoc = target.get("associatedDiseases", {}) or {}
    rows = assoc.get("rows", []) or []
    count = assoc.get("count", 0)

    if not rows:
        return empty_result

    # rows are already ranked by Open Targets (strongest first).
    # Weighted mean: rank 1 counts most, rank N counts least (linear decay).
    # e.g. for TOP_N_DISEASES=5: weights are [5, 4, 3, 2, 1]
    top_rows = rows[:TOP_N_DISEASES]
    scores = [r["score"] for r in top_rows if r.get("score") is not None]

    if scores:
        weights = list(range(len(scores), 0, -1))  # [5,4,3,2,1] or fewer if <5 rows
        ga_raw = sum(w * s for w, s in zip(weights, scores)) / sum(weights)
    else:
        ga_raw = 0.0

    top_names = [r["disease"]["name"] for r in rows[:3]] + [None, None, None]

    return {
        "OT_disease_count": count,
        "OT_top_disease_1": top_names[0],
        "OT_top_disease_2": top_names[1],
        "OT_top_disease_3": top_names[2],
        "Ga_raw_score": ga_raw,
        "Ga_flag": "OK" if ga_raw > 0 else "No genetic evidence found",
    }


# --------------------------------------------------------------------------
# STEP 4 - Min-max normalisation
# --------------------------------------------------------------------------
def normalise(series: pd.Series) -> pd.Series:
    lo, hi = series.min(), series.max()
    if hi == lo:
        return pd.Series([0.0] * len(series), index=series.index)
    return (series - lo) / (hi - lo)


# --------------------------------------------------------------------------
# MAIN
# --------------------------------------------------------------------------
def main():
    print(f"[load] Reading master spreadsheet: {MASTER_SPREADSHEET}")
    master = pd.read_excel(MASTER_SPREADSHEET)

    if UNIPROT_ID_COLUMN not in master.columns:
        raise ValueError(
            f"Column '{UNIPROT_ID_COLUMN}' not found. "
            f"Available columns: {list(master.columns)}"
        )

    uniprot_ids = master[UNIPROT_ID_COLUMN].dropna().astype(str).tolist()
    print(f"[load] {len(uniprot_ids)} receptors found.\n")

    mapping_df = load_or_build_ensembl_mapping(uniprot_ids)

    print("\n[query] Fetching Open Targets associations per receptor...")
    results = []
    for _, row in mapping_df.iterrows():
        uid, ensembl_id = row["UniProt_ID"], row["Ensembl_Gene_ID"]

        if pd.isna(ensembl_id) or not ensembl_id:
            print(f"  {uid}: no Ensembl ID mapped - skipping (Ga_flag=NO_MAPPING)")
            parsed = parse_response(None)
            parsed["Ga_flag"] = "NO_ENSEMBL_MAPPING"
        else:
            data = query_opentargets(ensembl_id)
            parsed = parse_response(data)
            print(f"  {uid} ({ensembl_id}): "
                  f"{parsed['OT_disease_count']} diseases, "
                  f"Ga_raw={parsed['Ga_raw_score']:.3f} [{parsed['Ga_flag']}]")
            time.sleep(SLEEP_BETWEEN_CALLS)

        parsed["UniProt_ID"] = uid
        parsed["Ensembl_Gene_ID"] = ensembl_id
        results.append(parsed)

    out_df = pd.DataFrame(results)
    out_df["Ga"] = normalise(out_df["Ga_raw_score"])

    col_order = [
        "UniProt_ID", "Ensembl_Gene_ID", "OT_disease_count",
        "OT_top_disease_1", "OT_top_disease_2", "OT_top_disease_3",
        "Ga_raw_score", "Ga", "Ga_flag",
    ]
    out_df = out_df[col_order]

    OUTPUT_CSV.parent.mkdir(parents=True, exist_ok=True)
    out_df.to_csv(OUTPUT_CSV, index=False)

    print(f"\n[done] Wrote {len(out_df)} rows to {OUTPUT_CSV}")
    n_flagged = (out_df["Ga_flag"] != "OK").sum()
    print(f"[summary] {n_flagged}/{len(out_df)} receptors had no genetic evidence "
          f"or no Ensembl mapping (Ga=0, flagged honestly rather than left blank).")
    print("\nNext step: merge this CSV into the master spreadsheet "
          "(extend Script 05 - spreadsheet_merger.py) using UniProt_ID as the join key.")


if __name__ == "__main__":
    main()