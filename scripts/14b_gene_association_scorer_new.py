"""
06_opentargets_scorer.py  (v2 -- disease-filtered)
OGPP -- Genetic Association (Ga) score via Open Targets

CHANGE FROM PREVIOUS VERSION:
The original version took associatedDiseases hits as-is. Reviewing the
actual output showed several receptors' top "disease" hits were not
diseases at all -- e.g. GPR26 -> "mathematical ability", GPR150 ->
"alcohol drinking", GPR153 -> "smoking initiation", GPR45 -> "hair color".
Open Targets' associatedDiseases endpoint returns ALL EFO terms with
genetic evidence, which includes behavioural traits and quantitative
phenotypes from GWAS, not just clinical diseases. Left unfiltered, Ga
was being diluted (or in some cases entirely driven) by trait
associations that have nothing to do with therapeutic relevance.

This version filters every disease hit by `therapeuticAreas` before it
is allowed to contribute to the rank-weighted score -- using the exact
same DISEASE_THERAPEUTIC_AREAS allow-list as
06_string_opentargets_scorer.py (the Dn script), so Dn and Ga are now
built from the same disease definition. That matters for interpretation:
any divergence you see between Dn and Ga from here on reflects a real
methodological difference (network proximity vs. direct genetic
evidence), not two components quietly using different notions of
"disease."

Everything else matches the original design:
  - UniProt -> Ensembl mapping (versioned ID bug already fixed: .split(".")[0])
  - Retry-with-backoff on transient failures (e.g. the GPR62/Q9BZJ7 DNS case)
  - Rank-weighted mean of top-5 QUALIFYING (disease-only) associations
    (rank 1 weight=5 ... rank 5 weight=1, linearly decaying)
  - Ga_raw_score (diagnostic) vs Ga (min-max normalized 0-1, feeds composite)
  - Ga_flag: OK / "No genetic evidence found" / NO_ENSEMBL_MAPPING

Usage:
    python 06_opentargets_scorer.py

Inputs:
    data/OGPP_master_spreadsheet_v5.xlsx   (must contain UniProt accession ID)

Outputs:
    data/genetic_association_scores.csv
    data/uniprot_to_ensembl.csv                    (cached mapping, reused by Dn script)
    cache/opentargets/<ensembl_id>.json
"""

import json
import time
import requests
import pandas as pd
from pathlib import Path

# ---------------------------------------------------------------------------
# Config
# ---------------------------------------------------------------------------

BASE_DIR = Path(__file__).resolve().parent.parent
DATA_DIR = BASE_DIR / "data"
CACHE_DIR = BASE_DIR / "cache"
OT_CACHE = CACHE_DIR / "opentargets"

MASTER_SPREADSHEET = DATA_DIR / "OGPP_master_spreadsheet_v5.xlsx"
ENSEMBL_MAP_FILE = DATA_DIR / "uniprot_to_ensembl.csv"
OUTPUT_CSV = DATA_DIR / "genetic_association_scores.csv"

UNIPROT_SEARCH_URL = "https://rest.uniprot.org/uniprotkb/search"
OPENTARGETS_URL = "https://api.platform.opentargets.org/api/v4/graphql"

TOP_N = 5                          # top-N qualifying diseases used for rank-weighting
RANK_WEIGHTS = [5, 4, 3, 2, 1]      # linearly decaying, rank 1 heaviest

MAX_RETRIES = 3
RETRY_BACKOFF_SECONDS = 2
REQUEST_SLEEP_SECONDS = 1.0

# Same allow-list as 06_string_opentargets_scorer.py -- keep these two
# lists identical. If you expand/correct one, update the other.
DISEASE_THERAPEUTIC_AREAS = {
    "EFO_0000408",   # disease
    "MONDO_0045024", # cancer or benign tumor
    "EFO_0005741",   # infectious disease
    "EFO_0000618",   # nervous system disease
    "EFO_0009605",   # pancreas disease
    "EFO_0010285",   # genetic disorder
    "OTAR_0000018",  # metabolic disease
}
# NOTE: verify/expand this ID list against the current Open Targets EFO
# therapeutic-area list before running -- these IDs shift between releases.
# Deliberately EXCLUDED on purpose: "EFO_0000651" (phenotype) and the
# measurement/trait branch -- this is what was letting "hair color" and
# "mathematical ability" through before.

OT_CACHE.mkdir(parents=True, exist_ok=True)


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def request_with_retry(method, url, **kwargs):
    last_err = None
    for attempt in range(1, MAX_RETRIES + 1):
        try:
            resp = requests.request(method, url, timeout=30, **kwargs)
            resp.raise_for_status()
            return resp
        except requests.exceptions.RequestException as e:
            last_err = e
            wait = RETRY_BACKOFF_SECONDS * attempt
            print(f"    Attempt {attempt}/{MAX_RETRIES} failed ({e}); retrying in {wait}s")
            time.sleep(wait)
    raise RuntimeError(f"All {MAX_RETRIES} attempts failed for {url}: {last_err}")


def uniprot_to_ensembl(uniprot_id, ensembl_cache_df):
    """Map a UniProt accession to its unversioned Ensembl gene ID, using the
    cached mapping file if present, otherwise a live UniProt lookup."""
    if ensembl_cache_df is not None:
        match = ensembl_cache_df.loc[ensembl_cache_df["uniprot_id"] == uniprot_id]
        if not match.empty and pd.notna(match.iloc[0]["ensembl_gene_id"]):
            return match.iloc[0]["ensembl_gene_id"]

    params = {
        "query": f"accession:{uniprot_id}",
        "fields": "xref_ensembl",
        "format": "json",
        "size": 1,
    }
    try:
        resp = request_with_retry("GET", UNIPROT_SEARCH_URL, params=params)
        raw = resp.json()
    except RuntimeError as e:
        print(f"    UniProt lookup failed for {uniprot_id}: {e}")
        return None

    results = raw.get("results", [])
    if not results:
        return None

    for xref in results[0].get("uniProtKBCrossReferences", []):
        if xref.get("database") == "Ensembl":
            for prop in xref.get("properties", []):
                if prop.get("key") == "GeneId":
                    # bug fixed previously: strip version suffix
                    # (ENSG00000187037.10 -> ENSG00000187037)
                    return prop.get("value", "").split(".")[0]
    return None


OPENTARGETS_QUERY = """
query ReceptorDiseases($ensemblId: String!) {
  target(ensemblId: $ensemblId) {
    associatedDiseases(page: {index: 0, size: 25}) {
      count
      rows {
        score
        disease {
          id
          name
          therapeuticAreas {
            id
          }
        }
      }
    }
  }
}
"""


def query_opentargets(ensembl_id):
    """Query Open Targets for a gene's associated diseases, using cache.
    Returns the raw response dict (unfiltered) -- filtering happens in
    compute_ga_raw so the cache stays reusable if the allow-list changes."""
    cache_file = OT_CACHE / f"{ensembl_id}.json"
    if cache_file.exists():
        return json.loads(cache_file.read_text())

    payload = {"query": OPENTARGETS_QUERY, "variables": {"ensemblId": ensembl_id}}
    resp = request_with_retry("POST", OPENTARGETS_URL, json=payload)
    raw = resp.json()

    cache_file.write_text(json.dumps(raw, indent=2))
    time.sleep(REQUEST_SLEEP_SECONDS)
    return raw


def is_qualifying_disease(disease_row):
    """True only if this associatedDiseases row maps to an actual disease
    therapeutic area -- excludes trait/phenotype/measurement hits."""
    areas = {a["id"] for a in disease_row.get("disease", {}).get("therapeuticAreas", [])}
    return bool(areas & DISEASE_THERAPEUTIC_AREAS)


def compute_ga_raw(ensembl_id):
    """
    Returns (ga_raw, flag, top_diseases[3], qualifying_count).
    flag is one of: OK, "No genetic evidence found", NO_ENSEMBL_MAPPING
    """
    if not ensembl_id:
        return 0.0, "NO_ENSEMBL_MAPPING", [], 0

    raw = query_opentargets(ensembl_id)
    target = raw.get("data", {}).get("target")
    if not target:
        return 0.0, "No genetic evidence found", [], 0

    all_rows = target.get("associatedDiseases", {}).get("rows", [])
    qualifying_rows = [r for r in all_rows if is_qualifying_disease(r)]

    if not qualifying_rows:
        # distinguishes "had trait hits but no real disease hits" from
        # a genuine zero -- still a genuine-zero for Ga purposes, but
        # worth noting in Notes/limitations if all_rows was non-empty
        note = "No genetic evidence found"
        if all_rows:
            note = "No genetic evidence found (only non-disease trait hits)"
        return 0.0, note, [], 0

    qualifying_rows.sort(key=lambda r: r["score"], reverse=True)
    top_rows = qualifying_rows[:TOP_N]

    weighted_sum = 0.0
    weight_total = 0.0
    for i, row in enumerate(top_rows):
        weight = RANK_WEIGHTS[i] if i < len(RANK_WEIGHTS) else 1
        weighted_sum += row["score"] * weight
        weight_total += weight

    ga_raw = weighted_sum / weight_total if weight_total else 0.0
    top_names = [r["disease"]["name"] for r in top_rows[:3]]

    return ga_raw, "OK", top_names, len(qualifying_rows)


def min_max_normalize(series):
    lo, hi = series.min(), series.max()
    if hi == lo:
        return series.apply(lambda x: 0.0)
    return (series - lo) / (hi - lo)


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    if ENSEMBL_MAP_FILE.exists():
        ensembl_cache_df = pd.read_csv(ENSEMBL_MAP_FILE)
        ensembl_cache_df.columns = ensembl_cache_df.columns.str.strip().str.lower()
    else:
        ensembl_cache_df = None

    df = pd.read_excel(MASTER_SPREADSHEET)
    id_col = "UniProt accession ID"
    gene_col = "Gene name"

    mapping_rows = []
    results = []

    for _, row in df.iterrows():
        uniprot_id = row[id_col]
        gene_name = row[gene_col]
        print(f"Processing {gene_name} ({uniprot_id}) ...")

        ensembl_id = uniprot_to_ensembl(uniprot_id, ensembl_cache_df)
        mapping_rows.append({"uniprot_id": uniprot_id, "gene_symbol": gene_name,
                              "ensembl_gene_id": ensembl_id})

        ga_raw, flag, top_diseases, qualifying_count = compute_ga_raw(ensembl_id)

        results.append({
            "UniProt accession ID": uniprot_id,
            "Gene name": gene_name,
            "Ensembl_Gene_ID": ensembl_id,
            "OT_disease_count": qualifying_count,
            "OT_top_disease_1": top_diseases[0] if len(top_diseases) > 0 else "",
            "OT_top_disease_2": top_diseases[1] if len(top_diseases) > 1 else "",
            "OT_top_disease_3": top_diseases[2] if len(top_diseases) > 2 else "",
            "Ga_raw_score": ga_raw,
            "Ga_flag": flag,
        })

    # persist/refresh the Ensembl mapping cache for reuse by the Dn script
    pd.DataFrame(mapping_rows).to_csv(ENSEMBL_MAP_FILE, index=False)

    out_df = pd.DataFrame(results)
    out_df["Ga"] = min_max_normalize(out_df["Ga_raw_score"])

    out_df.to_csv(OUTPUT_CSV, index=False)
    print(f"\nWritten: {OUTPUT_CSV}")
    print(f"Written: {ENSEMBL_MAP_FILE} (mapping cache, reused by Dn script)")
    print(out_df.sort_values("Ga", ascending=False).to_string(index=False))


if __name__ == "__main__":
    main()
    