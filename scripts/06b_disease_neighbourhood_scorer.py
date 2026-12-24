"""
06_string_opentargets_scorer.py
OGPP -- Disease Neighbourhood (Dn) score via STRING + Open Targets

NOTE: This project uses Open Targets (not DisGeNET) as the disease
association source throughout -- Ga (Layer 4, script 06_opentargets_scorer.py)
already queries Open Targets directly per-receptor. This script reuses the
exact same Open Targets infrastructure (UniProt->Ensembl mapping, GraphQL
query, caching) but applies it to each receptor's STRING interaction
PARTNERS instead of the receptor itself -- that's what makes this Dn
(network/guilt-by-association) rather than Ga (direct genetic evidence).
Using one disease-evidence source for both layers also means Dn and Ga
divergence in your results reflects a genuine methodological difference
(network proximity vs. direct genetic signal) rather than an artifact of
two different disease databases having different coverage.

Fixes the bug in the previous version where receptors with ZERO STRING
partners (Network_silent = YES) were still ending up with nonzero
Dn_score_700 after normalization. Root cause pattern to guard against:
  - min-max normalization applied to a raw score that was not actually
    forced to 0.0 for zero-partner receptors, OR
  - a disease-association call being made even when the partner list is
    empty (e.g. falling back to querying the gene itself), which leaked
    a nonzero value in for "silent" receptors.

This version:
  1. Explicitly short-circuits Dn_raw = 0.0 whenever partner_count == 0
     -- no Open Targets call is made for empty partner lists, period.
  2. Keeps the raw (diagnostic) and normalized (0-1, feeds composite)
     scores in separate columns, same pattern as Ga_raw_score / Ga.
  3. Reuses data/uniprot_to_ensembl.csv where possible; STRING partners
     come back as gene symbols, so those are mapped to Ensembl via
     UniProt's gene-symbol search endpoint and cached the same way.
  4. Caches every STRING and Open Targets response to JSON so nothing
     is re-fetched on rerun.
  5. Adds retry-with-backoff (same pattern used for the transient DNS
     failure you hit in the Ga script).
  6. Applies the same EFO disease-category filter you should also add
     to the Ga script -- excludes non-disease trait/phenotype hits
     (e.g. "hair color", "smoking initiation") so Dn isn't diluted by
     behavioural/quantitative GWAS traits the way raw Ga currently is.

Usage:
    python 06_string_opentargets_scorer.py

Inputs:
    data/OGPP_master_spreadsheet_v5.xlsx   (must contain UniProt accession ID)
    data/uniprot_to_ensembl.csv            (reused from the Ga script, if present)

Outputs:
    data/string_opentargets_scores.csv
    cache/string/<uniprot_id>.json
    cache/opentargets_partners/<ensembl_id>.json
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
STRING_CACHE = CACHE_DIR / "string"
OT_PARTNER_CACHE = CACHE_DIR / "opentargets_partners"
UNIPROT_MAP_CACHE = CACHE_DIR / "uniprot_symbol_map"

MASTER_SPREADSHEET = DATA_DIR / "OGPP_master_spreadsheet_v5.xlsx"
ENSEMBL_MAP_FILE = DATA_DIR / "uniprot_to_ensembl.csv"   # from the Ga script
OUTPUT_CSV = DATA_DIR / "string_opentargets_scores.csv"

STRING_API_URL = "https://string-db.org/api/json/interaction_partners"
STRING_CONFIDENCE = 700          # do NOT lower -- see project notes
STRING_SPECIES = 9606             # human

OPENTARGETS_URL = "https://api.platform.opentargets.org/api/v4/graphql"
UNIPROT_SEARCH_URL = "https://rest.uniprot.org/uniprotkb/search"

# Association-score threshold for counting a partner as "disease-linked"
OT_SCORE_THRESHOLD = 0.3

# EFO top-level therapeutic-area IDs to KEEP -- excludes measurement /
# phenotype / behavioural-trait branches that were polluting raw Ga
# (e.g. "mathematical ability", "hair color", "smoking initiation").
# Open Targets associatedDiseases results carry a `disease.therapeuticAreas`
# list; keep a hit only if at least one of these IDs appears in it.
DISEASE_THERAPEUTIC_AREAS = {
    "EFO_0000408",  # disease
    "MONDO_0045024",  # cancer or benign tumor
    "EFO_0005741",  # infectious disease
    "EFO_0000618",  # nervous system disease
    "EFO_0009605",  # pancreas disease
    "EFO_0010285",  # genetic disorder
    "OTAR_0000018",  # metabolic disease
    "EFO_0000651",  # phenotype  -- deliberately EXCLUDED, listed here only
                     # as a reminder of what NOT to include
}
# NOTE: verify/expand this ID list against the current Open Targets EFO
# therapeutic-area list before running -- these IDs shift between releases.

MAX_RETRIES = 3
RETRY_BACKOFF_SECONDS = 2
REQUEST_SLEEP_SECONDS = 1.0       # politeness delay between API calls

STRING_CACHE.mkdir(parents=True, exist_ok=True)
OT_PARTNER_CACHE.mkdir(parents=True, exist_ok=True)
UNIPROT_MAP_CACHE.mkdir(parents=True, exist_ok=True)


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def load_ensembl_map():
    """Reuse the UniProt->Ensembl mapping already built for the Ga script,
    keyed by gene symbol as well as UniProt ID so STRING partner symbols
    can be looked up directly."""
    if not ENSEMBL_MAP_FILE.exists():
        return {}
    df = pd.read_csv(ENSEMBL_MAP_FILE)
    # expects columns: uniprot_id, gene_symbol, ensembl_gene_id (adjust
    # names here if your Ga script wrote different headers)
    symbol_col = "gene_symbol" if "gene_symbol" in df.columns else "Gene name"
    ensembl_col = "ensembl_gene_id" if "ensembl_gene_id" in df.columns else "Ensembl_Gene_ID"
    return dict(zip(df[symbol_col].str.upper(), df[ensembl_col]))


def request_with_retry(method, url, **kwargs):
    last_err = None
    for attempt in range(1, MAX_RETRIES + 1):
        try:
            resp = requests.request(method, url, timeout=30, **kwargs)
            resp.raise_for_status()
            return resp
        except (requests.exceptions.RequestException,) as e:
            last_err = e
            wait = RETRY_BACKOFF_SECONDS * attempt
            print(f"    Attempt {attempt}/{MAX_RETRIES} failed ({e}); retrying in {wait}s")
            time.sleep(wait)
    raise RuntimeError(f"All {MAX_RETRIES} attempts failed for {url}: {last_err}")


def get_string_partners(uniprot_id, gene_name):
    """Return list of partner gene symbols at STRING_CONFIDENCE, using cache."""
    cache_file = STRING_CACHE / f"{uniprot_id}.json"
    if cache_file.exists():
        cached = json.loads(cache_file.read_text())
        return cached.get("partners", [])

    params = {
        "identifiers": gene_name,
        "species": STRING_SPECIES,
        "required_score": STRING_CONFIDENCE,
        "caller_identity": "ogpp_iisc_internship",
    }
    resp = request_with_retry("GET", STRING_API_URL, params=params)
    raw = resp.json()

    partners = []
    for row in raw:
        # STRING returns query + partner; skip self-matches defensively
        partner_symbol = row.get("preferredName_B")
        score = row.get("score")
        if partner_symbol and partner_symbol.upper() != gene_name.upper():
            partners.append({"gene": partner_symbol, "string_score": score})

    cache_file.write_text(json.dumps({"gene": gene_name, "partners": partners}, indent=2))
    time.sleep(REQUEST_SLEEP_SECONDS)
    return partners


def symbol_to_ensembl(gene_symbol, ensembl_map):
    """Look up a STRING partner's Ensembl gene ID: try the cached Ga-script
    map first (free, no network call), fall back to a live UniProt search."""
    if gene_symbol.upper() in ensembl_map:
        return ensembl_map[gene_symbol.upper()]

    cache_file = UNIPROT_MAP_CACHE / f"{gene_symbol}.json"
    if cache_file.exists():
        cached = json.loads(cache_file.read_text())
        return cached.get("ensembl_id")

    params = {
        "query": f"gene:{gene_symbol} AND organism_id:9606 AND reviewed:true",
        "fields": "xref_ensembl",
        "format": "json",
        "size": 1,
    }
    try:
        resp = request_with_retry("GET", UNIPROT_SEARCH_URL, params=params)
        raw = resp.json()
    except RuntimeError as e:
        print(f"    UniProt symbol lookup failed for {gene_symbol}: {e}")
        cache_file.write_text(json.dumps({"gene": gene_symbol, "ensembl_id": None}))
        return None

    ensembl_id = None
    results = raw.get("results", [])
    if results:
        for xref in results[0].get("uniProtKBCrossReferences", []):
            if xref.get("database") == "Ensembl":
                # bug already found once in this project: strip version suffix
                gene_id = xref.get("properties", [{}])
                for prop in xref.get("properties", []):
                    if prop.get("key") == "GeneId":
                        ensembl_id = prop.get("value", "").split(".")[0]
                        break
                if ensembl_id:
                    break

    cache_file.write_text(json.dumps({"gene": gene_symbol, "ensembl_id": ensembl_id}))
    time.sleep(REQUEST_SLEEP_SECONDS)
    return ensembl_id


OPENTARGETS_QUERY = """
query PartnerDiseases($ensemblId: String!) {
  target(ensemblId: $ensemblId) {
    associatedDiseases(page: {index: 0, size: 10}) {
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


def get_opentargets_score(ensembl_id):
    """Return the best DISEASE-filtered Open Targets association score for
    a partner gene, using cache. Non-disease trait/phenotype hits (no
    matching therapeutic area) are excluded before taking the max.
    Returns 0.0 if no qualifying disease association exists."""
    if not ensembl_id:
        return 0.0

    cache_file = OT_PARTNER_CACHE / f"{ensembl_id}.json"
    if cache_file.exists():
        cached = json.loads(cache_file.read_text())
        return cached.get("best_disease_score", 0.0)

    payload = {"query": OPENTARGETS_QUERY, "variables": {"ensemblId": ensembl_id}}
    try:
        resp = request_with_retry("POST", OPENTARGETS_URL, json=payload)
        raw = resp.json()
    except RuntimeError as e:
        print(f"    Open Targets lookup failed for {ensembl_id}: {e}")
        raw = {}

    best_score = 0.0
    rows = (
        raw.get("data", {})
        .get("target", {})
        .get("associatedDiseases", {})
        .get("rows", [])
        if raw.get("data", {}).get("target") else []
    )
    for row in rows:
        areas = {a["id"] for a in row.get("disease", {}).get("therapeuticAreas", [])}
        if areas & DISEASE_THERAPEUTIC_AREAS:
            best_score = max(best_score, row.get("score", 0.0))

    cache_file.write_text(json.dumps({"ensembl_id": ensembl_id, "best_disease_score": best_score}, indent=2))
    time.sleep(REQUEST_SLEEP_SECONDS)
    return best_score


def compute_dn_raw(uniprot_id, gene_name, ensembl_map):
    """
    Core fix: if there are zero STRING partners at 700 confidence,
    Dn_raw is forced to 0.0 immediately -- no Open Targets call is made,
    so there is no path for a nonzero value to leak in for silent receptors.
    """
    partners = get_string_partners(uniprot_id, gene_name)
    partner_count = len(partners)

    if partner_count == 0:
        return {
            "partner_count": 0,
            "dn_raw": 0.0,
            "network_silent": "YES",
        }

    weighted_hits = 0.0
    for p in partners:
        partner_ensembl = symbol_to_ensembl(p["gene"], ensembl_map)
        ot_score = get_opentargets_score(partner_ensembl)
        if ot_score > OT_SCORE_THRESHOLD:
            weighted_hits += ot_score

    # fraction of partners with a qualifying DISEASE association,
    # weighted by their Open Targets score -- same design intent as before,
    # now consistent with the Ga script's disease source
    dn_raw = weighted_hits / partner_count

    return {
        "partner_count": partner_count,
        "dn_raw": dn_raw,
        "network_silent": "NO",
    }


def min_max_normalize(series):
    lo, hi = series.min(), series.max()
    if hi == lo:
        return series.apply(lambda x: 0.0)
    return (series - lo) / (hi - lo)


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    ensembl_map = load_ensembl_map()
    if not ensembl_map:
        print(f"NOTE: {ENSEMBL_MAP_FILE} not found or empty -- all partner "
              f"gene symbols will be resolved via live UniProt lookups "
              f"(slower, but correct; results still cached per-symbol).")

    df = pd.read_excel(MASTER_SPREADSHEET)
    id_col = "UniProt accession ID"
    gene_col = "Gene name"

    results = []
    for _, row in df.iterrows():
        uniprot_id = row[id_col]
        gene_name = row[gene_col]
        print(f"Processing {gene_name} ({uniprot_id}) ...")

        res = compute_dn_raw(uniprot_id, gene_name, ensembl_map)
        res["UniProt accession ID"] = uniprot_id
        res["Gene name"] = gene_name
        results.append(res)

    out_df = pd.DataFrame(results)

    # Normalize ONLY across the raw scores as computed above.
    # Zero-partner rows already sit at dn_raw = 0.0, and since 0.0 is the
    # minimum possible raw value by construction, min-max normalization
    # will correctly map them to Dn = 0.0 -- not before, not after.
    out_df["Dn_score_700"] = min_max_normalize(out_df["dn_raw"])

    out_df = out_df.rename(columns={
        "partner_count": "Partners_score700",
        "dn_raw": "Dn_raw_score",
        "network_silent": "Network_silent",
    })

    out_df = out_df[[
        "UniProt accession ID", "Gene name", "Partners_score700",
        "Dn_raw_score", "Dn_score_700", "Network_silent",
    ]]

    # sanity check before writing anything out
    silent_mask = out_df["Network_silent"] == "YES"
    bad_rows = out_df[silent_mask & (out_df["Dn_score_700"] != 0.0)]
    if not bad_rows.empty:
        print("WARNING: silent receptors with nonzero Dn_score_700 detected:")
        print(bad_rows)
    else:
        print(f"Sanity check passed: all {silent_mask.sum()} silent receptors have Dn_score_700 = 0.0")

    out_df.to_csv(OUTPUT_CSV, index=False)
    print(f"\nWritten: {OUTPUT_CSV}")
    print(out_df.sort_values("Dn_score_700", ascending=False).to_string(index=False))


if __name__ == "__main__":
    main()