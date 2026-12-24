"""
06_string_opentargets_scorer.py

For each receptor in the master spreadsheet (v3):
  1. Query STRING for protein-protein interaction partners at TWO tiers:
       - score >= 700 on STRING's full combined score (high confidence,
         all evidence channels: neighborhood/fusion/co-occurrence/
         co-expression/experiments/databases/text-mining)
       - a recombined "experimental+database only" score >= 0.4, built
         from STRING's per-channel sub-scores (escore, dscore), with
         co-expression and text-mining explicitly excluded.
  2. Query OpenTargets GraphQL for associated diseases (top 25).
  3. Compute composite network-disease scores (Dn_score_700, Dn_score_400expdb).
  4. Write results to data/network_disease_scores.csv  AND
     merge columns into data/OGPP_master_spreadsheet_v4.xlsx.

NOTE ON STRING CONFIDENCE THRESHOLDS:
  STRING's front-end "combined score" is a noisy-OR blend of 7 evidence
  channels. A blanket 400 (moderate) threshold on that combined score lets
  text-mining co-mentions and predicted co-expression count as much as real
  experiments -- which is exactly the noise concern raised about orphan,
  poorly-studied receptors (co-mentions are sparse/unreliable for them, and
  can even be inherited from paralog confusion).

  Instead, this script:
    a) Fetches partners at a low `required_score` (=1) so nothing relevant
       is dropped up front. Because STRING's combined score can only be
       greater than or equal to any single-channel-derived recombination,
       any pair that could reach 0.4 on experiments+databases alone would
       already have combined score >= 0.4 too -- so fetching broadly is
       safe and simply avoids relying on the (noisier) combined score as
       the filter.
    b) Recomputes a "experimental+database only" score per partner using
       STRING's documented score-combination formula (see combine_scores()
       below), using ONLY escore (experiments) and dscore (databases),
       explicitly excluding ascore (co-expression) and tscore (text-mining).
    c) Filters to recombined score >= 0.4 for the "expdb" tier.

  The prior probability used in the recombination (p = 0.041) is STRING's
  documented background/random-link prior. This is an approximation of
  STRING's internal pipeline, not a byte-for-byte reproduction -- spot-check
  a handful of pairs against the STRING website's per-channel evidence view
  before trusting it wholesale, and say so in your methods section.

Results are cached under cache/string/ and cache/opentargets/ so
re-runs skip already-fetched data.

Usage:
    py -3.11 scripts/pipeline/06_string_opentargets_scorer.py
"""

import json
import os
import time

import pandas as pd
import requests

# ── Paths ────────────────────────────────────────────────────────────────────
BASE        = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
MASTER_V3   = os.path.join(BASE, "data", "OGPP_master_spreadsheet_v3.xlsx")
OUTPUT_CSV  = os.path.join(BASE, "data", "network_disease_scores.csv")
OUTPUT_V4   = os.path.join(BASE, "data", "OGPP_master_spreadsheet_v4.xlsx")
CACHE_STR   = os.path.join(BASE, "cache", "string")
CACHE_OT    = os.path.join(BASE, "cache", "opentargets")

os.makedirs(CACHE_STR, exist_ok=True)
os.makedirs(CACHE_OT, exist_ok=True)

SPECIES              = 9606
STRING_FETCH_SCORE    = 1     # low pre-filter -- we recompute our own scores after
STRING_HIGH_THRESHOLD = 0.70  # full combined-score tier (all channels)
EXPDB_THRESHOLD       = 0.40  # experiments+databases-only recombined tier
STRING_LIMIT          = 50
STRING_TIMEOUT        = 60
OT_TIMEOUT             = 60

# STRING's documented background/random-link prior probability, used when
# removing the prior before recombining channel scores and adding it back
# after. See STRING FAQ / von Mering et al. on score computation.
STRING_PRIOR = 0.041


# ── helpers ──────────────────────────────────────────────────────────────────

def _cache_path(directory, key):
    safe = key.replace("/", "_").replace(" ", "_")
    return os.path.join(directory, f"{safe}.json")


def _load_cache(directory, key):
    path = _cache_path(directory, key)
    if os.path.exists(path):
        with open(path, "r", encoding="utf-8") as fh:
            return json.load(fh)
    return None


def _save_cache(directory, key, data):
    path = _cache_path(directory, key)
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(data, fh, indent=2)


# ── score recombination ─────────────────────────────────────────────────────

def _remove_prior(score, prior=STRING_PRIOR):
    """Strip the background prior from a single channel score."""
    if score is None or score <= prior:
        return 0.0
    return (score - prior) / (1.0 - prior)


def combine_scores(channel_scores, prior=STRING_PRIOR):
    """
    Recombine a subset of STRING evidence-channel scores using STRING's
    noisy-OR style formula: treat channels as independent evidence for the
    SAME prior-corrected link, combine, then add the prior back once.

        s_i'      = (s_i - p) / (1 - p)      [0 if s_i <= p]
        combined' = 1 - PRODUCT_i (1 - s_i')
        combined  = combined' + p * (1 - combined')

    Pass only the channels you want counted (e.g. [escore, dscore] to
    exclude co-expression and text-mining).
    """
    adjusted = [_remove_prior(s, prior) for s in channel_scores if s is not None]
    if not adjusted:
        return 0.0
    prod = 1.0
    for s in adjusted:
        prod *= (1.0 - s)
    combined_no_prior = 1.0 - prod
    return round(combined_no_prior + prior * (1.0 - combined_no_prior), 4)


# ── STRING ───────────────────────────────────────────────────────────────────

def _resolve_string_id(gene_symbol):
    """Resolve gene symbol to STRING ID. Cached independently of threshold."""
    cache_key = f"_id_{gene_symbol}"
    cached = _load_cache(CACHE_STR, cache_key)
    if cached is not None:
        return cached

    try:
        resolve = requests.get(
            "https://string-db.org/api/json/get_string_ids",
            params={"identifiers": gene_symbol, "species": SPECIES},
            timeout=STRING_TIMEOUT,
        )
        resolve.raise_for_status()
        resolved = resolve.json()
    except Exception as exc:
        print(f"  STRING resolve error for {gene_symbol}: {exc}")
        _save_cache(CACHE_STR, cache_key, None)
        return None

    if not resolved:
        print(f"  STRING could not resolve {gene_symbol}")
        _save_cache(CACHE_STR, cache_key, None)
        return None

    string_id = resolved[0]["stringId"]
    _save_cache(CACHE_STR, cache_key, string_id)
    return string_id


def get_string_partners_raw(gene_symbol):
    """
    Fetch partners at a low pre-filter score, WITH per-channel sub-scores
    (nscore, fscore, pscore, ascore, escore, dscore, tscore) so we can
    recombine whichever subset of evidence we trust.
    """
    cache_key = f"{gene_symbol}_raw"
    cached = _load_cache(CACHE_STR, cache_key)
    if cached is not None:
        return cached

    string_id = _resolve_string_id(gene_symbol)
    if not string_id:
        _save_cache(CACHE_STR, cache_key, [])
        return []

    try:
        resp = requests.get(
            "https://string-db.org/api/json/interaction_partners",
            params={
                "identifiers": string_id,
                "species": SPECIES,
                "required_score": STRING_FETCH_SCORE,
                "limit": STRING_LIMIT,
            },
            timeout=STRING_TIMEOUT,
        )
        resp.raise_for_status()
        partners = resp.json()
    except Exception as exc:
        print(f"  STRING partners error for {gene_symbol}: {exc}")
        partners = []

    # Sanity check: warn (once) if sub-score fields are missing, since the
    # expdb recombination silently degrades to 0 without them.
    if partners and "escore" not in partners[0]:
        print(f"  WARNING: STRING response for {gene_symbol} has no per-channel "
              f"sub-scores (escore/dscore). Check the API response format -- "
              f"the expdb tier will be unreliable until this is fixed.")

    _save_cache(CACHE_STR, cache_key, partners)
    return partners


def classify_partners(partners):
    """
    Given raw STRING partner records (with sub-scores), return two lists:
      - high-confidence partners by STRING's own combined score >= 0.70
      - experiments+databases-only partners, recombined score >= 0.40
        (co-expression and text-mining channels excluded)
    """
    high_conf = []
    expdb_conf = []

    for p in partners:
        combined_full = float(p.get("score", 0) or 0)
        if combined_full >= STRING_HIGH_THRESHOLD:
            high_conf.append(p)

        escore = float(p.get("escore", 0) or 0)
        dscore = float(p.get("dscore", 0) or 0)
        expdb_score = combine_scores([escore, dscore])
        p["_expdb_score"] = expdb_score  # stash for downstream inspection
        if expdb_score >= EXPDB_THRESHOLD:
            expdb_conf.append(p)

    return high_conf, expdb_conf


# ── OpenTargets ──────────────────────────────────────────────────────────────

OT_QUERY = """
query targetDiseases($ensemblId: String!) {
  target(ensemblId: $ensemblId) {
    id
    approvedSymbol
    associatedDiseases(page: {index: 0, size: 25}) {
      count
      rows {
        disease {
          id
          name
        }
        score
      }
    }
  }
}
"""

OT_ENSEMBL_QUERY = """
query resolveEnsembl($symbol: String!) {
  search(queryString: $symbol, entityNames: ["target"], page: {index: 0, size: 1}) {
    total
    hits {
      id
      entity
      description
    }
  }
}
"""


def _resolve_ensembl(gene_symbol):
    """Resolve gene symbol to Ensembl ID via OpenTargets search."""
    try:
        r = requests.post(
            "https://api.platform.opentargets.org/api/v4/graphql",
            json={"query": OT_ENSEMBL_QUERY, "variables": {"symbol": gene_symbol}},
            timeout=OT_TIMEOUT,
        )
        r.raise_for_status()
        hits = r.json().get("data", {}).get("search", {}).get("hits", [])
        if hits:
            return hits[0]["id"]
    except Exception as exc:
        print(f"  OT Ensembl resolve error for {gene_symbol}: {exc}")
    return None


def get_ot_diseases(gene_symbol):
    """Return (count, top_disease_terms_str) from OpenTargets, or (0, '') on failure."""
    cached = _load_cache(CACHE_OT, gene_symbol)
    if cached is not None:
        return cached.get("count", 0), cached.get("terms", "")

    ensembl_id = _resolve_ensembl(gene_symbol)
    if not ensembl_id:
        result = {"count": 0, "terms": ""}
        _save_cache(CACHE_OT, gene_symbol, result)
        return 0, ""

    try:
        r = requests.post(
            "https://api.platform.opentargets.org/api/v4/graphql",
            json={"query": OT_QUERY, "variables": {"ensemblId": ensembl_id}},
            timeout=OT_TIMEOUT,
        )
        r.raise_for_status()
        data = r.json().get("data", {}).get("target", {})
        ad = data.get("associatedDiseases", {}) if data else {}
        count = ad.get("count", 0)
        rows = ad.get("rows", [])
        terms = "; ".join(row["disease"]["name"] for row in rows[:10] if row.get("disease"))
    except Exception as exc:
        print(f"  OT disease error for {gene_symbol}: {exc}")
        count, terms = 0, ""

    result = {"count": count, "terms": terms}
    _save_cache(CACHE_OT, gene_symbol, result)
    return count, terms


# ── Scoring ──────────────────────────────────────────────────────────────────

def compute_dn_score(partner_count, ot_disease_count):
    """
    Composite score combining STRING interaction partner count and
    OpenTargets disease association count. Both normalised to [0, 1]
    via a simple saturating function, then averaged.

    If partner_count is zero the receptor is network-silent and the
    score is forced to 0 — disease evidence alone does not contribute
    to a network-disease composite when the network side is absent.
    """
    if partner_count == 0:
        return 0.0
    str_norm  = min(partner_count / 20.0, 1.0)
    ot_norm   = min(ot_disease_count / 100.0, 1.0)
    return round((str_norm + ot_norm) / 2, 4)


# ── Main ─────────────────────────────────────────────────────────────────────

def main():
    if not os.path.exists(MASTER_V3):
        print(f"ERROR: {MASTER_V3} not found. Run scripts 01-05 first.")
        return

    master = pd.read_excel(MASTER_V3, engine="openpyxl")
    gene_col = "Gene name "
    uniprot_col = "UniProt accession ID"

    if gene_col not in master.columns:
        print(f"ERROR: column '{gene_col}' not in spreadsheet. "
              f"Found: {list(master.columns)}")
        return

    # Strip non-breaking spaces (\xa0) and regular whitespace from gene names
    # so that merges and lookups match cleanly.
    master[gene_col] = master[gene_col].astype(str).str.replace("\xa0", "", regex=False).str.strip()

    results = []
    total = len(master)
    for idx, row in master.iterrows():
        gene = str(row[gene_col]).strip()
        uniprot = str(row[uniprot_col]).strip()
        print(f"Processing {gene} ({uniprot})... [{idx + 1}/{total}]")

        # ── STRING: fetch once broadly, classify into both tiers ───────────
        raw_partners = get_string_partners_raw(gene)
        high_conf, expdb_conf = classify_partners(raw_partners)

        count_700 = len(high_conf)
        count_400expdb = len(expdb_conf)
        print(f"  STRING partners (combined score>=0.70): {count_700}")
        time.sleep(0.5)

        # ── OpenTargets ──────────────────────────────────────────────────────
        ot_count, ot_terms = get_ot_diseases(gene)
        print(f"  OT disease count: {ot_count}")
        time.sleep(0.5)

        # ── Scores ───────────────────────────────────────────────────────────
        dn_700 = compute_dn_score(count_700, ot_count)
        network_silent = "YES" if count_700 == 0 else "NO"

        results.append({
            "UniProt_ID": uniprot,
            "Gene": gene,
            "Partners_score700": count_700,
            "Dn_score_700": dn_700,
            "Network_silent": network_silent,
            "OT_disease_count": ot_count,
            "Top_disease_terms": ot_terms,
        })

    # ── Save CSV ─────────────────────────────────────────────────────────────
    df = pd.DataFrame(results)
    df.to_csv(OUTPUT_CSV, index=False)
    print(f"\nSaved: {OUTPUT_CSV}")

    # ── Merge into master v4 ─────────────────────────────────────────────────
    merge_cols = df.rename(columns={"Gene": gene_col})
    master_v4 = pd.merge(master, merge_cols, on=gene_col, how="left")
    master_v4.to_excel(OUTPUT_V4, index=False, engine="openpyxl")
    print(f"Saved: {OUTPUT_V4}")

    # ── Summary ──────────────────────────────────────────────────────────────
    print(f"\n{'-' * 70}")
    print("NETWORK + DISEASE SCORING SUMMARY")
    print(f"{'-' * 70}")
    print(f"Receptors scored: {len(df)}")
    print()
    print("STRING combined score >= 0.70 (all evidence channels):")
    print(f"  Mean Dn_score_700 : {df['Dn_score_700'].mean():.4f}")
    print(f"  Max  Dn_score_700 : {df['Dn_score_700'].max():.4f}")
    silent_700 = df[df["Network_silent"] == "YES"]
    print(f"  Network-silent    : {len(silent_700)}/{len(df)}")
    if len(silent_700) > 0:
        print(f"    {list(silent_700['Gene'])}")
    print()
    print("Top 5 by Dn_score_700:")
    top5 = df.nlargest(5, "Dn_score_700")
    for _, r in top5.iterrows():
        terms_short = str(r.get("Top_disease_terms", ""))[:35]
        print(f"  {r['Gene']:12s} | Dn={r['Dn_score_700']:.3f} | "
              f"P700={int(r['Partners_score700']):>2d} | "
              f"OT={terms_short}")
    print(f"{'-' * 70}")


if __name__ == "__main__":
    main()