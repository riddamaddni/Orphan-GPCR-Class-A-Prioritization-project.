"""
07_silent_receptor_diagnostic.py

Purpose: for the receptors flagged "network silent" by script 06, work out
whether that's real biological silence or a gene-symbol resolution failure
before you spend time interpreting it as a finding.

For each silent receptor this script:
  1. Re-checks whether STRING resolved the gene SYMBOL at all
     (cache/string/_id_<gene>.json).
  2. Re-tries resolution using the UniProt ACCESSION instead of the symbol
     (STRING accepts UniProt IDs directly and this sidesteps alias/synonym
     mismatches that gene-symbol lookups are prone to, e.g. MRGPR-family
     names, GPR- numeric aliases, deprecated HGNC symbols).
  3. If the UniProt-based resolution succeeds where the symbol failed,
     re-fetches partners under that identifier so you don't lose real data
     to a naming mismatch.
  4. Produces a clean report: RESOLUTION_FAILURE (fixed) vs GENUINE_SILENCE
     (STRING resolved the protein fine, it just has no partners meeting
     the threshold you asked for).

Run this AFTER script 06 has populated data/network_disease_scores.csv
and cache/string/.

Usage:
    py -3.11 scripts/pipeline/07_silentreceptor_check.py
"""

import json
import os

import pandas as pd
import requests

BASE        = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
MASTER_V3   = os.path.join(BASE, "data", "OGPP_master_spreadsheet_v3.xlsx")
SCORES_CSV  = os.path.join(BASE, "data", "network_disease_scores.csv")
OUTPUT_CSV  = os.path.join(BASE, "data", "silent_receptor_diagnostic.csv")
CACHE_STR   = os.path.join(BASE, "cache", "string")

SPECIES = 9606
TIMEOUT = 60


def _cache_path(key):
    safe = key.replace("/", "_").replace(" ", "_")
    return os.path.join(CACHE_STR, f"{safe}.json")


def _load_cache(key):
    path = _cache_path(key)
    if os.path.exists(path):
        with open(path, "r", encoding="utf-8") as fh:
            return json.load(fh)
    return None


def resolve_by_symbol(gene_symbol):
    """What script 06 already tried. Returns stringId or None."""
    return _load_cache(f"_id_{gene_symbol}")


def resolve_by_uniprot(uniprot_id):
    """Fresh attempt: resolve using the UniProt accession instead of symbol."""
    try:
        r = requests.get(
            "https://string-db.org/api/json/get_string_ids",
            params={"identifiers": uniprot_id, "species": SPECIES},
            timeout=TIMEOUT,
        )
        r.raise_for_status()
        resolved = r.json()
    except Exception as exc:
        print(f"  UniProt resolve error for {uniprot_id}: {exc}")
        return None

    if not resolved:
        return None
    return resolved[0]["stringId"]


def fetch_partners_for_id(string_id, required_score=1):
    """Fetch raw partner records (with sub-scores) for a resolved STRING id."""
    try:
        r = requests.get(
            "https://string-db.org/api/json/interaction_partners",
            params={
                "identifiers": string_id,
                "species": SPECIES,
                "required_score": required_score,
                "limit": 50,
            },
            timeout=TIMEOUT,
        )
        r.raise_for_status()
        return r.json()
    except Exception as exc:
        print(f"  Partner fetch error for {string_id}: {exc}")
        return []


def main():
    if not os.path.exists(SCORES_CSV):
        print(f"ERROR: {SCORES_CSV} not found. Run script 06 first.")
        return
    if not os.path.exists(MASTER_V3):
        print(f"ERROR: {MASTER_V3} not found.")
        return

    scores = pd.read_csv(SCORES_CSV)
    master = pd.read_excel(MASTER_V3, engine="openpyxl")

    # Silent = zero partners at the 700 combined-score tier.
    silent = scores[scores["Partners_score700"] == 0].copy()
    print(f"Investigating {len(silent)} network-silent receptors...\n")

    gene_col = "Gene name "
    uniprot_col = "UniProt accession ID"
    master[gene_col] = master[gene_col].astype(str).str.replace("\xa0", "", regex=False).str.strip()

    rows = []
    for _, row in silent.iterrows():
        gene = row["Gene"]
        uniprot = row["UniProt_ID"]
        print(f"Checking {gene} ({uniprot})...")

        symbol_id = resolve_by_symbol(gene)
        if symbol_id:
            # Symbol resolved fine in script 06 -- this is genuine silence,
            # not a naming problem.
            rows.append({
                "Gene": gene, "UniProt_ID": uniprot,
                "Symbol_resolved": True, "StringId_by_symbol": symbol_id,
                "UniProt_resolved": None, "StringId_by_uniprot": None,
                "Diagnosis": "GENUINE_SILENCE",
                "Recovered_partners_score700": None,
                "Note": "Gene symbol resolved to a STRING ID; zero partners is real, not a lookup failure.",
            })
            continue

        # Symbol failed -- try UniProt accession instead.
        uni_id = resolve_by_uniprot(uniprot)
        if uni_id:
            partners = fetch_partners_for_id(uni_id, required_score=700)
            rows.append({
                "Gene": gene, "UniProt_ID": uniprot,
                "Symbol_resolved": False, "StringId_by_symbol": None,
                "UniProt_resolved": True, "StringId_by_uniprot": uni_id,
                "Diagnosis": "RESOLUTION_FAILURE_FIXED" if partners else "RESOLUTION_FAILURE_STILL_SILENT",
                "Recovered_partners_score700": len(partners),
                "Note": ("Gene symbol lookup failed but UniProt accession resolved -- "
                         "re-run script 06 using UniProt IDs for this receptor." if partners else
                         "UniProt accession resolved but still zero high-confidence partners -- likely genuine silence."),
            })
        else:
            rows.append({
                "Gene": gene, "UniProt_ID": uniprot,
                "Symbol_resolved": False, "StringId_by_symbol": None,
                "UniProt_resolved": False, "StringId_by_uniprot": None,
                "Diagnosis": "UNRESOLVED_BY_STRING",
                "Recovered_partners_score700": None,
                "Note": "STRING has no entry under either the gene symbol or the UniProt accession. Likely genuinely absent from STRING's coverage.",
            })

    out = pd.DataFrame(rows)
    out.to_csv(OUTPUT_CSV, index=False)

    print(f"\n{'-' * 70}")
    print("DIAGNOSIS SUMMARY")
    print(f"{'-' * 70}")
    print(out["Diagnosis"].value_counts().to_string())
    print(f"\nFull report saved to: {OUTPUT_CSV}")
    fixed = out[out["Diagnosis"] == "RESOLUTION_FAILURE_FIXED"]
    if len(fixed) > 0:
        print(f"\n{len(fixed)} receptor(s) need re-running through script 06 "
              f"using UniProt accession as the STRING identifier instead of gene symbol:")
        print(list(fixed["Gene"]))


if __name__ == "__main__":
    main()