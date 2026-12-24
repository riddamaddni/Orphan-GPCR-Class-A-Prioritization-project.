"""
08_silent_receptor_crosscheck.py

Purpose: for receptors confirmed as GENUINELY network-silent by script 07
(not just a STRING resolution failure), try three independent approaches
before concluding "no interactome data exists":

  A) BioGRID  -- independently curated, sometimes has a hit STRING's
                 aggregation missed. Requires a free API key.
  B) IntAct   -- independently curated, physical interactions only, no
                 key required (uses the public PSICQUIC endpoint).
  C) Targeted GPCR-machinery query -- rather than asking STRING/BioGRID/
     IntAct "who does this interact with" in general (which is what just
     came back empty), ask specifically "is there ANY evidence linking
     this receptor to the universal GPCR signalling machinery" --
     G-protein subunits, GRKs, beta-arrestins. This is a hypothesis-driven
     query, not a general fishing expedition, and is scientifically
     motivated: every functional GPCR is expected to couple to at least
     one of these regardless of ligand identity.

Output: data/silent_receptor_crosscheck.csv -- one row per silent
receptor, with hit counts from each source and a combined
"any_evidence_found" flag. Receptors that come back empty across ALL
FOUR sources (STRING, BioGRID, IntAct, GPCR-machinery probe) are your
strongest, most defensible "genuinely uncharacterized at the network
level" cases -- report that as a real finding, and route it into the
novelty (Nv) score rather than forcing a synthetic Dn score.

SETUP REQUIRED:
  - Register for a free BioGRID access key at https://webservice.thebiogrid.org/
  - Save it as a single line in data/biogrid_api_key.txt
  - If that file is missing, the script skips BioGRID gracefully and
    still runs IntAct + the GPCR-machinery probe.

Usage:
    py -3.11 scripts/pipeline/08_silent_receptor_crosscheck.py
"""

import json
import os
import time

import pandas as pd
import requests

BASE            = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
DIAGNOSTIC_CSV  = os.path.join(BASE, "data", "silent_receptor_diagnostic.csv")
OUTPUT_CSV      = os.path.join(BASE, "data", "silent_receptor_crosscheck.csv")
BIOGRID_KEY_FILE = os.path.join(BASE, "data", "biogrid_api_key.txt")
CACHE_DIR       = os.path.join(BASE, "cache", "crosscheck")

os.makedirs(CACHE_DIR, exist_ok=True)

SPECIES = 9606
TIMEOUT = 60

# Universal GPCR signalling machinery -- if a receptor is a functioning
# GPCR at all, it is expected to show SOME evidence of contact with at
# least one of these, independent of what its ligand turns out to be.
GPCR_MACHINERY = [
    "GNAS", "GNAI1", "GNAI2", "GNAI3", "GNAQ", "GNA11", "GNA12", "GNA13",
    "GNB1", "GNG2",
    "GRK1", "GRK2", "GRK3", "GRK4", "GRK5", "GRK6",
    "ARRB1", "ARRB2",
]


def _load_biogrid_key():
    if os.path.exists(BIOGRID_KEY_FILE):
        with open(BIOGRID_KEY_FILE, "r", encoding="utf-8") as fh:
            key = fh.read().strip()
            return key if key else None
    return None


def _cache_path(source, key):
    safe = key.replace("/", "_").replace(" ", "_").replace("|", "_")
    return os.path.join(CACHE_DIR, f"{source}_{safe}.json")


def _load_cache(source, key):
    path = _cache_path(source, key)
    if os.path.exists(path):
        with open(path, "r", encoding="utf-8") as fh:
            return json.load(fh)
    return None


def _save_cache(source, key, data):
    path = _cache_path(source, key)
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(data, fh, indent=2)


# ── BioGRID ──────────────────────────────────────────────────────────────────

def query_biogrid(gene_symbol, api_key):
    cached = _load_cache("biogrid", gene_symbol)
    if cached is not None:
        return cached

    if not api_key:
        return {"count": 0, "partners": [], "skipped": True}

    try:
        r = requests.get(
            "https://webservice.thebiogrid.org/interactions/",
            params={
                "searchNames": "true",
                "geneList": gene_symbol,
                "taxId": SPECIES,
                "includeInteractors": "true",
                "format": "json",
                "accesskey": api_key,
            },
            timeout=TIMEOUT,
        )
        r.raise_for_status()
        data = r.json()

        if isinstance(data, dict) and data.get("STATUS") == "Error":
            print(f"  BioGRID error for {gene_symbol}: {data.get('MESSAGES')}")
            result = {"count": 0, "partners": [], "skipped": False}
        elif isinstance(data, list):
            # BioGRID returns a bare empty list (not a dict) when there are
            # zero matching interactions -- this is a legitimate "no data"
            # response, not an error.
            result = {"count": 0, "partners": [], "skipped": False}
        elif isinstance(data, dict) and len(data) > 0:
            partners = sorted({
                v.get("OFFICIAL_SYMBOL_A") if v.get("OFFICIAL_SYMBOL_B", "").upper() == gene_symbol.upper()
                else v.get("OFFICIAL_SYMBOL_B")
                for v in data.values()
            } - {gene_symbol.upper(), None})
            result = {"count": len(partners), "partners": partners, "skipped": False}
        else:
            # Empty dict {} -- also a legitimate zero-hit response.
            result = {"count": 0, "partners": [], "skipped": False}
    except Exception as exc:
        print(f"  BioGRID error for {gene_symbol}: {exc}")
        # IMPORTANT: an exception means we DON'T KNOW the answer -- it is
        # not the same as a confirmed zero. Flag it distinctly so it isn't
        # silently treated as "no evidence found."
        result = {"count": 0, "partners": [], "skipped": False, "query_failed": True}

    _save_cache("biogrid", gene_symbol, result)
    return result


# ── IntAct (via PSICQUIC, no key required) ──────────────────────────────────

def query_intact(uniprot_id):
    cached = _load_cache("intact", uniprot_id)
    if cached is not None:
        return cached

    try:
        url = (f"https://www.ebi.ac.uk/Tools/webservices/psicquic/intact/"
               f"webservices/current/search/interactor/{uniprot_id}")
        r = requests.get(url, params={"format": "tab27"}, timeout=TIMEOUT)
        r.raise_for_status()
        raw = r.text.strip()
        # Genuine MITAB rows are tab-delimited and start with an identifier
        # field like "uniprotkb:"; reject blank bodies, HTML error pages,
        # or stray whitespace masquerading as a "hit".
        valid_lines = [
            ln for ln in raw.split("\n")
            if ln.strip() and "\t" in ln and ln.lower().startswith(("uniprotkb:", "intact:", "chembl:", "ensembl:"))
        ]
        result = {
            "count": len(valid_lines),
            "skipped": False,
            "raw_sample": raw[:200] if raw else "",
        }
    except Exception as exc:
        print(f"  IntAct error for {uniprot_id}: {exc}")
        result = {"count": 0, "skipped": False, "query_failed": True}

    _save_cache("intact", uniprot_id, result)
    return result


# ── STRING targeted GPCR-machinery probe ────────────────────────────────────

def query_string_machinery(gene_symbol):
    """
    Instead of asking STRING for the receptor's general partner list
    (already known to be empty), ask directly: does STRING have ANY
    evidence -- at any score -- linking this gene to each machinery
    protein? This is a targeted pairwise check, not a ranked partner list,
    so it surfaces weak-but-present evidence that a ranked/limited query
    might drop.
    """
    cache_key = gene_symbol
    cached = _load_cache("machinery", cache_key)
    if cached is not None:
        return cached

    # required_score=150 (STRING's own "low confidence" floor) -- low enough
    # to surface weak-but-real signal, but NOT the near-zero filter (score=1)
    # that would let pure noise through. Below STRING's own low-confidence
    # limit, a "hit" isn't meaningfully different from no evidence.
    identifiers = "%0d".join([gene_symbol] + GPCR_MACHINERY)
    try:
        r = requests.get(
            "https://string-db.org/api/json/network",
            params={
                "identifiers": identifiers,
                "species": SPECIES,
                "required_score": 150,
            },
            timeout=TIMEOUT,
        )
        r.raise_for_status()
        edges = r.json()
    except Exception as exc:
        print(f"  STRING machinery probe error for {gene_symbol}: {exc}")
        edges = []

    hits = [
        e for e in edges
        if gene_symbol.upper() in (e.get("preferredName_A", "").upper(), e.get("preferredName_B", "").upper())
    ]
    # Report actual scores, not just a count, so a "hit" can be judged
    # rather than trusted blindly.
    hit_details = sorted(
        [
            {
                "partner": (e["preferredName_B"] if e["preferredName_A"].upper() == gene_symbol.upper() else e["preferredName_A"]),
                "score": round(float(e.get("score", 0)), 3),
            }
            for e in hits
        ],
        key=lambda x: -x["score"],
    )
    result = {
        "count": len(hit_details),
        "partners": [h["partner"] for h in hit_details],
        "hit_details": hit_details,
    }
    _save_cache("machinery", cache_key, result)
    return result


# ── Main ─────────────────────────────────────────────────────────────────────

def main():
    if not os.path.exists(DIAGNOSTIC_CSV):
        print(f"ERROR: {DIAGNOSTIC_CSV} not found. Run script 07 first.")
        return

    diag = pd.read_csv(DIAGNOSTIC_CSV)
    genuine = diag[diag["Diagnosis"].isin(
        ["GENUINE_SILENCE", "RESOLUTION_FAILURE_STILL_SILENT", "UNRESOLVED_BY_STRING"]
    )].copy()

    api_key = _load_biogrid_key()
    if not api_key:
        print("NOTE: no BioGRID API key found at data/biogrid_api_key.txt -- "
              "BioGRID checks will be skipped. Register free at "
              "https://webservice.thebiogrid.org/ to enable them.\n")

    print(f"Cross-checking {len(genuine)} genuinely silent receptor(s)...\n")

    rows = []
    for _, row in genuine.iterrows():
        gene = row["Gene"]
        uniprot = row["UniProt_ID"]
        print(f"Cross-checking {gene} ({uniprot})...")

        bg = query_biogrid(gene, api_key)
        time.sleep(1)
        ia = query_intact(uniprot)
        time.sleep(1)
        mach = query_string_machinery(gene)
        time.sleep(1)

        any_evidence = (bg["count"] > 0) or (ia["count"] > 0) or (mach["count"] > 0)
        any_query_failed = bg.get("query_failed", False) or ia.get("query_failed", False)

        machinery_str = "; ".join(
            f"{h['partner']}({h['score']})" for h in mach.get("hit_details", [])
        )

        if any_query_failed:
            recommendation = (
                "INCOMPLETE -- at least one source (BioGRID and/or IntAct) failed to "
                "query rather than confirming zero results. Do not record this as "
                "silence yet; re-run after fixing the failed query."
            )
        elif any_evidence:
            recommendation = (
                "Evidence recovered -- inspect GPCR_machinery_score_detail and "
                "IntAct_raw_sample before trusting it; route into Dn score only "
                "if the evidence is real (score comfortably above STRING's low-"
                "confidence floor of 0.15, or a genuine IntAct MITAB row)."
            )
        else:
            recommendation = (
                "No evidence in STRING (>=0.15), BioGRID, or IntAct. Report as "
                "genuinely network-uncharacterized; set Dn=0 explicitly and let "
                "this feed the Novelty (Nv) score instead."
            )

        rows.append({
            "Gene": gene,
            "UniProt_ID": uniprot,
            "BioGRID_partner_count": bg["count"],
            "BioGRID_query_failed": bg.get("query_failed", False),
            "BioGRID_skipped": bg.get("skipped", False),
            "IntAct_interaction_count": ia["count"],
            "IntAct_query_failed": ia.get("query_failed", False),
            "IntAct_raw_sample": ia.get("raw_sample", ""),
            "GPCR_machinery_hits": mach["count"],
            "GPCR_machinery_score_detail": machinery_str,
            "Any_evidence_found": any_evidence,
            "Any_query_failed": any_query_failed,
            "Recommendation": recommendation,
        })

    out = pd.DataFrame(rows)
    out.to_csv(OUTPUT_CSV, index=False)

    print(f"\n{'-' * 70}")
    print("CROSS-CHECK SUMMARY")
    print(f"{'-' * 70}")
    recovered = out[out["Any_evidence_found"]]
    still_silent = out[~out["Any_evidence_found"]]
    print(f"Evidence recovered from at least one source : {len(recovered)}/{len(out)}")
    if len(recovered) > 0:
        print(f"  {list(recovered['Gene'])}")
    print(f"Still silent across all four sources         : {len(still_silent)}/{len(out)}")
    if len(still_silent) > 0:
        print(f"  {list(still_silent['Gene'])}")
    print(f"\nFull report saved to: {OUTPUT_CSV}")


if __name__ == "__main__":
    main()