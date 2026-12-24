"""
Diagnostic: STRING identifier resolution check.

Run this for ONE receptor (GPR176 is a good test case — it should have
several known interactors given its published gastric cancer role) to see
exactly what STRING is doing under the hood.

Usage:
    python debug_string_resolution.py
"""

import json
import requests

GENE_SYMBOL = "GPR176"
SPECIES = 9606

print(f"--- Step 1: Resolve '{GENE_SYMBOL}' via get_string_ids ---")
resolve_resp = requests.get(
    "https://string-db.org/api/json/get_string_ids",
    params={"identifiers": GENE_SYMBOL, "species": SPECIES},
    timeout=30,
)
print("Status:", resolve_resp.status_code)
resolved = resolve_resp.json()
print(json.dumps(resolved, indent=2))

if not resolved:
    print("\n>>> RESOLUTION FAILED — STRING could not match this gene symbol at all.")
    print(">>> This is almost certainly your root cause.")
else:
    string_id = resolved[0]["stringId"]
    print(f"\nResolved STRING ID: {string_id}")

    print(f"\n--- Step 2: interaction_partners using RAW SYMBOL '{GENE_SYMBOL}' ---")
    raw_resp = requests.get(
        "https://string-db.org/api/json/interaction_partners",
        params={"identifiers": GENE_SYMBOL, "species": SPECIES,
                "required_score": 700, "limit": 50},
        timeout=30,
    )
    print("Status:", raw_resp.status_code)
    print("Partners found:", len(raw_resp.json()))
    print(json.dumps(raw_resp.json()[:3], indent=2))  # show first few only

    print(f"\n--- Step 3: interaction_partners using RESOLVED ID '{string_id}' ---")
    resolved_resp = requests.get(
        "https://string-db.org/api/json/interaction_partners",
        params={"identifiers": string_id, "species": SPECIES,
                "required_score": 700, "limit": 50},
        timeout=30,
    )
    print("Status:", resolved_resp.status_code)
    print("Partners found:", len(resolved_resp.json()))
    print(json.dumps(resolved_resp.json()[:3], indent=2))

    print("\n--- Step 4: lower confidence threshold sanity check (score >= 400) ---")
    low_conf_resp = requests.get(
        "https://string-db.org/api/json/interaction_partners",
        params={"identifiers": string_id, "species": SPECIES,
                "required_score": 400, "limit": 50},
        timeout=30,
    )
    print("Partners found at 0.4 confidence:", len(low_conf_resp.json()))