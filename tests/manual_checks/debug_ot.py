import requests, json

url = "https://api.platform.opentargets.org/api/v4/graphql"

# Test: search with correct fields
q = """query { search(queryString: "GPR161", entityNames: ["target"], page: {index: 0, size: 1}) { total hits { id entity category description } } }"""
r = requests.post(url, json={"query": q}, timeout=30)
print("Search status:", r.status_code)
print(json.dumps(r.json(), indent=2)[:800])

print()

# Test: lookup target by Ensembl ID from search result
q2 = """query { target(ensemblId: "ENSG00000139174") { id approvedSymbol associatedDiseases(page: {index: 0, size: 3}) { count rows { disease { name } score } } } }"""
r2 = requests.post(url, json={"query": q2}, timeout=30)
print("Direct target status:", r2.status_code)
print(json.dumps(r2.json(), indent=2)[:800])
