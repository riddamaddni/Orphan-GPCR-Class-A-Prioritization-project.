# test_opentargets.py
import requests

query = """
query target($ensemblId: String!) {
  target(ensemblId: $ensemblId) {
    id
    approvedSymbol
  }
}
"""

url = "https://api.platform.opentargets.org/api/v4/graphql"
variables = {"ensemblId": "ENSG00000169083"}  # AR, just a known test gene

r = requests.post(url, json={"query": query, "variables": variables})
print(r.status_code)
print(r.json())