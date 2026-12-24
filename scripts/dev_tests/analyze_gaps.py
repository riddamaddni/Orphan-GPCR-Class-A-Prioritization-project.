import pandas as pd

df = pd.read_csv("data/network_disease_scores.csv")

print("=== ALL 21 RECEPTORS ===")
print(f"{'Gene':12s} {'UniProt':10s} {'Partners':>8s} {'Dn_score':>8s}  Status")
print("-" * 60)
for _, r in df.iterrows():
    status = []
    if r["Partner_count"] == 0:
        status.append("NO_STRING_PARTNERS")
    if pd.isna(r["Top_disease_terms"]) or r["Top_disease_terms"] == "":
        status.append("NO_OT_DISEASES")
    if not status:
        status.append("OK")
    print(f"{r['Gene']:12s} {r['UniProt_ID']:10s} {int(r['Partner_count']):>8d} {r['Dn_score']:>8.3f}  {' '.join(status)}")

print()
zero = df[df["Partner_count"] == 0]
print(f"Receptors with 0 STRING partners: {len(zero)}/{len(df)}")
print(f"  {list(zero['Gene'])}")
low = df[df["Dn_score"] <= 0.1]
print(f"Receptors with Dn <= 0.1: {len(low)}/{len(df)}")
print(f"  {list(low['Gene'])}")
