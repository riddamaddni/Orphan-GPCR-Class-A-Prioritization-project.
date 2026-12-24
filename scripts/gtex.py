import pandas as pd
df = pd.read_csv("data/GTEx_Analysis_2025-08-22_v11_RNASeQCv2.4.3_gene_median_tpm.gct.gz", sep="\t", skiprows=2)
genes = ["GPR20","GPR22","GPR26","GPR33","GPR45","GPR50","GPR62","GPR78",
         "GPR82","GPR135","GPR141","GPR148","GPR149","GPR150","GPR152",
         "GPR153","GPR161","GPR176","MRGPRF","MRGPRG","MRGPRX3"]
filtered = df[df["Description"].isin(genes)]
filtered.to_csv("data/gtex_expression_raw.csv", index=False)