import math
import pandas as pd

otu_path = "gut microbiome analysis_/crc_baxter_results/crc_baxter.otu_table.100.denovo"

prevalence_parts = []

for chunk in pd.read_csv(
    otu_path,
    sep="\t",
    index_col=0,
    chunksize=5000
):
    prevalence = (chunk > 0).sum(axis=1)
    prevalence_parts.append(prevalence)

prevalence = pd.concat(prevalence_parts)

print("TOTAL OTUs:", len(prevalence))

print("\nPREVALENCE SUMMARY:")
print(prevalence.describe())

print("\nOTUs PRESENT IN:")
print("1 sample:", (prevalence == 1).sum())
print("2-5 samples:", prevalence.between(2, 5).sum())
print("6-10 samples:", prevalence.between(6, 10).sum())
print("11-25 samples:", prevalence.between(11, 25).sum())
print("26-50 samples:", prevalence.between(26, 50).sum())
print("More than 50 samples:", (prevalence > 50).sum())

print("\nMOST WIDESPREAD OTUs:")
print(prevalence.nlargest(10))

print("\nFILTERING THRESHOLD COMPARISON:")

threshold_5 = math.ceil(0.05 * 490)
threshold_10 = int(0.10 * 490)

print("5% threshold:", threshold_5)
print("OTUs retained:", (prevalence >= threshold_5).sum())
print("OTUs removed:", (prevalence < threshold_5).sum())

print("\n10% threshold:", threshold_10)
print("OTUs retained:", (prevalence >= threshold_10).sum())
print("OTUs removed:", (prevalence < threshold_10).sum())
