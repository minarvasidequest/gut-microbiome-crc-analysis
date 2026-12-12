
import pandas as pd

otu_path = "gut microbiome analysis_/crc_baxter_results/crc_baxter.otu_table.100.denovo"

# Load the OTU table for exploratory filtering
otu = pd.read_csv(otu_path, sep="\t", index_col=0)

# Count how many samples contain each OTU
prevalence = (otu > 0).sum(axis=1)

# Keep OTUs present in at least 25 samples
filtered_otu = otu.loc[prevalence >= 25]

print("Original OTUs:", otu.shape[0])
print("Filtered OTUs:", filtered_otu.shape[0])
print("Samples:", filtered_otu.shape[1])

# Save filtered table
filtered_otu.to_csv("filtered_otu_table.csv")

print("\nSaved filtered_otu_table.csv")
