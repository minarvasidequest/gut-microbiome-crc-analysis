import pandas as pd

# Load the filtered OTU table
otu = pd.read_csv("filtered_otu_table.csv", index_col=0)

# Calculate total abundance for each sample (column)
sample_totals = otu.sum(axis=0)

# Divide each OTU count by its sample's total abundance
relative_abundance = otu.div(sample_totals, axis=1)

# Save normalized data
relative_abundance.to_csv("normalized_otu_table.csv")

print("Original shape:", otu.shape)
print("Normalized shape:", relative_abundance.shape)
print("\nSample totals after normalization:")
print(relative_abundance.sum(axis=0).head())