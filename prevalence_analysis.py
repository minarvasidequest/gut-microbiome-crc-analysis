
import pandas as pd
from pathlib import Path

data_dir = Path("gut microbiome analysis_/crc_baxter_results")

otu_path = data_dir / "crc_baxter.otu_table.100.denovo"

# Load original OTU table
otu_table = pd.read_csv(
    otu_path,
    sep=r"\s+",
    index_col=0
)

# Count samples in which each OTU is present
otu_prevalence = (otu_table > 0).sum(axis=1)

# Calculate prevalence percentage
prevalence_percentage = (
    otu_prevalence / otu_table.shape[1]
) * 100

print("TOTAL OTUs:", len(otu_prevalence))

print("\nPREVALENCE SUMMARY")
print(otu_prevalence.describe())

print("\nPREVALENCE CATEGORY COUNTS")
print("Present in 1 sample:",
      (otu_prevalence == 1).sum())

print("Present in 2-5 samples:",
      otu_prevalence.between(2, 5).sum())

print("Present in more than 50 samples:",
      (otu_prevalence > 50).sum())

print("\nTOP 10 MOST PREVALENT OTUs")
print(otu_prevalence.nlargest(10))


# Simulate the original 5% prevalence filter
threshold = 25

retained_otus = otu_prevalence[
    otu_prevalence >= threshold
]

removed_otus = otu_prevalence[
    otu_prevalence < threshold
]

print("\nPREVALENCE FILTERING")
print("Threshold:", threshold, "samples")
print("OTUs before filtering:", len(otu_prevalence))
print("OTUs retained:", len(retained_otus))
print("OTUs removed:", len(removed_otus))

print(
    "Percentage retained:",
    round(len(retained_otus) / len(otu_prevalence) * 100, 2),
    "%"
)

print(
    "Percentage removed:",
    round(len(removed_otus) / len(otu_prevalence) * 100, 2),
    "%"
)

# Calculate relative abundance

# Total reads in each sample
sample_totals = otu_table.sum(axis=0)

# Divide each OTU count by its sample's total reads
relative_abundance = otu_table.div(sample_totals, axis=1)

print("\nRELATIVE ABUNDANCE CHECK")

print("Original count for first OTU:")
print(otu_table.iloc[0, :5])

print("\nRelative abundance for first OTU:")
print(relative_abundance.iloc[0, :5])

print("\nColumn sums (should equal 1):")
print(relative_abundance.sum(axis=0).head())

print("\nMinimum relative abundance:",
      relative_abundance.min().min())

print("Maximum relative abundance:",
      relative_abundance.max().max())
