
import pandas as pd
from pathlib import Path

data_dir = Path("gut microbiome analysis_/crc_baxter_results")

otu_path = data_dir / "crc_baxter.otu_table.100.denovo"
metadata_path = data_dir / "crc_baxter.metadata.txt"

# Load metadata
metadata = pd.read_csv(metadata_path, sep="\t")

# Load OTU table
otu_table = pd.read_csv(otu_path, sep=r"\s+", index_col=0)

print("METADATA")
print("Shape:", metadata.shape)
print("\nDisease group counts:")
print(metadata["DiseaseState"].value_counts())

print("\nOTU TABLE")
print("Shape:", otu_table.shape)
print("Number of OTUs:", otu_table.shape[0])
print("Number of samples:", otu_table.shape[1])

print("\nVERIFICATION")
print("Unique metadata samples:", metadata["Sample_Name_s"].nunique())
print("Unique OTU samples:", otu_table.shape[1])

# Check whether sample IDs match
metadata_ids = set(metadata["Sample_Name_s"].astype(str).str.strip())
otu_ids = set(otu_table.columns.astype(str).str.strip())

print("\nSAMPLE ID MATCHING")
print("Metadata samples missing from OTU table:",
      len(metadata_ids - otu_ids))

print("OTU samples missing from metadata:",
      len(otu_ids - metadata_ids))

print("Exact sample ID match:",
      metadata_ids == otu_ids)

# Data quality checks
print("\nDATA QUALITY CHECKS")

print("Missing values:", otu_table.isna().sum().sum())

print("Negative values:", (otu_table < 0).sum().sum())

print("Zero-abundance OTUs:",
      (otu_table.sum(axis=1) == 0).sum())

print("Zero-read samples:",
      (otu_table.sum(axis=0) == 0).sum())

print("All values are integers:",
      (otu_table % 1 == 0).all().all())

# Sequencing depth analysis
sequencing_depth = otu_table.sum(axis=0)

print("\nSEQUENCING DEPTH")
print("Mean:", sequencing_depth.mean())
print("Median:", sequencing_depth.median())
print("Minimum:", sequencing_depth.min())
print("Maximum:", sequencing_depth.max())
print("Standard deviation:", sequencing_depth.std())

# Compare sequencing depth across disease groups

sequencing_depth = otu_table.sum(axis=0)

# Convert sample IDs to strings for matching
depth_df = pd.DataFrame({
    "Sample_ID": sequencing_depth.index.astype(str),
    "Sequencing_Depth": sequencing_depth.values
})

metadata_copy = metadata.copy()
metadata_copy["Sample_ID"] = (
    metadata_copy["Sample_Name_s"].astype(str).str.strip()
)

depth_df = depth_df.merge(
    metadata_copy[["Sample_ID", "DiseaseState"]],
    on="Sample_ID",
    how="inner"
)

print("\nSEQUENCING DEPTH BY DISEASE GROUP")
print(
    depth_df.groupby("DiseaseState")["Sequencing_Depth"]
    .agg(["count", "mean", "median", "std", "min", "max"])
)

from scipy.stats import kruskal

# Separate sequencing depths by disease group
crc_depth = depth_df.loc[
    depth_df["DiseaseState"] == "CRC", "Sequencing_Depth"
]

h_depth = depth_df.loc[
    depth_df["DiseaseState"] == "H", "Sequencing_Depth"
]

noncrc_depth = depth_df.loc[
    depth_df["DiseaseState"] == "nonCRC", "Sequencing_Depth"
]

# Perform Kruskal-Wallis test
statistic, p_value = kruskal(
    crc_depth,
    h_depth,
    noncrc_depth
)

print("\nKRUSKAL-WALLIS TEST")
print("H-statistic:", statistic)
print("P-value:", p_value)

if p_value < 0.05:
    print("Result: Significant difference in sequencing depth.")
else:
    print("Result: No statistically significant difference detected.")
