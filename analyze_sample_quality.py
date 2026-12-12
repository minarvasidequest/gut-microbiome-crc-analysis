
import pandas as pd

otu_path = "gut microbiome analysis_/crc_baxter_results/crc_baxter.otu_table.100.denovo"
metadata_path = "gut microbiome analysis_/crc_baxter_results/crc_baxter.metadata.txt"

# Calculate total abundance per sample
sample_depth = None

for chunk in pd.read_csv(
    otu_path,
    sep="\t",
    index_col=0,
    chunksize=5000
):
    chunk = chunk.apply(pd.to_numeric, errors="coerce")
    totals = chunk.sum(axis=0)

    if sample_depth is None:
        sample_depth = totals
    else:
        sample_depth += totals

# Convert sample totals into a DataFrame
depth_df = sample_depth.rename("Read_Depth").reset_index()
depth_df.columns = ["Sample_Name_s", "Read_Depth"]

# Load metadata
metadata = pd.read_csv(metadata_path, sep="\t")
metadata["Sample_Name_s"] = metadata["Sample_Name_s"].astype(str)
depth_df["Sample_Name_s"] = depth_df["Sample_Name_s"].astype(str)

# Match sequencing depth with disease labels
merged = metadata.merge(
    depth_df,
    on="Sample_Name_s",
    how="inner",
    validate="one_to_one"
)

print("MERGED DATASET SHAPE:", merged.shape)

print("\nSAMPLE COUNTS BY DISEASE:")
print(merged["DiseaseState"].value_counts())

print("\nREAD DEPTH BY DISEASE:")
print(
    merged.groupby("DiseaseState")["Read_Depth"]
    .describe()
    .round(2)
)

print("\nLOWEST 10 READ-DEPTH SAMPLES:")
print(
    merged.nsmallest(10, "Read_Depth")[
        ["Sample_Name_s", "DiseaseState", "Read_Depth"]
    ].to_string(index=False)
)

print("\nHIGHEST 10 READ-DEPTH SAMPLES:")
print(
    merged.nlargest(10, "Read_Depth")[
        ["Sample_Name_s", "DiseaseState", "Read_Depth"]
    ].to_string(index=False)
)

from scipy.stats import kruskal

groups = [
    merged.loc[merged["DiseaseState"] == "H", "Read_Depth"],
    merged.loc[merged["DiseaseState"] == "nonCRC", "Read_Depth"],
    merged.loc[merged["DiseaseState"] == "CRC", "Read_Depth"]
]

statistic, p_value = kruskal(*groups)

print("\nKRUSKAL-WALLIS TEST")
print("H-statistic:", statistic)
print("P-value:", p_value)

if p_value < 0.05:
    print("Sequencing depth differs significantly between groups.")
else:
    print("No statistically significant difference detected.")
