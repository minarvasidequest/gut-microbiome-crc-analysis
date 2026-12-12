import pandas as pd

# 1. Load normalized OTU data
otu = pd.read_csv("normalized_otu_table.csv", index_col=0)

# 2. Transpose: samples become rows, OTUs become columns
X = otu.T

# 3. Load metadata
metadata = pd.read_csv(
    "gut microbiome analysis_/crc_baxter_results/crc_baxter.metadata.txt",
    sep="\t"
)
# 4. Set sample IDs as the metadata index
metadata = metadata.set_index("Sample_Name_s")

# 5. Convert sample IDs to the same data type
metadata.index = metadata.index.astype(str)
X.index = X.index.astype(str)

# 6. Align metadata with OTU samples
metadata = metadata.loc[X.index]

# 6. Extract disease labels
y = metadata["DiseaseState"]

# 7. Combine features and labels
ml_dataset = X.copy()
ml_dataset["DiseaseState"] = y

# 8. Save the final dataset
ml_dataset.to_csv("ml_dataset.csv")

print("Feature shape:", X.shape)
print("Label shape:", y.shape)
print("\nDisease distribution:")
print(y.value_counts())

print("\nFinal dataset shape:", ml_dataset.shape)
print("\nMissing labels:", y.isna().sum())