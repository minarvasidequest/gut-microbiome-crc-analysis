
import pandas as pd

# Original OTU table
otu_file = (
    "gut microbiome analysis_/crc_baxter_results/"
    "crc_baxter.otu_table.100.denovo"
)

# Binary sample IDs
X_train = pd.read_csv("X_train_binary.csv", index_col=0)
X_test = pd.read_csv("X_test_binary.csv", index_col=0)

selected_samples = (
    X_train.index.astype(str).tolist()
    + X_test.index.astype(str).tolist()
)

# Load original counts
otu = pd.read_csv(
    otu_file,
    sep=r"\s+",
    index_col=0
)

otu.columns = otu.columns.astype(str)

# Extract only the 318 binary samples
otu_binary = otu.loc[:, selected_samples]

# Save raw counts
otu_binary.to_csv("binary_raw_counts.csv")

print("RAW BINARY DATA EXTRACTED")
print("Shape:", otu_binary.shape)
print("Samples:", len(otu_binary.columns))
print("OTUs:", len(otu_binary.index))

print("\nSaved binary_raw_counts.csv")
