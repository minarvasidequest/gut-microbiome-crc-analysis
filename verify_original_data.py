
import pandas as pd

otu_file = (
    "gut microbiome analysis_/crc_baxter_results/"
    "crc_baxter.otu_table.100.denovo"
)

# Read original OTU table
otu = pd.read_csv(
    otu_file,
    sep=r"\s+",
    index_col=0
)

# Load existing binary datasets
X_train = pd.read_csv("X_train_binary.csv", index_col=0)
X_test = pd.read_csv("X_test_binary.csv", index_col=0)
# Original OTU sample IDs
original_samples = set(otu.columns.astype(str))

# Existing sample IDs
train_samples = set(X_train.index.astype(str))
test_samples = set(X_test.index.astype(str))

print("ORIGINAL DATASET")
print("OTU table shape:", otu.shape)
print("Number of samples:", len(original_samples))
print("Number of OTUs:", len(otu.index))

print("\nSAMPLE ALIGNMENT")
print("Training samples:", len(train_samples))
print("Test samples:", len(test_samples))
print("Training samples found:", len(train_samples & original_samples))
print("Test samples found:", len(test_samples & original_samples))

print("\nMissing training IDs:", len(train_samples - original_samples))
print("Missing test IDs:", len(test_samples - original_samples))
