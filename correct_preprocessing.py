import pandas as pd
import numpy as np

# 1. Load original, unfiltered OTU table
otu = pd.read_csv(
    "gut microbiome analysis_/crc_baxter_results/crc_baxter.otu_table.100.denovo",
    sep="\t",
    index_col=0
)

# 2. Load training and testing sample IDs
X_train_old = pd.read_csv("X_train.csv", index_col=0)
X_test_old = pd.read_csv("X_test.csv", index_col=0)

# 3. Identify training samples in the original OTU table
train_sample_ids = X_train_old.index.astype(str)
test_sample_ids = X_test_old.index.astype(str)

otu.columns = otu.columns.astype(str)

# 4. Select only training samples for prevalence calculation
otu_train = otu[train_sample_ids]

# 5. Calculate prevalence using training samples only
prevalence = (otu_train > 0).sum(axis=1)

# 6. Retain OTUs present in at least 5% of training samples
threshold = int(np.ceil(0.05 * len(train_sample_ids)))
selected_otus = prevalence[prevalence >= threshold].index

print("Original OTUs:", otu.shape[0])
print("Training samples:", len(train_sample_ids))
print("Prevalence threshold:", threshold)
print("Retained OTUs:", len(selected_otus))

# 7. Apply the same selected OTUs to all samples
otu_filtered = otu.loc[selected_otus]

# 8. Normalize each sample by its total abundance
sample_totals = otu_filtered.sum(axis=0)

if (sample_totals == 0).any():
    raise ValueError("A sample has zero total abundance after filtering.")

otu_normalized = otu_filtered.div(sample_totals, axis=1)

# 9. Transpose so samples are rows
X = otu_normalized.T

# 10. Create corrected train and test datasets
X_train = X.loc[train_sample_ids]
X_test = X.loc[test_sample_ids]

# 11. Save corrected datasets
X_train.to_csv("X_train_corrected.csv")
X_test.to_csv("X_test_corrected.csv")

print("\nCorrected training shape:", X_train.shape)
print("Corrected testing shape:", X_test.shape)

print("\nFirst five training sample totals:")
print(X_train.sum(axis=1).head())