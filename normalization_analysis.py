
import pandas as pd
import numpy as np
from pathlib import Path
from sklearn.model_selection import train_test_split

data_dir = Path("gut microbiome analysis_/crc_baxter_results")

otu_path = data_dir / "crc_baxter.otu_table.100.denovo"
metadata_path = data_dir / "crc_baxter.metadata.txt"

otu_table = pd.read_csv(
    otu_path, sep=r"\s+", index_col=0
)

metadata = pd.read_csv(metadata_path, sep="\t")

# Align metadata with OTU table
metadata["Sample_Name_s"] = (
    metadata["Sample_Name_s"].astype(str)
)

metadata = metadata.set_index("Sample_Name_s")
metadata = metadata.loc[otu_table.columns]

# Stratified train-test split
train_ids, test_ids = train_test_split(
    metadata.index,
    test_size=0.20,
    random_state=42,
    stratify=metadata["DiseaseState"]
)

X_train_raw = otu_table[train_ids]

# Prevalence calculated on training samples only
prevalence = (X_train_raw > 0).sum(axis=1)

threshold = int(np.ceil(0.05 * len(train_ids)))

selected_otus = prevalence[prevalence >= threshold].index

# Filter training data
X_train_filtered = X_train_raw.loc[selected_otus]

# Normalize after filtering
X_train_relative = X_train_filtered.div(
    X_train_filtered.sum(axis=0),
    axis=1
)

print("TRAINING SAMPLES:", len(train_ids))
print("PREVALENCE THRESHOLD:", threshold)
print("RETAINED OTUs:", len(selected_otus))

print("\nNORMALIZATION CHECK")
print(X_train_relative.sum(axis=0).head())

print("\nAll sample sums equal 1:",
      np.allclose(X_train_relative.sum(axis=0), 1))
