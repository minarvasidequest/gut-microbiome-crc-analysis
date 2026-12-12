
import numpy as np
import pandas as pd
import statsmodels.api as sm

from statsmodels.stats.multitest import multipletests

# File locations
metadata_file = (
    "gut microbiome analysis_/crc_baxter_results/"
    "crc_baxter.metadata.txt"
)

# Seven candidate OTUs
candidate_otus = [
    "denovo596",
    "denovo216",
    "denovo404",
    "denovo196",
    "denovo1172",
    "denovo664",
    "denovo947"
]

# Load data
metadata = pd.read_csv(metadata_file, sep="\t")

raw_counts = pd.read_csv(
    "binary_raw_counts.csv",
    index_col=0
)

X_train_ref = pd.read_csv(
    "X_train_binary.csv",
    index_col=0
)

y_train = pd.read_csv(
    "y_train_binary.csv",
    index_col=0
).squeeze("columns")

# Standardize sample IDs
metadata["Sample_Name_s"] = (
    metadata["Sample_Name_s"].astype(str)
)

raw_counts.columns = raw_counts.columns.astype(str)
X_train_ref.index = X_train_ref.index.astype(str)
y_train.index = y_train.index.astype(str)

# Select training samples
sample_ids = X_train_ref.index

metadata = metadata.set_index("Sample_Name_s")
metadata = metadata.loc[sample_ids]

y_train = y_train.loc[sample_ids]

# Retain CRC and nonCRC samples
metadata["DiseaseState"] = y_train

metadata = metadata[
    metadata["DiseaseState"].isin(["CRC", "nonCRC"])
].copy()

# Convert age to numeric
metadata["Age_s"] = pd.to_numeric(
    metadata["Age_s"],
    errors="coerce"
)

# Extract candidate raw counts
counts = raw_counts.loc[
    candidate_otus,
    metadata.index
].T

# Normalize using total original OTU counts per sample
sample_totals = raw_counts[metadata.index].sum(axis=0)

relative_abundance = counts.div(
    sample_totals,
    axis=0
)

# Regression analysis
results = []

for otu in candidate_otus:

    analysis = pd.DataFrame({
        "abundance": np.log1p(relative_abundance[otu]),
        "CRC": (metadata["DiseaseState"] == "CRC").astype(int),
        "Age": metadata["Age_s"]
    }).dropna()

    X = sm.add_constant(
        analysis[["CRC", "Age"]]
    )

    model = sm.OLS(
        analysis["abundance"],
        X
    ).fit(cov_type="HC3")

    results.append({
        "OTU": otu,
        "CRC_coefficient": model.params["CRC"],
        "CRC_p_value": model.pvalues["CRC"],
        "Age_coefficient": model.params["Age"],
        "Age_p_value": model.pvalues["Age"],
        "Samples": len(analysis)
    })

results_df = pd.DataFrame(results)

# Correct for seven CRC association tests
results_df["CRC_adjusted_p"] = multipletests(
    results_df["CRC_p_value"],
    method="fdr_bh"
)[1]

results_df = results_df.sort_values(
    "CRC_adjusted_p"
)

print("\nAGE-ADJUSTED OTU ANALYSIS")
print(results_df.to_string(index=False))

results_df.to_csv(
    "age_adjusted_results.csv",
    index=False
)

print("\nSaved age_adjusted_results.csv")
