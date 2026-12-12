import pandas as pd
import numpy as np

from scipy.stats import kruskal
from statsmodels.stats.multitest import multipletests

# 1. Load corrected training data
X_train = pd.read_csv("X_train_corrected.csv", index_col=0)

y_train = pd.read_csv(
    "y_train.csv",
    index_col=0
).squeeze("columns")

# 2. Align sample IDs
X_train.index = X_train.index.astype(str)
y_train.index = y_train.index.astype(str)

y_train = y_train.loc[X_train.index]

# 3. Separate disease groups
crc = X_train.loc[y_train == "CRC"]
h = X_train.loc[y_train == "H"]
noncrc = X_train.loc[y_train == "nonCRC"]

print("Samples per group:")
print("CRC:", len(crc))
print("H:", len(h))
print("nonCRC:", len(noncrc))

# 4. Perform Kruskal-Wallis tests
results = []

for otu in X_train.columns:

    statistic, p_value = kruskal(
        crc[otu],
        h[otu],
        noncrc[otu]
    )

    results.append({
        "OTU": otu,
        "H_statistic": statistic,
        "p_value": p_value,
        "CRC_mean": crc[otu].mean(),
        "H_mean": h[otu].mean(),
        "nonCRC_mean": noncrc[otu].mean()
    })

# 5. Create results dataframe
results_df = pd.DataFrame(results)

# 6. Apply Benjamini-Hochberg correction
results_df["adjusted_p_value"] = multipletests(
    results_df["p_value"],
    method="fdr_bh"
)[1]

# 7. Sort by adjusted p-value
results_df = results_df.sort_values(
    "adjusted_p_value"
)

# 8. Identify statistically significant OTUs
significant = results_df[
    results_df["adjusted_p_value"] < 0.05
]

print("\nTotal OTUs tested:", len(results_df))
print("Significant OTUs (FDR < 0.05):", len(significant))

print("\nTop 20 OTUs by adjusted p-value:")
print(results_df.head(20).to_string(index=False))

print("\nSignificant OTUs:")
print(significant.to_string(index=False))

# 9. Save results
results_df.to_csv(
    "comprehensive_kruskal_results.csv",
    index=False
)

significant.to_csv(
    "significant_otus.csv",
    index=False
)

print("\nResults saved successfully!")