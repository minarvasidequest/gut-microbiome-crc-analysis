import pandas as pd
from scipy.stats import kruskal
from statsmodels.stats.multitest import multipletests

# 1. Load corrected training features and labels
X_train = pd.read_csv("X_train_corrected.csv", index_col=0)

y_train = pd.read_csv(
    "y_train.csv",
    index_col=0
).squeeze("columns")

# 2. Identify the 20 most variable OTUs
top_20 = (
    X_train.var(axis=0)
    .sort_values(ascending=False)
    .head(20)
    .index
)

# 3. Align labels with samples
X_train.index = X_train.index.astype(str)
y_train.index = y_train.index.astype(str)
y_train = y_train.loc[X_train.index]

# 4. Separate samples by disease group
groups = ["CRC", "H", "nonCRC"]

results = []

# 5. Perform Kruskal-Wallis test for each OTU
for otu in top_20:

    group_values = [
        X_train.loc[y_train == group, otu].values
        for group in groups
    ]

    statistic, p_value = kruskal(*group_values)

    results.append({
        "OTU": otu,
        "H_statistic": statistic,
        "p_value": p_value,
        "CRC_mean": group_values[0].mean(),
        "H_mean": group_values[1].mean(),
        "nonCRC_mean": group_values[2].mean()
    })

# 6. Create results table
results_df = pd.DataFrame(results)

# 7. Correct for multiple comparisons
results_df["adjusted_p_value"] = multipletests(
    results_df["p_value"],
    method="fdr_bh"
)[1]

# 8. Sort by adjusted p-value
results_df = results_df.sort_values("adjusted_p_value")

# 9. Display and save
print("\nSTATISTICAL ANALYSIS RESULTS")
print(results_df.to_string(index=False))

print("\nFeatures significant at FDR < 0.05:")
print(
    results_df[
        results_df["adjusted_p_value"] < 0.05
    ]
)

results_df.to_csv("kruskal_wallis_results.csv", index=False)