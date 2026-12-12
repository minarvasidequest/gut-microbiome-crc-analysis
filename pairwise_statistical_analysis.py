import pandas as pd
from scipy.stats import mannwhitneyu
from statsmodels.stats.multitest import multipletests
from itertools import combinations

# 1. Load training features and labels
X_train = pd.read_csv("X_train_corrected.csv", index_col=0)

y_train = pd.read_csv(
    "y_train.csv",
    index_col=0
).squeeze("columns")

# 2. Align sample IDs
X_train.index = X_train.index.astype(str)
y_train.index = y_train.index.astype(str)
y_train = y_train.loc[X_train.index]

# 3. Load significant OTUs
significant_df = pd.read_csv("significant_otus.csv")
significant_otus = significant_df["OTU"].tolist()

# 4. Define pairwise comparisons
comparisons = list(combinations(
    ["CRC", "H", "nonCRC"], 2
))

results = []

# 5. Perform Mann-Whitney U tests
for otu in significant_otus:

    for group1, group2 in comparisons:

        values1 = X_train.loc[y_train == group1, otu]
        values2 = X_train.loc[y_train == group2, otu]

        statistic, p_value = mannwhitneyu(
            values1,
            values2,
            alternative="two-sided"
        )

        results.append({
            "OTU": otu,
            "Comparison": f"{group1} vs {group2}",
            "Group1_Mean": values1.mean(),
            "Group2_Mean": values2.mean(),
            "U_statistic": statistic,
            "p_value": p_value
        })

# 6. Create results dataframe
results_df = pd.DataFrame(results)

# 7. Correct all 21 p-values together
results_df["adjusted_p_value"] = multipletests(
    results_df["p_value"],
    method="fdr_bh"
)[1]

# 8. Sort results
results_df = results_df.sort_values(
    "adjusted_p_value"
)

# 9. Display results
print("\nPAIRWISE STATISTICAL RESULTS")
print(results_df.to_string(index=False))

print("\nSignificant pairwise comparisons (FDR < 0.05):")

print(
    results_df[
        results_df["adjusted_p_value"] < 0.05
    ].to_string(index=False)
)

# 10. Save
results_df.to_csv(
    "pairwise_results.csv",
    index=False
)

print("\nSaved pairwise_results.csv")