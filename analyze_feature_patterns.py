import pandas as pd
import matplotlib.pyplot as plt

# 1. Load corrected training features
X_train = pd.read_csv("X_train_corrected.csv", index_col=0)

# 2. Calculate variance of each OTU across samples
feature_variance = X_train.var(axis=0)

# 3. Select the 20 most variable OTUs
top_20 = feature_variance.sort_values(
    ascending=False
).head(20)

print("Top 20 most variable OTUs:")
print(top_20)

# 4. Plot the results
plt.figure(figsize=(12, 7))

top_20.sort_values().plot(kind="barh")

plt.title("Top 20 Most Variable Microbial Features")
plt.xlabel("Variance in Relative Abundance")
plt.ylabel("OTU ID")

plt.tight_layout()
plt.savefig("top_20_variable_otus.png", dpi=300)
plt.show()

# 5. Save results
top_20.to_csv("top_20_variable_otus.csv")

print("\nSaved top_20_variable_otus.csv")
import seaborn as sns
# 6. Load training labels
y_train = pd.read_csv(
    "y_train.csv",
    index_col=0
).squeeze("columns")

# 7. Align labels with feature data
y_train.index = y_train.index.astype(str)
X_train.index = X_train.index.astype(str)

y_train = y_train.loc[X_train.index]

# 8. Select top 20 variable OTUs
top_features = top_20.index

# 9. Calculate mean abundance by disease group
group_means = X_train[top_features].groupby(y_train).mean()

print("\nMean abundance by disease group:")
print(group_means.T)

# 10. Save group comparison
group_means.T.to_csv("otu_abundance_by_group.csv")

# 11. Visualize using a heatmap
plt.figure(figsize=(12, 9))

sns.heatmap(
    group_means[top_features],
    cmap="YlGnBu",
    annot=False
)

plt.title("Top 20 OTU Abundance Across Disease Groups")
plt.xlabel("OTU Features")
plt.ylabel("Disease Group")
plt.tight_layout()

plt.savefig("otu_group_heatmap.png", dpi=300)
plt.show()