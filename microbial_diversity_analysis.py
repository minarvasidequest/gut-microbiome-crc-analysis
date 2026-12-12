
import pandas as pd
from pathlib import Path

data_dir = Path("gut microbiome analysis_/crc_baxter_results")

otu_path = data_dir / "crc_baxter.otu_table.100.denovo"
metadata_path = data_dir / "crc_baxter.metadata.txt"

# Load datasets
otu_table = pd.read_csv(
    otu_path,
    sep=r"\s+",
    index_col=0
)

metadata = pd.read_csv(metadata_path, sep="\t")

# Convert sample IDs to strings
metadata["Sample_Name_s"] = (
    metadata["Sample_Name_s"].astype(str).str.strip()
)

otu_table.columns = otu_table.columns.astype(str).str.strip()

# Calculate observed OTU richness
observed_richness = (otu_table > 0).sum(axis=0)

# Create a dataframe
richness_df = pd.DataFrame({
    "Sample_ID": observed_richness.index,
    "Observed_Richness": observed_richness.values
})

# Attach disease group
richness_df = richness_df.merge(
    metadata[["Sample_Name_s", "DiseaseState"]],
    left_on="Sample_ID",
    right_on="Sample_Name_s",
    how="inner"
)

print("OBSERVED OTU RICHNESS")

print("\nOverall summary:")
print(richness_df["Observed_Richness"].describe())

print("\nRichness by disease group:")
print(
    richness_df.groupby("DiseaseState")["Observed_Richness"]
    .agg(["count", "mean", "median", "std", "min", "max"])
)

import numpy as np

# Calculate relative abundance for each sample
relative_abundance = otu_table.div(
    otu_table.sum(axis=0),
    axis=1
)

# Calculate Shannon diversity
shannon_values = -(
    relative_abundance *
    np.log(relative_abundance.where(relative_abundance > 0))
).sum(axis=0)

# Create dataframe
shannon_df = pd.DataFrame({
    "Sample_ID": shannon_values.index,
    "Shannon_Diversity": shannon_values.values
})

# Attach disease groups
shannon_df = shannon_df.merge(
    metadata[["Sample_Name_s", "DiseaseState"]],
    left_on="Sample_ID",
    right_on="Sample_Name_s",
    how="inner"
)

print("\nSHANNON DIVERSITY")

print("\nOverall summary:")
print(shannon_df["Shannon_Diversity"].describe())

print("\nShannon diversity by disease group:")
print(
    shannon_df.groupby("DiseaseState")["Shannon_Diversity"]
    .agg(["count", "mean", "median", "std", "min", "max"])
)

from scipy.stats import kruskal

# Group observed richness
crc_richness = richness_df.loc[
    richness_df["DiseaseState"] == "CRC",
    "Observed_Richness"
]

h_richness = richness_df.loc[
    richness_df["DiseaseState"] == "H",
    "Observed_Richness"
]

noncrc_richness = richness_df.loc[
    richness_df["DiseaseState"] == "nonCRC",
    "Observed_Richness"
]

# Group Shannon diversity
crc_shannon = shannon_df.loc[
    shannon_df["DiseaseState"] == "CRC",
    "Shannon_Diversity"
]

h_shannon = shannon_df.loc[
    shannon_df["DiseaseState"] == "H",
    "Shannon_Diversity"
]

noncrc_shannon = shannon_df.loc[
    shannon_df["DiseaseState"] == "nonCRC",
    "Shannon_Diversity"
]

# Perform tests
richness_result = kruskal(
    crc_richness,
    h_richness,
    noncrc_richness
)

shannon_result = kruskal(
    crc_shannon,
    h_shannon,
    noncrc_shannon
)

print("\nALPHA DIVERSITY STATISTICAL TESTS")

print("\nObserved Richness")
print("H-statistic:", richness_result.statistic)
print("P-value:", richness_result.pvalue)

print("\nShannon Diversity")
print("H-statistic:", shannon_result.statistic)
print("P-value:", shannon_result.pvalue)

from scipy.stats import mannwhitneyu
from statsmodels.stats.multitest import multipletests

groups = {
    "CRC": crc_shannon,
    "H": h_shannon,
    "nonCRC": noncrc_shannon
}

comparisons = [
    ("CRC", "H"),
    ("CRC", "nonCRC"),
    ("H", "nonCRC")
]

raw_p_values = []
comparison_names = []

print("\nPAIRWISE SHANNON DIVERSITY COMPARISONS")

for group1, group2 in comparisons:
    statistic, p_value = mannwhitneyu(
        groups[group1],
        groups[group2],
        alternative="two-sided"
    )

    comparison_names.append(f"{group1} vs {group2}")
    raw_p_values.append(p_value)

    print(
        f"{group1} vs {group2}: "
        f"U={statistic:.3f}, p={p_value:.6f}"
    )

# Benjamini-Hochberg correction
reject, adjusted_p, _, _ = multipletests(
    raw_p_values,
    method="fdr_bh"
)

print("\nBH-ADJUSTED RESULTS")

for name, p, adj, significant in zip(
    comparison_names,
    raw_p_values,
    adjusted_p,
    reject
):
    print(
        f"{name}: raw p={p:.6f}, "
        f"adjusted p={adj:.6f}, "
        f"significant={significant}"
    )

from scipy.stats import spearmanr

# Calculate sequencing depth for each sample
sequencing_depth = otu_table.sum(axis=0)

# Combine diversity and sequencing depth
diversity_depth_df = richness_df[
    ["Sample_ID", "DiseaseState", "Observed_Richness"]
].merge(
    shannon_df[["Sample_ID", "Shannon_Diversity"]],
    on="Sample_ID"
)

depth_df = pd.DataFrame({
    "Sample_ID": sequencing_depth.index,
    "Sequencing_Depth": sequencing_depth.values
})

diversity_depth_df = diversity_depth_df.merge(
    depth_df,
    on="Sample_ID"
)

# Spearman correlations
richness_corr = spearmanr(
    diversity_depth_df["Sequencing_Depth"],
    diversity_depth_df["Observed_Richness"]
)

shannon_corr = spearmanr(
    diversity_depth_df["Sequencing_Depth"],
    diversity_depth_df["Shannon_Diversity"]
)

print("\nSEQUENCING DEPTH VS DIVERSITY")

print("\nDepth vs Observed Richness")
print("Spearman correlation:", richness_corr.statistic)
print("P-value:", richness_corr.pvalue)

print("\nDepth vs Shannon Diversity")
print("Spearman correlation:", shannon_corr.statistic)
print("P-value:", shannon_corr.pvalue)

import matplotlib.pyplot as plt
import seaborn as sns

# Create two plots
fig, axes = plt.subplots(1, 2, figsize=(14, 5))

# Sequencing depth vs richness
sns.scatterplot(
    data=diversity_depth_df,
    x="Sequencing_Depth",
    y="Observed_Richness",
    hue="DiseaseState",
    alpha=0.65,
    ax=axes[0]
)

axes[0].set_title(
    "Sequencing Depth vs Observed OTU Richness"
)

# Sequencing depth vs Shannon diversity
sns.scatterplot(
    data=diversity_depth_df,
    x="Sequencing_Depth",
    y="Shannon_Diversity",
    hue="DiseaseState",
    alpha=0.65,
    ax=axes[1]
)

axes[1].set_title(
    "Sequencing Depth vs Shannon Diversity"
)

plt.tight_layout()

plt.savefig(
    "gut microbiome analysis_/diversity_vs_sequencing_depth.png",
    dpi=300,
    bbox_inches="tight"
)

plt.show()

# Rarefaction feasibility analysis

sequencing_depth = otu_table.sum(axis=0)

print("\nRAREFACTION FEASIBILITY")

for depth in [1000, 2000, 5000, 10000, 15000]:
    eligible = (sequencing_depth >= depth).sum()

    print(
        f"Depth {depth}: "
        f"{eligible} samples eligible "
        f"({eligible / len(sequencing_depth) * 100:.2f}%)"
    )

