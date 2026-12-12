
import pandas as pd
import numpy as np
from pathlib import Path
from scipy.special import gammaln

# Define project data directory FIRST
data_dir = Path("gut microbiome analysis_/crc_baxter_results")

# Now define file paths
otu_path = data_dir / "crc_baxter.otu_table.100.denovo"
metadata_path = data_dir / "crc_baxter.metadata.txt"

# Load datasets
otu_table = pd.read_csv(
    otu_path,
    sep=r"\s+",
    index_col=0
)

metadata = pd.read_csv(metadata_path, sep="\t")
metadata["Sample_Name_s"] = (
    metadata["Sample_Name_s"].astype(str)
)


def expected_richness(counts, depth):
    counts = counts[counts > 0].to_numpy()
    total = counts.sum()

    if depth > total:
        raise ValueError("Depth exceeds sample read count")

    remaining = total - counts

    # If fewer than depth reads are available without
    # this OTU, its probability of being missed is zero.
    probability_absent = np.zeros(len(counts))

    valid = remaining >= depth

    log_probability = (
        gammaln(remaining[valid] + 1)
        - gammaln(depth + 1)
        - gammaln(remaining[valid] - depth + 1)
        - gammaln(total + 1)
        + gammaln(depth + 1)
        + gammaln(total - depth + 1)
    )

    probability_absent[valid] = np.exp(log_probability)

    return np.sum(1 - probability_absent)

depths = [1000, 2000, 5000, 10000]

results = []

for sample_id in otu_table.columns:
    counts = otu_table[sample_id]

    total_reads = counts.sum()

    for depth in depths:
        if total_reads >= depth:
            richness = expected_richness(counts, depth)

            results.append({
                "Sample_ID": sample_id,
                "Depth": depth,
                "Expected_Richness": richness
            })

results_df = pd.DataFrame(results)

print("\nEXPECTED RAREFIED RICHNESS")

print(
    results_df.groupby("Depth")["Expected_Richness"]
    .agg(["count", "mean", "median", "std"])
)

results_df.to_csv(
    "gut microbiome analysis_/rarefied_richness.csv",
    index=False
)

# Compare rarefied richness by disease group

metadata_subset = metadata[
    ["Sample_Name_s", "DiseaseState"]
]

rarefied_2000 = results_df[
    results_df["Depth"] == 2000
].merge(
    metadata_subset,
    left_on="Sample_ID",
    right_on="Sample_Name_s",
    how="inner"
)

print("\nSAMPLE COUNTS AT 2000 READS")
print(rarefied_2000["DiseaseState"].value_counts())

print("\nRAREFIED RICHNESS BY DISEASE GROUP")
print(
    rarefied_2000.groupby("DiseaseState")["Expected_Richness"]
    .agg(["count", "mean", "median", "std"])
)

# Compare sample retention across all rarefaction depths

retention_df = results_df.merge(
    metadata[["Sample_Name_s", "DiseaseState"]],
    left_on="Sample_ID",
    right_on="Sample_Name_s",
    how="inner"
)

print("\nSAMPLE RETENTION BY DEPTH AND DISEASE GROUP")

for depth in [1000, 2000, 5000, 10000]:
    subset = retention_df[
        retention_df["Depth"] == depth
    ]

    print(f"\nDepth: {depth}")

    counts = subset["DiseaseState"].value_counts()

    for group, original_count in {
        "CRC": 120,
        "H": 172,
        "nonCRC": 198
    }.items():

        retained = counts.get(group, 0)
        percentage = retained / original_count * 100

        print(
            f"{group}: {retained}/{original_count} "
            f"({percentage:.2f}%)"
        )

from scipy.stats import kruskal, mannwhitneyu
from statsmodels.stats.multitest import multipletests

for depth in [1000, 2000]:

    subset = results_df[results_df["Depth"] == depth].merge(
        metadata[["Sample_Name_s", "DiseaseState"]],
        left_on="Sample_ID",
        right_on="Sample_Name_s",
        how="inner"
    )

    groups = {
        group: subset.loc[
            subset["DiseaseState"] == group,
            "Expected_Richness"
        ]
        for group in ["CRC", "H", "nonCRC"]
    }

    print(f"\nRAREFIED RICHNESS AT {depth} READS")

    print("Kruskal-Wallis:")
    result = kruskal(*groups.values())

    print("H-statistic:", result.statistic)
    print("P-value:", result.pvalue)

    comparisons = [
        ("CRC", "H"),
        ("CRC", "nonCRC"),
        ("H", "nonCRC")
    ]

    raw_p = []

    for group1, group2 in comparisons:
        test = mannwhitneyu(
            groups[group1],
            groups[group2],
            alternative="two-sided"
        )

        raw_p.append(test.pvalue)

    adjusted = multipletests(
        raw_p,
        method="fdr_bh"
    )[1]

    print("\nPairwise BH-adjusted results:")

    for comparison, p, adj in zip(
        comparisons, raw_p, adjusted
    ):
        print(
            f"{comparison[0]} vs {comparison[1]}: "
            f"raw p={p:.6f}, adjusted p={adj:.6f}"
        )

import matplotlib.pyplot as plt
import seaborn as sns

plot_df = results_df[
    results_df["Depth"].isin([1000, 2000])
].merge(
    metadata[["Sample_Name_s", "DiseaseState"]],
    left_on="Sample_ID",
    right_on="Sample_Name_s",
    how="inner"
)

fig, axes = plt.subplots(1, 2, figsize=(13, 5))

for ax, depth in zip(axes, [1000, 2000]):

    subset = plot_df[plot_df["Depth"] == depth]

    sns.boxplot(
        data=subset,
        x="DiseaseState",
        y="Expected_Richness",
        order=["CRC", "H", "nonCRC"],
        ax=ax
    )

    sns.stripplot(
        data=subset,
        x="DiseaseState",
        y="Expected_Richness",
        order=["CRC", "H", "nonCRC"],
        color="black",
        alpha=0.25,
        size=2,
        ax=ax
    )

    ax.set_title(f"Expected Richness at {depth} Reads")
    ax.set_xlabel("Disease Group")
    ax.set_ylabel("Expected Rarefied Richness")

plt.tight_layout()

plt.savefig(
    "gut microbiome analysis_/rarefied_richness_comparison.png",
    dpi=300,
    bbox_inches="tight"
)

plt.show()
