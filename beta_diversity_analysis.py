import pandas as pd
import numpy as np
from scipy.spatial.distance import pdist, squareform
from scipy.stats import kruskal

from pathlib import Path

# Project directory
data_dir = Path("gut microbiome analysis_/crc_baxter_results")

# Load OTU table
otu_path = data_dir / "crc_baxter.otu_table.100.denovo"

otu_table = pd.read_csv(
    otu_path,
    sep=r"\s+",
    index_col=0
)

# Load metadata
metadata_path = data_dir / "crc_baxter.metadata.txt"

metadata = pd.read_csv(
    metadata_path,
    sep="\t"
)

# Convert sample IDs to strings
otu_table.columns = otu_table.columns.astype(str).str.strip().str.strip("'")
metadata["Sample_Name_s"] = (
    metadata["Sample_Name_s"].astype(str).str.strip()
)

# Align metadata with OTU table
metadata = metadata.set_index("Sample_Name_s")
metadata = metadata.loc[otu_table.columns]

print("OTU table shape:", otu_table.shape)
print("Metadata shape:", metadata.shape)
print("Sample IDs aligned:", all(otu_table.columns == metadata.index))
# Transpose: samples become rows, OTUs become columns
otu_samples = otu_table.T

# Convert raw counts into relative abundances
relative_abundance = otu_samples.div(
    otu_samples.sum(axis=1),
    axis=0
)

print("\nRELATIVE ABUNDANCE SHAPE")
print(relative_abundance.shape)

print("\nNORMALIZATION CHECK")
print(relative_abundance.sum(axis=1).head())

print(
    "\nAll sample sums equal 1:",
    np.allclose(relative_abundance.sum(axis=1), 1.0)
)
# Filter low-prevalence OTUs
prevalence = (otu_samples > 0).sum(axis=0)

selected_otus = prevalence[prevalence >= 25].index

filtered_abundance = relative_abundance[selected_otus]

print("\nBETA DIVERSITY FEATURE FILTERING")
print("Original OTUs:", otu_samples.shape[1])
print("Retained OTUs:", filtered_abundance.shape[1])
print("Samples:", filtered_abundance.shape[0])
from scipy.spatial.distance import pdist, squareform

# Calculate pairwise Bray-Curtis dissimilarity
bray_curtis_values = pdist(
    filtered_abundance.values,
    metric="braycurtis"
)

# Convert condensed distances into a square matrix
bray_curtis_matrix = squareform(bray_curtis_values)

bray_curtis_df = pd.DataFrame(
    bray_curtis_matrix,
    index=filtered_abundance.index,
    columns=filtered_abundance.index
)

print("\nBRAY-CURTIS DISTANCE MATRIX")
print("Shape:", bray_curtis_df.shape)
print("Minimum distance:", bray_curtis_df.values.min())
print("Maximum distance:", bray_curtis_df.values.max())
print("Mean distance:", bray_curtis_df.values.mean())

print(
    "Diagonal contains zeros:",
    np.allclose(np.diag(bray_curtis_matrix), 0)
)

print(
    "Matrix is symmetric:",
    np.allclose(bray_curtis_matrix, bray_curtis_matrix.T)
)

from skbio.stats.ordination import pcoa

# Convert Bray-Curtis matrix into PCoA coordinates
from skbio.stats.distance import DistanceMatrix
from skbio.stats.ordination import pcoa

# Preserve actual sample IDs in the distance matrix
distance_matrix = DistanceMatrix(
    bray_curtis_matrix,
    ids=filtered_abundance.index.astype(str)
)

# Perform PCoA
ordination = pcoa(
    distance_matrix,
    method="eigh",
    number_of_dimensions=3
)

# Extract coordinates
pcoa_coordinates = ordination.samples.copy()

# Add disease group information
pcoa_coordinates["DiseaseState"] = metadata.loc[
    pcoa_coordinates.index,
    "DiseaseState"
]

print("\nPCoA RESULTS")

print("\nExplained variation:")
print(ordination.proportion_explained.head(3))

print("\nFirst five sample coordinates:")
print(pcoa_coordinates.head())

# Save coordinates
pcoa_coordinates.to_csv(
    "gut microbiome analysis_/pcoa_coordinates.csv"
)
import matplotlib.pyplot as plt

# Plot PC1 against PC2
plt.figure(figsize=(10, 7))

colors = {
    "CRC": "red",
    "H": "blue",
    "nonCRC": "green"
}

for group in ["CRC", "H", "nonCRC"]:
    group_data = pcoa_coordinates[
        pcoa_coordinates["DiseaseState"] == group
    ]

    plt.scatter(
        group_data["PC1"],
        group_data["PC2"],
        label=group,
        color=colors[group],
        alpha=0.65,
        s=35
    )

plt.xlabel("PC1 (10.13%)")
plt.ylabel("PC2 (5.13%)")
plt.title("PCoA of Gut Microbial Communities (Bray-Curtis)")
plt.legend(title="Disease Group")
plt.grid(alpha=0.2)
plt.tight_layout()

plt.savefig(
    "gut microbiome analysis_/pcoa_plot.png",
    dpi=300
)

plt.show()
eigenvalues = ordination.eigvals

print("\nEIGENVALUE CHECK")
print("Largest eigenvalue:", eigenvalues.max())
print("Most negative eigenvalue:", eigenvalues.min())
print("Number of negative eigenvalues:", (eigenvalues < 0).sum())
from skbio.stats.distance import permanova

# Align group labels with distance matrix sample IDs
grouping = metadata.loc[
    list(distance_matrix.ids),
    "DiseaseState"
]

print("\nGROUP COUNTS")
print(grouping.value_counts())

# Run PERMANOVA
permanova_results = permanova(
    distance_matrix,
    grouping,
    permutations=999,
    seed=42
)

print("\nPERMANOVA RESULTS")
print(permanova_results)
from skbio.stats.distance import permdisp

# Run PERMDISP
permdisp_results = permdisp(
    distance_matrix,
    grouping,
    test="median",
    permutations=999,
    method="eigh",
    dimensions=10,
    seed=42
)

print("\nPERMDISP RESULTS")
print(permdisp_results)
from itertools import combinations
from statsmodels.stats.multitest import multipletests
from skbio.stats.distance import permanova, DistanceMatrix

# Disease group comparisons
groups_to_compare = ["CRC", "H", "nonCRC"]

pairwise_results = []

# Preserve sample IDs and their order
sample_ids = list(distance_matrix.ids)

for group1, group2 in combinations(groups_to_compare, 2):

    # Select samples belonging to the two groups
    selected_ids = grouping[
        grouping.isin([group1, group2])
    ].index.tolist()

    # Find their positions in the original distance matrix
    indices = [
        sample_ids.index(sample_id)
        for sample_id in selected_ids
    ]

    # Extract the corresponding distance submatrix
    pairwise_distances = distance_matrix.data[
        np.ix_(indices, indices)
    ]

    # Create a new distance matrix
    pairwise_dm = DistanceMatrix(
        pairwise_distances,
        ids=selected_ids
    )

    # Corresponding group labels
    pairwise_grouping = grouping.loc[selected_ids]

    # Run PERMANOVA
    result = permanova(
        pairwise_dm,
        pairwise_grouping,
        permutations=999,
        seed=42
    )

    pairwise_results.append({
        "Comparison": f"{group1} vs {group2}",
        "Pseudo_F": result["test statistic"],
        "P_value": result["p-value"]
    })

# Convert results to DataFrame
pairwise_df = pd.DataFrame(pairwise_results)

# Apply Benjamini-Hochberg correction
pairwise_df["Adjusted_P"] = multipletests(
    pairwise_df["P_value"],
    method="fdr_bh"
)[1]

print("\nPAIRWISE PERMANOVA RESULTS")
print(pairwise_df)

# Save results
pairwise_df.to_csv(
    "gut microbiome analysis_/pairwise_permanova_results.csv",
    index=False
)
print("\nAGE DATA CHECK")

print(metadata["Age_s"].describe())

print("\nMissing age values:")
print(metadata["Age_s"].isna().sum())

print("\nAge by disease group:")
print(
    metadata.groupby("DiseaseState")["Age_s"]
    .agg(["count", "mean", "std", "median", "min", "max"])
)