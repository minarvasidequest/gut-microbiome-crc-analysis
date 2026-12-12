import pandas as pd
import numpy as np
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
metadata = pd.read_csv(metadata_path, sep="\t")

# Clean sample IDs
otu_table.columns = (
    otu_table.columns.astype(str).str.strip().str.strip("'")
)

metadata["Sample_Name_s"] = (
    metadata["Sample_Name_s"].astype(str).str.strip()
)

metadata = metadata.set_index("Sample_Name_s")

# Align metadata with OTU table
metadata = metadata.loc[otu_table.columns]

print("OTU table shape:", otu_table.shape)
print("Metadata shape:", metadata.shape)
print("Sample IDs aligned:",
      list(otu_table.columns) == list(metadata.index))

print("\nDisease group counts:")
print(metadata["DiseaseState"].value_counts())

print("\nAge summary:")
print(metadata["Age_s"].describe())
from scipy.spatial.distance import pdist, squareform
from skbio.stats.distance import DistanceMatrix

# Transpose: samples as rows, OTUs as columns
otu_samples = otu_table.T

# Calculate OTU prevalence
prevalence = (otu_samples > 0).sum(axis=0)

# Retain OTUs present in at least 25 samples
selected_otus = prevalence[prevalence >= 25].index

filtered_otu = otu_samples[selected_otus]

print("\nFEATURE FILTERING")
print("Original OTUs:", otu_samples.shape[1])
print("Retained OTUs:", filtered_otu.shape[1])
print("Samples:", filtered_otu.shape[0])

# Convert counts to relative abundance
# Calculate relative abundance using ALL original OTUs
relative_abundance = otu_samples.div(
    otu_samples.sum(axis=1),
    axis=0
)

# Retain the same 3,342 prevalent OTUs
filtered_abundance = relative_abundance[selected_otus]

print("\nFILTERED RELATIVE ABUNDANCE")
print("Shape:", filtered_abundance.shape)

# Verify normalization convention
print(
    "First five sample sums:",
    filtered_abundance.sum(axis=1).head()
)

# Calculate Bray-Curtis distances
bray_values = pdist(
    filtered_abundance.values,
    metric="braycurtis"
)

bray_matrix = squareform(bray_values)

# Preserve sample IDs
distance_matrix = DistanceMatrix(
    bray_matrix,
    ids=filtered_abundance.index.astype(str)
)

print("\nBRAY-CURTIS DISTANCE MATRIX")
print("Shape:", distance_matrix.shape)
print("Minimum:", distance_matrix.data.min())
print("Maximum:", distance_matrix.data.max())
print(
    "Symmetric:",
    np.allclose(distance_matrix.data, distance_matrix.data.T)
)
# Prepare statistical predictors

# Align metadata to distance matrix sample IDs
analysis_metadata = metadata.loc[
    list(distance_matrix.ids)
].copy()

# Encode disease group as categorical
analysis_metadata["DiseaseState"] = pd.Categorical(
    analysis_metadata["DiseaseState"],
    categories=["H", "CRC", "nonCRC"]
)

# Convert age to numeric
analysis_metadata["Age_s"] = pd.to_numeric(
    analysis_metadata["Age_s"]
)

# Create dummy variables for disease group
disease_dummies = pd.get_dummies(
    analysis_metadata["DiseaseState"],
    drop_first=True,
    dtype=float
)

# Center age around its mean
age_centered = (
    analysis_metadata["Age_s"]
    - analysis_metadata["Age_s"].mean()
)

# Construct design matrix
design_matrix = pd.DataFrame({
    "Intercept": 1.0,
    "CRC": disease_dummies["CRC"],
    "nonCRC": disease_dummies["nonCRC"],
    "Age": age_centered
}, index=analysis_metadata.index)

print("\nDESIGN MATRIX")
print(design_matrix.head())

print("\nDESIGN MATRIX SHAPE:")
print(design_matrix.shape)

print("\nCHECK FOR MISSING VALUES:")
print(design_matrix.isna().sum())

print("\nDESIGN MATRIX RANK:")
print(np.linalg.matrix_rank(design_matrix.values))
from scipy.linalg import eigh

# Step 4A: Gower centering of Bray-Curtis distances

D = distance_matrix.data
n = D.shape[0]

# Squared distance matrix
D_squared = D ** 2

# Centering matrix
J = np.eye(n) - np.ones((n, n)) / n

# Gower-centered matrix
G = -0.5 * J @ D_squared @ J

# Symmetrize to reduce numerical error
G = (G + G.T) / 2

print("\nGOWER MATRIX")
print("Shape:", G.shape)
print("Symmetric:", np.allclose(G, G.T))

# Step 4B: Eigen decomposition

eigenvalues, eigenvectors = eigh(G)

# Retain positive eigenvalues
positive = eigenvalues > 1e-10

eigenvalues_positive = eigenvalues[positive]
eigenvectors_positive = eigenvectors[:, positive]

# Construct principal coordinate scores
Y = eigenvectors_positive * np.sqrt(eigenvalues_positive)

print("\nPRINCIPAL COORDINATE SCORES")
print("Shape:", Y.shape)
print("Positive eigenvalues:", len(eigenvalues_positive))
print("Negative eigenvalues:", np.sum(eigenvalues < -1e-10))
# Examine positive and negative eigenvalues

positive_eigenvalues = eigenvalues[eigenvalues > 1e-10]
negative_eigenvalues = eigenvalues[eigenvalues < -1e-10]

print("\nEIGENVALUE DIAGNOSTICS")

print("Largest positive eigenvalue:",
      positive_eigenvalues.max())

print("Most negative eigenvalue:",
      negative_eigenvalues.min())

print("Sum of positive eigenvalues:",
      positive_eigenvalues.sum())

print("Sum of absolute negative eigenvalues:",
      abs(negative_eigenvalues).sum())

print("Negative-to-positive eigenvalue ratio:",
      abs(negative_eigenvalues).sum() /
      positive_eigenvalues.sum())
# AGE-ADJUSTED DISTANCE-BASED MODEL

# Reduced model: Intercept + Age
X_reduced = design_matrix[["Intercept", "Age"]].to_numpy()

# Full model: Intercept + Age + DiseaseState
X_full = design_matrix[
    ["Intercept", "Age", "CRC", "nonCRC"]
].to_numpy()

# Projection matrices
H_reduced = (
    X_reduced @ np.linalg.pinv(X_reduced)
)

H_full = (
    X_full @ np.linalg.pinv(X_full)
)

# Identity matrix
I = np.eye(n)

# Degrees of freedom
df_disease = np.linalg.matrix_rank(X_full) - np.linalg.matrix_rank(X_reduced)
df_residual = n - np.linalg.matrix_rank(X_full)

# Additional variation explained by DiseaseState
SS_disease = np.trace(
    (H_full - H_reduced) @ G
)

# Residual variation after the full model
SS_residual = np.trace(
    (I - H_full) @ G
)

# Partial pseudo-F statistic
pseudo_F = (
    (SS_disease / df_disease) /
    (SS_residual / df_residual)
)

print("\nAGE-ADJUSTED DISTANCE-BASED MODEL")

print("Disease degrees of freedom:", df_disease)
print("Residual degrees of freedom:", df_residual)
print("Disease sum of squares:", SS_disease)
print("Residual sum of squares:", SS_residual)
print("Age-adjusted pseudo-F:", pseudo_F)
# VALIDATE SIGNED EIGENVALUE REPRESENTATION

keep = np.abs(eigenvalues) > 1e-10

Z = (
    eigenvectors[:, keep]
    * np.sqrt(np.abs(eigenvalues[keep]))
)

eigenvalue_signs = np.sign(eigenvalues[keep])

# Reconstruct the Gower matrix
G_reconstructed = (
    Z * eigenvalue_signs
) @ Z.T

reconstruction_error = np.max(
    np.abs(G - G_reconstructed)
)

print("\nGOWER MATRIX RECONSTRUCTION CHECK")
print("Number of retained eigenvalues:", keep.sum())
print("Maximum absolute reconstruction error:",
      reconstruction_error)
# AGE-ADJUSTED FREEDMAN-LANE-STYLE PERMUTATION TEST

# Use the complete signed eigenvalue representation
Z = Z
signs = eigenvalue_signs

# QR decomposition of reduced and full design matrices
Q_reduced, _ = np.linalg.qr(X_reduced)
Q_full, _ = np.linalg.qr(X_full)

# Projection matrices
H_reduced = Q_reduced @ Q_reduced.T
H_full = Q_full @ Q_full.T

# Matrices for the two sums of squares
A_disease = H_full - H_reduced
A_residual = np.eye(n) - H_full

# Fit reduced model to the signed coordinate representation
Z_fitted = H_reduced @ Z
Z_residual = Z - Z_fitted

# Function to calculate pseudo-F using signed coordinates
def calculate_pseudo_f(Z_input):

    disease_ss = np.sum(
        signs * np.sum(
            Z_input * (A_disease @ Z_input),
            axis=0
        )
    )

    residual_ss = np.sum(
        signs * np.sum(
            Z_input * (A_residual @ Z_input),
            axis=0
        )
    )

    f_stat = (
        (disease_ss / df_disease) /
        (residual_ss / df_residual)
    )

    return f_stat


# Check that the reconstructed observed statistic matches
observed_f = calculate_pseudo_f(Z)

print("Observed pseudo-F:", observed_f)
print("Previously calculated pseudo-F:", pseudo_F)

# Permutations
n_permutations = 999
rng = np.random.default_rng(42)

permuted_f_values = []

for i in range(n_permutations):

    # Randomly permute rows of reduced-model residuals
    permutation = rng.permutation(n)

    permuted_residuals = Z_residual[permutation, :]

    # Construct pseudo-response under the null model
    Z_permuted = Z_fitted + permuted_residuals

    # Calculate pseudo-F
    f_value = calculate_pseudo_f(Z_permuted)

    permuted_f_values.append(f_value)


permuted_f_values = np.array(permuted_f_values)

# Permutation p-value
p_value = (
    1 + np.sum(permuted_f_values >= observed_f)
) / (n_permutations + 1)

print("\nAGE-ADJUSTED PERMUTATION TEST")
print("Number of permutations:", n_permutations)
print("Observed pseudo-F:", observed_f)
print("Mean permuted pseudo-F:", permuted_f_values.mean())
print("Permutation p-value:", p_value)
print("\nPERMUTATION DISTRIBUTION CHECK")

# FINAL AGE-ADJUSTED PERMUTATION RUN

n_permutations = 9999
rng = np.random.default_rng(42)

permuted_f_values = np.empty(n_permutations)

for i in range(n_permutations):

    permutation = rng.permutation(n)

    permuted_residuals = Z_residual[permutation, :]

    Z_permuted = Z_fitted + permuted_residuals

    permuted_f_values[i] = calculate_pseudo_f(Z_permuted)


# Calculate final permutation p-value
p_value_final = (
    1 + np.sum(permuted_f_values >= observed_f)
) / (n_permutations + 1)


print("\nFINAL AGE-ADJUSTED PERMUTATION TEST")

print("Number of permutations:", n_permutations)
print("Observed pseudo-F:", observed_f)
print("Mean permuted pseudo-F:", permuted_f_values.mean())

print("Permutations >= observed:",
      np.sum(permuted_f_values >= observed_f))

print("Final permutation p-value:", p_value_final)
print("\nGENDER DISTRIBUTION")
print(metadata["Gender_s"].value_counts(dropna=False))

print("\nBMI SUMMARY")
print(metadata["BMI_s"].describe())
# Convert BMI to numeric
metadata["BMI_s"] = pd.to_numeric(
    metadata["BMI_s"],
    errors="coerce"
)

print("\nBMI DATA TYPE:")
print(metadata["BMI_s"].dtype)

print("\nBMI SUMMARY:")
print(metadata["BMI_s"].describe())

print("\nMISSING BMI VALUES:")
print(metadata["BMI_s"].isna().sum())

print("\nGENDER CATEGORIES:")
print(metadata["Gender_s"].value_counts())
# Investigate zero and missing BMI values

print("\nZERO BMI RECORDS:")
print(
    metadata.loc[
        metadata["BMI_s"] == 0,
        ["Age_s", "Gender_s", "DiseaseState", "diagnosis_s", "BMI_s"]
    ]
)

print("\nMISSING BMI RECORDS:")
print(
    metadata.loc[
        metadata["BMI_s"].isna(),
        ["Age_s", "Gender_s", "DiseaseState", "diagnosis_s", "BMI_s"]
    ]
)

print("\nBMI VALUES BELOW 10:")
print(
    metadata.loc[
        metadata["BMI_s"].between(0, 10),
        ["Age_s", "Gender_s", "DiseaseState", "BMI_s"]
    ]
)
# Treat BMI = 0 as missing
metadata.loc[metadata["BMI_s"] == 0, "BMI_s"] = np.nan

print("\nCLEANED BMI SUMMARY")
print(metadata["BMI_s"].describe())

print("\nMISSING BMI VALUES")
print(metadata["BMI_s"].isna().sum())

print("\nVALID BMI OBSERVATIONS")
print(metadata["BMI_s"].notna().sum())
print("\nBMI MISSINGNESS BY DISEASE GROUP")

print(
    metadata.assign(
        BMI_missing=metadata["BMI_s"].isna()
    ).groupby("DiseaseState", observed=True)["BMI_missing"]
    .agg(["sum", "count"])
)
# COMPLETE-CASE DATASET FOR ADJUSTED BETA DIVERSITY

# Keep samples with valid BMI, age and gender
valid_metadata = metadata.dropna(
    subset=["BMI_s", "Age_s", "Gender_s"]
).copy()

# Select only the matching microbiome samples
valid_abundance = filtered_abundance.loc[
    valid_metadata.index
].copy()

# Confirm alignment
print("\nCOMPLETE-CASE DATASET")

print("Metadata shape:", valid_metadata.shape)
print("Abundance shape:", valid_abundance.shape)

print("\nDisease group counts:")
print(valid_metadata["DiseaseState"].value_counts())

print("\nGender counts:")
print(valid_metadata["Gender_s"].value_counts())

print("\nMissing values:")
print(
    valid_metadata[
        ["Age_s", "BMI_s", "Gender_s"]
    ].isna().sum()
)

print(
    "\nSample IDs aligned:",
    valid_metadata.index.equals(valid_abundance.index)
)
from scipy.spatial.distance import pdist, squareform
from scipy.linalg import eigh
from skbio.stats.distance import DistanceMatrix

# STEP 1: Calculate Bray-Curtis distances
bray_values_488 = pdist(
    valid_abundance.values,
    metric="braycurtis"
)

bray_matrix_488 = squareform(bray_values_488)

distance_matrix_488 = DistanceMatrix(
    bray_matrix_488,
    ids=valid_abundance.index.astype(str)
)

print("\nNEW BRAY-CURTIS DISTANCE MATRIX")
print("Shape:", distance_matrix_488.shape)
print("Minimum:", bray_matrix_488.min())
print("Maximum:", bray_matrix_488.max())
print("Symmetric:", np.allclose(
    bray_matrix_488,
    bray_matrix_488.T
))
# STEP 2: Prepare metadata for the 488 samples

analysis_metadata_488 = valid_metadata.loc[
    list(distance_matrix_488.ids)
].copy()

# Set categorical reference groups
analysis_metadata_488["DiseaseState"] = pd.Categorical(
    analysis_metadata_488["DiseaseState"],
    categories=["H", "CRC", "nonCRC"]
)

analysis_metadata_488["Gender_s"] = pd.Categorical(
    analysis_metadata_488["Gender_s"],
    categories=["female", "male"]
)

# Center continuous variables
age_centered = (
    analysis_metadata_488["Age_s"]
    - analysis_metadata_488["Age_s"].mean()
)

bmi_centered = (
    analysis_metadata_488["BMI_s"]
    - analysis_metadata_488["BMI_s"].mean()
)

# Create categorical dummy variables
disease_dummies = pd.get_dummies(
    analysis_metadata_488["DiseaseState"],
    drop_first=True,
    dtype=float
)

gender_dummies = pd.get_dummies(
    analysis_metadata_488["Gender_s"],
    drop_first=True,
    dtype=float
)

# Reduced model: Age + BMI + Gender
X_reduced_488 = pd.DataFrame({
    "Intercept": 1.0,
    "Age": age_centered,
    "BMI": bmi_centered,
    "Gender_male": gender_dummies["male"]
}, index=analysis_metadata_488.index)

# Full model: Age + BMI + Gender + Disease
X_full_488 = pd.concat(
    [
        X_reduced_488,
        disease_dummies[["CRC", "nonCRC"]]
    ],
    axis=1
)

print("\nREDUCED DESIGN MATRIX")
print(X_reduced_488.head())
print("Shape:", X_reduced_488.shape)
print("Rank:", np.linalg.matrix_rank(X_reduced_488))

print("\nFULL DESIGN MATRIX")
print(X_full_488.head())
print("Shape:", X_full_488.shape)
print("Rank:", np.linalg.matrix_rank(X_full_488))

print("\nMISSING VALUES")
print(X_full_488.isna().sum())
# STEP 3: GOWER TRANSFORMATION FOR 488 SAMPLES

D = distance_matrix_488.data

n_488 = D.shape[0]

# Square the distance matrix
D_squared_488 = D ** 2

# Centering matrix
J_488 = (
    np.eye(n_488) -
    np.ones((n_488, n_488)) / n_488
)

# Gower-centered matrix
G_488 = -0.5 * J_488 @ D_squared_488 @ J_488

# Ensure numerical symmetry
G_488 = (G_488 + G_488.T) / 2

print("\nNEW GOWER MATRIX")
print("Shape:", G_488.shape)
print("Symmetric:", np.allclose(G_488, G_488.T))
print("Diagonal mean:", np.diag(G_488).mean())

# Eigenvalue diagnostics
eigenvalues_488 = eigh(
    G_488,
    eigvals_only=True
)

positive_488 = eigenvalues_488[eigenvalues_488 > 1e-10]
negative_488 = eigenvalues_488[eigenvalues_488 < -1e-10]

print("\nEIGENVALUE DIAGNOSTICS")
print("Positive eigenvalues:", len(positive_488))
print("Negative eigenvalues:", len(negative_488))
print("Largest positive:", positive_488.max())
print("Most negative:", negative_488.min())

print(
    "Negative-to-positive ratio:",
    abs(negative_488).sum() / positive_488.sum()
)
# STEP 4: FULLY ADJUSTED DISTANCE-BASED MODEL

# Convert design matrices to NumPy arrays
Xr = X_reduced_488.to_numpy()
Xf = X_full_488.to_numpy()

# QR decomposition
Qr, _ = np.linalg.qr(Xr)
Qf, _ = np.linalg.qr(Xf)

# Projection matrices
Hr = Qr @ Qr.T
Hf = Qf @ Qf.T

# Identity matrix
I = np.eye(n_488)

# Degrees of freedom
rank_reduced = np.linalg.matrix_rank(Xr)
rank_full = np.linalg.matrix_rank(Xf)

df_disease_488 = rank_full - rank_reduced
df_residual_488 = n_488 - rank_full

# Additional disease-associated variation
SS_disease_488 = np.trace(
    (Hf - Hr) @ G_488
)

# Residual variation
SS_residual_488 = np.trace(
    (I - Hf) @ G_488
)

# Calculate pseudo-F
pseudo_F_488 = (
    (SS_disease_488 / df_disease_488) /
    (SS_residual_488 / df_residual_488)
)

print("\nFULLY ADJUSTED DISTANCE-BASED MODEL")

print("Disease degrees of freedom:", df_disease_488)
print("Residual degrees of freedom:", df_residual_488)

print("Disease sum of squares:", SS_disease_488)
print("Residual sum of squares:", SS_residual_488)

print("Age + BMI + Gender adjusted pseudo-F:", pseudo_F_488)
print("Reduced design:", X_reduced_488.shape)
print("Full design:", X_full_488.shape)
print("Distance matrix:", distance_matrix_488.data.shape)
print("Gower matrix:", G_488.shape)

print("\nReduced model columns:")
print(X_reduced_488.columns.tolist())

print("\nFull model columns:")
print(X_full_488.columns.tolist())

# EXPORT DATA FOR R PERMANOVA VALIDATION

valid_abundance.to_csv(
    "bray_abundance_488.csv",
    index=True
)

valid_metadata[
    ["DiseaseState", "Age_s", "BMI_s", "Gender_s"]
].to_csv(
    "bray_metadata_488.csv",
    index=True
)

print("Export completed!")
print("Abundance:", valid_abundance.shape)
print("Metadata:", valid_metadata.shape)
