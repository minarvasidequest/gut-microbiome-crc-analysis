
import pandas as pd

metadata_file = (
    "gut microbiome analysis_/crc_baxter_results/"
    "crc_baxter.metadata.txt"
)

metadata = pd.read_csv(
    metadata_file,
    sep="\t"
)

print("METADATA SHAPE:", metadata.shape)

print("\nAVAILABLE COLUMNS:")
print(metadata.columns.tolist())

print("\nAGE COLUMN:")
print(metadata["Age_s"].describe())

print("\nDISEASE GROUPS:")
print(metadata["DiseaseState"].value_counts())

print("\nSAMPLE ID EXAMPLE:")
print(metadata["Sample_Name_s"].head())

print("\nMISSING AGE VALUES:")
print(metadata["Age_s"].isna().sum())
