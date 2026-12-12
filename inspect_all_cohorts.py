
import pandas as pd

df = pd.read_csv("ncbi_sra_full_metadata.csv")
# Extract cohort and sample suffix from SampleName
df["Cohort"] = df["SampleName"].str.extract(r"^([A-C])")
df["Suffix"] = df["SampleName"].str.extract(r"^[A-C]-([ab])")

print("\nCOHORT DISTRIBUTION:")
print(df["Cohort"].value_counts().sort_index())

print("\nCOHORT AND SAMPLE SUFFIX DISTRIBUTION:")
print(pd.crosstab(df["Cohort"], df["Suffix"]))

print("DATASET SHAPE:")
print(df.shape)

print("\nAVAILABLE COLUMNS:")
print(df.columns.tolist())

# Inspect sample naming
print("\nSAMPLE NAME DISTRIBUTION:")
print(df["SampleName"].value_counts().head(10))

# Inspect sample types
print("\nSAMPLE TYPE DISTRIBUTION:")
print(df["SampleType"].value_counts(dropna=False))

# Inspect library names
print("\nLIBRARY NAME DISTRIBUTION:")
print(df["LibraryName"].value_counts().head(10))

# Check BioSample uniqueness
print("\nBIOSAMPLE VALIDATION:")
print("Total records:", len(df))
print("Unique BioSamples:", df["BioSample"].nunique())
print("Duplicate BioSamples:", df["BioSample"].duplicated().sum())
columns_to_inspect = [
    "SampleName",
    "Subject_ID",
    "Sex",
    "Disease",
    "Affection_Status",
    "Analyte_Type",
    "Body_Site",
    "Tumor",
    "Histological_Type"
]

print("\nBIOLOGICAL METADATA:")
print(df[columns_to_inspect].to_string(index=False))
print("\nSAMPLE METADATA EXAMPLES:")

print(
    df[df["SampleName"].isin(["A-a1", "A-b1"])][
        ["SampleName", "BioSample", "Sample", "ScientificName"]
    ].to_string(index=False)
)