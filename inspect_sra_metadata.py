import pandas as pd
df = pd.read_csv("ncbi_sra_full_metadata.csv")
print("DATASET SHAPE:")
print(df.shape)

print("\nAVAILABLE COLUMNS:")
print(df.columns.tolist())

# Important biological metadata
target_columns = [
    "SampleName",
    "LibraryName",
    "Subject_ID",
    "Sex",
    "Disease",
    "Affection_Status",
    "Analyte_Type",
    "Body_Site",
    "source"
]

available = [col for col in target_columns if col in df.columns]

print("\nIMPORTANT METADATA:")
print(df[available].to_string(index=False))

for col in ["Disease", "Body_Site", "Affection_Status",
            "Analyte_Type", "Sex"]:
    if col in df.columns:
        print(f"\n--- {col} ---")
        print(df[col].value_counts(dropna=False))


print("\nNON-NULL VALUES PER COLUMN:")
print(df.notna().sum().sort_values(ascending=False).to_string())

print("\nFIRST 5 RECORDS:")
print(df.head().to_string())
columns_to_check = [
    "SampleType",
    "ScientificName",
    "Tumor",
    "TaxID",
    "LibraryName",
    "LibraryStrategy",
    "LibrarySource",
    "LibraryLayout",
    "Platform",
    "Model",
    "BioProject",
    "Experiment",
    "CenterName"
]

for col in columns_to_check:
    print(f"\n--- {col} ---")
    print("Unique values:", df[col].nunique())
    print(df[col].value_counts().head(10))