import pandas as pd

file = r"C:\Users\minar\OneDrive\Desktop\Gut microbiome T2D project\3 metadata\SraRunTable (1).csv"

df = pd.read_csv(file)

columns = [
    "Sample Name",
    "BioSample",
    "BioProject",
    "Assay Type",
    "LibrarySource",
    "LibraryLayout",
    "Organism",
    "Platform",
    "SRA Study"
]

print(df[columns].to_string(index=False))
print("\nC GROUP SAMPLES")

print(
    df[df["Sample Name"].isin(["C-a1", "C-b1"])]
    [["Sample Name", "BioSample"]]
    .to_string(index=False)
)
# Extract group from Sample Name
df["Group"] = df["Sample Name"].str.extract(
    r"^([A-C]-[ab])"
)

# Assign expected biological source
source_mapping = {
    "A-a": "Gut",
    "A-b": "Oral",
    "B-a": "Gut",
    "B-b": "Oral",
    "C-a": "Gut",
    "C-b": "Oral"
}

df["Expected_Source"] = df["Group"].map(source_mapping)

# Display group distribution
print("\nGROUP DISTRIBUTION")
print(df["Group"].value_counts().sort_index())

# Display sample mapping
print("\nEXPECTED CLASSIFICATION")
print(
    df[["Sample Name", "BioSample", "Group", "Expected_Source"]]
    .sort_values("Sample Name")
    .to_string(index=False)
)

# Save intermediate validation file
df.to_csv("expected_sample_classification.csv", index=False)
print("\nVALIDATION SUMMARY")

print("Total samples:", len(df))

print("Missing groups:", df["Group"].isna().sum())

print("Missing expected sources:",
      df["Expected_Source"].isna().sum())

print("\nExpected source distribution:")
print(df["Expected_Source"].value_counts())

print("\nDuplicate sample names:",
      df["Sample Name"].duplicated().sum())

print("\nDuplicate BioSample accessions:",
      df["BioSample"].duplicated().sum())