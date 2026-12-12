import pandas as pd

file = r"C:\Users\minar\OneDrive\Desktop\Gut microbiome T2D project\3 metadata\SraRunTable (1).csv"

df = pd.read_csv(file)
print("DATASET SHAPE:", df.shape)

print("\nALL COLUMN NAMES:")
for i, col in enumerate(df.columns, 1):
    print(f"{i}. {col}")

print("\nIMPORTANT METADATA:")
target_columns = [
    "BioSample",
    "Sample Name",
    "BioProject",
    "Assay Type",
    "LibrarySource",
    "LibraryLayout",
    "Platform",
    "Organism",
    "HOST"
]

available = [col for col in target_columns if col in df.columns]

print(df[available].head(10).to_string(index=False))
print("\nC GROUP: GUT VS ORAL")

c_samples = df[
    df["Sample Name"].isin(["C-a1", "C-b1"])
]

print(
    c_samples.to_string(index=False)
)
print("\nC GROUP RUN ACCESSIONS")

print(
    c_samples[
        ["Sample Name", "BioSample", "Run", "SRA Study"]
    ].to_string(index=False)
)
# Extract all C-group samples
c_group = df[
    df["Sample Name"].astype(str).str.startswith("C-")
]

# Keep relevant columns
c_group = c_group[
    ["Sample Name", "BioSample", "Run", "SRA Study"]
].sort_values("Sample Name")

print("\nALL C-GROUP ACCESSIONS:")
print(c_group.to_string(index=False))

# Save for NCBI validation
c_group.to_csv("c_group_accessions.csv", index=False)

print("\nTotal C-group samples:", len(c_group))
print("\nC-GROUP DISTRIBUTION")

c_group["Group"] = c_group["Sample Name"].str.extract(r"^(C-[ab])")

print(c_group["Group"].value_counts())

print("\nDUPLICATE RUN ACCESSIONS:")
print(c_group["Run"].duplicated().sum())

print("\nDUPLICATE BIOSAMPLES:")
print(c_group["BioSample"].duplicated().sum())

print("\nEXACT METADATA COLUMN NAMES")

for col in df.columns:
    if any(term in col.lower() for term in [
        "library", "strategy", "source",
        "selection", "host", "geo",
        "collection", "organism"
    ]):
        print(repr(col))
