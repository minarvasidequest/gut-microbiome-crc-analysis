import pandas as pd

file = r"C:\Users\minar\OneDrive\Desktop\Gut microbiome T2D project\3 metadata\SraRunTable (1).csv"
df = pd.read_csv(file)

print("\nAVAILABLE COLUMNS:")
print(df.columns.tolist())


# Extract sample group from Sample Name
df["Group_Prefix"] = (
    df["Sample Name"]
    .astype(str)
    .str.replace(r"\d+$", "", regex=True)
)

print("\nSAMPLE GROUP DISTRIBUTION")
print(df["Group_Prefix"].value_counts())

print("\nSAMPLE NAMES BY GROUP")
for group, samples in df.groupby("Group_Prefix"):
    print(f"\nGroup: {group}")
    print(samples["Sample Name"].tolist())

print("\nBIOPROJECT DISTRIBUTION")
print(df["BioProject"].value_counts())

print("\nBIOSAMPLE DISTRIBUTION")
print(df["BioSample"].value_counts())



print("\nSAMPLE DETAILS")
print("\nSAMPLE DETAILS")
print(
    df[["Sample Name", "BioSample", "Run", "Experiment", "BioProject"]]
    .head(20)
    .to_string(index=False)
)
print("\nGROUP DISTRIBUTION")
print(df["Group_Prefix"].value_counts().sort_index())

print("\nASSAY TYPE BY GROUP")
print(pd.crosstab(df["Group_Prefix"], df["Assay Type"]))

print("\nLIBRARY SOURCE BY GROUP")
print(pd.crosstab(df["Group_Prefix"], df["LibrarySource"]))

print("\nLIBRARY LAYOUT BY GROUP")
print(pd.crosstab(df["Group_Prefix"], df["LibraryLayout"]))

# Investigate additional metadata differences

metadata_columns = [
    "Library Name",
    "LibrarySelection",
    "LibrarySource",
    "LibraryLayout",
    "Platform",
    "HOST",
    "geo_loc_name",
    "Collection Date",
    "Organism",
    "BioSampleModel"
]

print("\nCORRECTED METADATA COMPARISON")

for column in metadata_columns:
    if column in df.columns:
        print(f"\n--- {column} ---")
        print(
            pd.crosstab(
                df["Group_Prefix"],
                df[column]
            ).to_string()
        )
    else:
        print(f"{column}: Not available")
df["Group"] = df["Sample Name"].str.extract(
    r"^([A-C])"
)

df["Sample_Type"] = df["Sample Name"].str.extract(
    r"^[A-C]-([ab])"
)

df["Participant"] = df["Sample Name"].str.extract(
    r"(\d+)$"
)

print("\nGROUP VS SAMPLE TYPE:")
print(pd.crosstab(df["Group"], df["Sample_Type"]))

print("\nSAMPLE PAIRS:")
print(
    df[["Sample Name", "BioSample", "Run"]]
    .sort_values("Sample Name")
    .head(30)
)
