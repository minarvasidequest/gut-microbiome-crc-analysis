
import pandas as pd

file = r"C:\Users\minar\OneDrive\Desktop\Gut microbiome T2D project\3 metadata\SraRunTable (1).csv"

df = pd.read_csv(file)

# Check missing values across every column
print("MISSING VALUE REPORT")
missing = df.isnull().sum()

for column, count in missing.items():
    if count > 0:
        print(f"{column}: {count} ({count / len(df) * 100:.2f}%)")

# Inspect important metadata
columns = [
    "Run",
    "BioSample",
    "sample_acc",
    "Sample Name",
    "LibraryLayout",
    "LibrarySource",
    "LibrarySelection",
    "Collection_Date",
    "geo_loc_name"
]

print("\nIMPORTANT METADATA")
print(df[columns].head(10).to_string(index=False))

# Check unique biological samples
print("\nUNIQUE BIOSAMPLES:", df["BioSample"].nunique())

print("UNIQUE SAMPLE NAMES:", df["Sample Name"].nunique())

print("UNIQUE SRA SAMPLE ACCESSIONS:", df["sample_acc"].nunique())
# Check whether one BioSample maps to multiple runs

runs_per_sample = df.groupby("BioSample")["Run"].nunique()

print("\nRUNS PER BIOSAMPLE:")
print(runs_per_sample.value_counts())

print("\nSAMPLES WITH MULTIPLE RUNS:")
print(runs_per_sample[runs_per_sample > 1])
# Inspect study-related metadata

for column in df.columns:
    print(f"\n{column}:")
    print(df[column].value_counts().head(20))
    # Investigate sample group prefixes

df["Group_Prefix"] = (
    df["Sample Name"].str.split("-").str[0]
)

print("\nSAMPLE GROUP DISTRIBUTION:")
print(df["Group_Prefix"].value_counts())

print("\nSAMPLE NAMES BY GROUP:")

for group, samples in df.groupby("Group_Prefix"):
    print(f"\nGroup: {group}")
    print(samples["Sample Name"].tolist())