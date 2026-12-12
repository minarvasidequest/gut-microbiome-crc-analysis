
import pandas as pd

file1 = r"C:\Users\minar\OneDrive\Desktop\Gut microbiome T2D project\3 metadata\SraRunTable.csv"

file2 = r"C:\Users\minar\OneDrive\Desktop\Gut microbiome T2D project\3 metadata\SraRunTable (1).csv"

df1 = pd.read_csv(file1)
df2 = pd.read_csv(file2)
print("\nACCESSION CROSSWALK")

crosswalk = df1[["Run", "BioSample"]].merge(
    df2[["Run", "sample_acc"]],
    on="Run",
    how="inner",
    validate="one_to_one"
)

print(crosswalk.head(10).to_string(index=False))

crosswalk.to_csv(
    "accession_crosswalk.csv",
    index=False
)

print("\nCrosswalk saved successfully.")
print("\nFILE 1 COLUMNS:")
print(df1.columns.tolist())

print("\nFILE 2 COLUMNS:")
print(df2.columns.tolist())

print("\nFILE 1 SAMPLE:")
print(df1[["Run", "BioSample"]].head(10))

print("\nFILE 2 SAMPLE:")
print(df2[["Run", "sample_acc"]].head(10))

print("\nSAMPLE_ACC INVESTIGATION")

if "sample_acc" in df2.columns:
    print("Non-null values:", df2["sample_acc"].notna().sum())
    print("Unique values:", df2["sample_acc"].nunique())
    print("Missing values:", df2["sample_acc"].isna().sum())

    print("\nSample values:")
    print(df2[["Run", "sample_acc"]].head(10))


print("\nBIOSAMPLE CROSS-VALIDATION")

comparison = df1[["Run", "BioSample"]].merge(
    df2[["Run", "BioSample"]],
    on="Run",
    how="inner",
    suffixes=("_file1", "_file2")
)

comparison["matches"] = (
    comparison["BioSample_file1"].astype(str) ==
    comparison["BioSample_file2"].astype(str)
)

print("Total comparisons:", len(comparison))
print("Matching BioSamples:", comparison["matches"].sum())
print("Non-matching BioSamples:", (~comparison["matches"]).sum())

print("\nNon-matching examples:")
print(comparison[~comparison["matches"]].head(10))



# Validate Run IDs before merging

runs_file1 = set(df1["Run"].dropna())
runs_file2 = set(df2["Run"].dropna())

print("\nRUN ID VALIDATION")
print("File 1 total Run IDs:", len(runs_file1))
print("File 2 total Run IDs:", len(runs_file2))

print("Common Run IDs:", len(runs_file1 & runs_file2))
print("Only in File 1:", len(runs_file1 - runs_file2))
print("Only in File 2:", len(runs_file2 - runs_file1))

# Compare columns
print("Columns only in file 1:")
print(set(df1.columns) - set(df2.columns))

print("\nColumns only in file 2:")
print(set(df2.columns) - set(df1.columns))

# Check duplicate Run IDs
print("\nDuplicate Run IDs:")
print("File 1:", df1["Run"].duplicated().sum())
print("File 2:", df2["Run"].duplicated().sum())

# Compare common columns and records
common = list(df1.columns.intersection(df2.columns))

merged = df1[common].merge(
    df2[common],
    on="Run",
    suffixes=("_file1", "_file2")
)

print("\nMerged records:", len(merged))

# Check differences
for col in common:
    if col == "Run":
        continue

    left = merged[f"{col}_file1"].fillna("").astype(str)
    right = merged[f"{col}_file2"].fillna("").astype(str)

    differences = (left != right).sum()

    if differences:
        print(f"{col}: {differences} differences")

print("\nComparison complete.")

