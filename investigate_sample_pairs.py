import pandas as pd
df = pd.read_csv("ncbi_sra_full_metadata.csv")
parts = df["SampleName"].str.extract(r"^([A-C])-([ab])(\d+)$")

df["Cohort"] = parts[0]
df["Sample_Type"] = parts[1]
df["Participant_Number"] = parts[2]

pairs = df.pivot_table(
    index=["Cohort", "Participant_Number"],
    columns="Sample_Type",
    values="BioSample",
    aggfunc="first"
)

print("PAIR COUNTS BY COHORT:")
print(pairs.notna().groupby(level="Cohort").sum())

print("\nINCOMPLETE PAIRS:")
print(pairs[pairs.isna().any(axis=1)])

print("\nCOMPLETE PAIRS BY COHORT:")
print(pairs.dropna().groupby(level="Cohort").size())

print("\nTOTAL COMPLETE PAIRS:")
print(len(pairs.dropna()))
