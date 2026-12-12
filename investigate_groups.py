
import pandas as pd

path = r"C:\Users\minar\OneDrive\Desktop\Gut microbiome T2D project\3 metadata\SraRunTable.csv"

df = pd.read_csv(path)

# Extract group and sample-type prefixes
df["Group"] = df["Sample Name"].str.split("-").str[0]
df["Sample_Type_Code"] = df["Sample Name"].str.split("-").str[1].str[0]

print("GROUP DISTRIBUTION")
print(pd.crosstab(df["Group"], df["Sample_Type_Code"]))

print("\nSAMPLE NAME EXAMPLES")

for group, data in df.groupby("Group"):
    print(f"\nGroup {group}")
    print(data["Sample Name"].head(15).tolist())

print("\nAVAILABLE METADATA COLUMNS")
print(df.columns.tolist())

print("\nREPRESENTATIVE SAMPLE METADATA")

columns_to_show = [
    col for col in [
        "Sample Name",
        "BioSample",
        "sample_acc",
        "Experiment"
    ]
    if col in df.columns
]

for group in sorted(df["Group"].unique()):
    subset = df[df["Group"] == group]

    print(f"\nGROUP {group}")

    print(
        subset[columns_to_show]
        .head(10)
        .to_string(index=False)
    )
    
# Extract participant identifier
df["Participant_ID"] = (
    df["Sample Name"].str.split("-").str[1].str[1:]
)

print("\nPAIRING VALIDATION")

for group, data in df.groupby("Group"):

    a_ids = set(
        data.loc[data["Sample_Type_Code"] == "a", "Participant_ID"]
    )

    b_ids = set(
        data.loc[data["Sample_Type_Code"] == "b", "Participant_ID"]
    )

    print(f"\nGroup {group}")
    print("A samples:", len(a_ids))
    print("B samples:", len(b_ids))
    print("Matched participants:", len(a_ids & b_ids))
    print("Only A:", sorted(a_ids - b_ids))
    print("Only B:", sorted(b_ids - a_ids))

# Inspect one matched pair from each group

print("\nSAMPLE PAIR ACCESSIONS")

for group in sorted(df["Group"].unique()):

    subset = df[df["Group"] == group]

    participant = sorted(
        subset["Participant_ID"].unique()
    )[0]

    pair = subset[
        subset["Participant_ID"] == participant
    ]

    print(f"\nGroup: {group}, Participant: {participant}")

    print(
        pair[
            ["Sample Name", "BioSample", "Run"]
        ].to_string(index=False)
    )

# Investigate exact metadata for one matched participant

samples_to_check = ["A-a1", "A-b1"]

for sample in samples_to_check:
    row = df[df["Sample Name"] == sample]

    print(f"\n{'=' * 40}")
    print(f"SAMPLE: {sample}")
    print(row[[
        "Sample Name",
        "BioSample",
        "Run",
        "Experiment",
        "BioProject"
    ]].to_string(index=False))

# Verify representative samples from Groups B and C

samples_to_check = [
    "B-a1", "B-b1",
    "C-a1", "C-b1"
]

columns = [
    "Sample Name",
    "BioSample",
    "Run",
    "Experiment",
    "BioProject"
]

for sample in samples_to_check:
    row = df.loc[df["Sample Name"] == sample, columns]

    print(f"\n--- {sample} ---")
    print(row.to_string(index=False))


