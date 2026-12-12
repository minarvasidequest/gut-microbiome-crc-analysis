import pandas as pd

df = pd.read_csv("c_group_detailed_biosample_metadata.csv")
df["Group"] = df["Sample Name"].str.extract(r"^C-([ab])")

df["Participant"] = df["Sample Name"].str.extract(r"^C-[ab](\d+)$")

print("DATASET SHAPE:")
print(df.shape)

print("\nAVAILABLE COLUMNS:")
print(df.columns.tolist())

print("\nFIRST 5 RECORDS:")
print(df.head().to_string(index=False))
paired = df.pivot(
    index="Participant",
    columns="Group",
    values=["host", "collection_date", "geo_loc_name", "lat_lon"]
)

print("\nPAIRED METADATA:")
print(paired.head(10))