import pandas as pd

df = pd.read_csv("c_group_accessions.csv")

print("SHAPE:", df.shape)
print("\nCOLUMNS:")
print(df.columns.tolist())

print("\nFIRST 10 RECORDS:")
print(df.head(10).to_string(index=False))