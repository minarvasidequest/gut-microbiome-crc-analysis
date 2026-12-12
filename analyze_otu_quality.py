
import pandas as pd

otu_path = "gut microbiome analysis_/crc_baxter_results/crc_baxter.otu_table.100.denovo"

sample_totals = None
nonzero_counts = None

total_otus = 0
zero_otus = 0
missing_values = 0
negative_values = 0

minimum = float("inf")
maximum = float("-inf")

for chunk in pd.read_csv(
    otu_path,
    sep="\t",
    index_col=0,
    chunksize=5000
):
    values = chunk.apply(pd.to_numeric, errors="coerce")

    missing_values += values.isna().sum().sum()

    values = values.fillna(0)

    negative_values += (values < 0).sum().sum()

    totals = values.sum(axis=0)
    nonzero = (values > 0).sum(axis=0)

    if sample_totals is None:
        sample_totals = totals
        nonzero_counts = nonzero
    else:
        sample_totals += totals
        nonzero_counts += nonzero

    row_totals = values.sum(axis=1)

    zero_otus += (row_totals == 0).sum()
    total_otus += len(values)

    minimum = min(minimum, values.min().min())
    maximum = max(maximum, values.max().max())

print("TOTAL OTUs:", total_otus)
print("ZERO-ABUNDANCE OTUs:", zero_otus)
print("MISSING VALUES:", missing_values)
print("NEGATIVE VALUES:", negative_values)
print("MINIMUM ABUNDANCE:", minimum)
print("MAXIMUM ABUNDANCE:", maximum)

print("\nSAMPLE READ DEPTH SUMMARY:")
print(sample_totals.describe())

print("\nNONZERO OTUs PER SAMPLE:")
print(nonzero_counts.describe())
