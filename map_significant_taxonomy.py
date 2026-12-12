
import pandas as pd

taxonomy_file = (
    "gut microbiome analysis_/crc_baxter_results/"
    "RDP/RDP_classifications.denovo.txt"
)

significant_otus = [
    "denovo596",
    "denovo216",
    "denovo404",
    "denovo196",
    "denovo1172",
    "denovo664",
    "denovo947"
]

import shlex

taxonomy_rows = []

with open(taxonomy_file, "r", encoding="utf-8") as file:
    for line in file:
        fields = shlex.split(line)

        if not fields:
            continue

        otu = fields[0]

        if otu in significant_otus:
            taxonomy_rows.append(fields)

for row in taxonomy_rows:
    print("\nOTU:", row[0])

    for i in range(1, len(row) - 2, 3):
        taxon = row[i]
        rank = row[i + 1]
        confidence = row[i + 2]

        print(f"{rank}: {taxon} (confidence: {confidence})")

# Save the raw classifications for further analysis
with open("significant_otu_taxonomy.txt", "w", encoding="utf-8") as output:
    for row in taxonomy_rows:
        output.write("\t".join(row) + "\n")

print("\nSaved significant_otu_taxonomy.txt")
