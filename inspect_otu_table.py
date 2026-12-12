import pandas as pd
metadata_path = "gut microbiome analysis_/crc_baxter_results/crc_baxter.metadata.txt"

otu_path = "gut microbiome analysis_/crc_baxter_results/crc_baxter.otu_table.100.denovo"
# Load metadata
metadata = pd.read_csv(metadata_path, sep="\t")

# Read only the OTU table header
otu_header = pd.read_csv(otu_path, sep="\t", nrows=0)

metadata_ids = set(metadata["Sample_Name_s"].astype(str))
otu_ids = set(otu_header.columns[1:].astype(str))

print("METADATA SAMPLES:", len(metadata_ids))
print("OTU TABLE SAMPLES:", len(otu_ids))

print("\nSAMPLES IN METADATA BUT NOT OTU TABLE:")
print(metadata_ids - otu_ids)

print("\nSAMPLES IN OTU TABLE BUT NOT METADATA:")
print(otu_ids - metadata_ids)

print("\nALL SAMPLES MATCH:", metadata_ids == otu_ids)

# Count OTUs without loading the entire table into memory
with open(otu_path, "r", encoding="utf-8") as file:
    total_otus = sum(1 for _ in file) - 1

print("\nTOTAL OTUs:", total_otus)