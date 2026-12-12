
from pathlib import Path

file_path = Path(
    "gut microbiome analysis_/crc_baxter_results/"
    "crc_baxter.otu_table.100.denovo"
)

print("File exists:", file_path.exists())
print("File size (GB):", round(file_path.stat().st_size / (1024**3), 2))

with open(file_path, "r", encoding="utf-8") as file:
    for i in range(5):
        line = file.readline()
        print(f"\nLINE {i + 1}:")
        print(line[:1000])
