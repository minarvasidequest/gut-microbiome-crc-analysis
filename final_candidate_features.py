
import pandas as pd

# Load training data and statistical results
X_train = pd.read_csv("X_train_corrected.csv", index_col=0)
y_train = pd.read_csv("y_train.csv", index_col=0).squeeze("columns")

pairwise = pd.read_csv("pairwise_results.csv")

# Align sample IDs
X_train.index = X_train.index.astype(str)
y_train.index = y_train.index.astype(str)
y_train = y_train.loc[X_train.index]

# Taxonomic assignments from the RDP classification file
taxonomy = {
    "denovo196": ("Porphyromonas", "Porphyromonadaceae", 1.00),
    "denovo216": ("Porphyromonas", "Porphyromonadaceae", 1.00),
    "denovo404": ("Porphyromonas", "Porphyromonadaceae", 1.00),
    "denovo596": ("Parvimonas", "Clostridiales_Incertae Sedis XI", 1.00),
    "denovo664": ("Eubacterium", "Eubacteriaceae", 0.68),
    "denovo947": ("Anaerococcus", "Clostridiales_Incertae Sedis XI", 1.00),
    "denovo1172": ("Peptostreptococcus", "Peptostreptococcaceae", 1.00)
}

rows = []

for otu, (genus, family, confidence) in taxonomy.items():

    crc_mean = X_train.loc[y_train == "CRC", otu].mean()
    h_mean = X_train.loc[y_train == "H", otu].mean()
    noncrc_mean = X_train.loc[y_train == "nonCRC", otu].mean()

    crc_h = pairwise[
        (pairwise["OTU"] == otu) &
        (pairwise["Comparison"] == "CRC vs H")
    ]

    crc_noncrc = pairwise[
        (pairwise["OTU"] == otu) &
        (pairwise["Comparison"] == "CRC vs nonCRC")
    ]

    rows.append({
        "OTU": otu,
        "Genus": genus,
        "Family": family,
        "Genus_confidence": confidence,
        "CRC_mean": crc_mean,
        "H_mean": h_mean,
        "nonCRC_mean": noncrc_mean,
        "CRC_vs_H_FDR": crc_h["adjusted_p_value"].iloc[0],
        "CRC_vs_nonCRC_FDR": crc_noncrc["adjusted_p_value"].iloc[0]
    })

final_df = pd.DataFrame(rows)

final_df = final_df.sort_values("CRC_vs_H_FDR")

print("\nFINAL CANDIDATE MICROBIAL FEATURES\n")
print(final_df.to_string(index=False))

final_df.to_csv("final_candidate_features.csv", index=False)

print("\nSaved final_candidate_features.csv")
