
import pandas as pd
import matplotlib.pyplot as plt

importance = pd.read_csv(
    "random_forest_feature_importance.csv"
)

significant_otus = {
    "denovo596",
    "denovo216",
    "denovo404",
    "denovo196",
    "denovo1172",
    "denovo664",
    "denovo947"
}

top20 = importance.head(20).copy()

top20["Candidate"] = top20["OTU"].apply(
    lambda otu: (
        "Statistically significant"
        if otu in significant_otus
        else "Other selected feature"
    )
)

top20 = top20.sort_values("Importance")

plt.figure(figsize=(10, 8))

for category, group in top20.groupby("Candidate"):
    plt.barh(
        group["OTU"],
        group["Importance"],
        label=category
    )

plt.xlabel("Random Forest Feature Importance")
plt.ylabel("OTU")
plt.title("Top 20 Microbial Features in CRC Classification")
plt.legend()
plt.tight_layout()

plt.savefig(
    "random_forest_feature_importance.png",
    dpi=300
)

plt.show()

print("Saved random_forest_feature_importance.png")
