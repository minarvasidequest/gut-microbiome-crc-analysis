
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns

from sklearn.metrics import (
    confusion_matrix,
    roc_curve,
    auc
)

# Load predictions
results = pd.read_csv("final_test_predictions.csv")

y_true = results["Actual"]
y_pred = results["Predicted"]
y_prob = results["CRC_Probability"]

# 1. Confusion matrix
cm = confusion_matrix(y_true, y_pred)

plt.figure(figsize=(7, 5))
sns.heatmap(
    cm,
    annot=True,
    fmt="d",
    cmap="Blues",
    xticklabels=["nonCRC", "CRC"],
    yticklabels=["nonCRC", "CRC"]
)
plt.xlabel("Predicted")
plt.ylabel("Actual")
plt.title("Random Forest Confusion Matrix")
plt.tight_layout()
plt.savefig("final_confusion_matrix.png", dpi=300)
plt.close()

# 2. ROC curve
fpr, tpr, thresholds = roc_curve(y_true, y_prob)
roc_auc = auc(fpr, tpr)

plt.figure(figsize=(7, 5))
plt.plot(
    fpr, tpr,
    label=f"Random Forest (AUC = {roc_auc:.3f})"
)
plt.plot([0, 1], [0, 1], linestyle="--", label="Random baseline")
plt.xlabel("False Positive Rate")
plt.ylabel("True Positive Rate")
plt.title("ROC Curve - CRC Classification")
plt.legend()
plt.tight_layout()
plt.savefig("final_roc_curve.png", dpi=300)
plt.close()

# 3. Candidate OTU abundance comparison
X = pd.read_csv("X_train_corrected.csv", index_col=0)
y = pd.read_csv("y_train.csv", index_col=0).squeeze("columns")

significant_otus = [
    "denovo596",
    "denovo216",
    "denovo404",
    "denovo196",
    "denovo1172",
    "denovo664",
    "denovo947"
]

plot_data = X[significant_otus].copy()
plot_data["Group"] = y.loc[plot_data.index].values

long_data = plot_data.melt(
    id_vars="Group",
    var_name="OTU",
    value_name="Relative Abundance"
)

plt.figure(figsize=(13, 7))
sns.boxplot(
    data=long_data,
    x="OTU",
    y="Relative Abundance",
    hue="Group"
)
plt.yscale("symlog", linthresh=1e-7)
plt.title("Candidate OTU Relative Abundance by Disease Group")
plt.xticks(rotation=45)
plt.tight_layout()
plt.savefig("candidate_otu_abundance.png", dpi=300)
plt.close()

print("Saved:")
print("final_confusion_matrix.png")
print("final_roc_curve.png")
print("candidate_otu_abundance.png")
