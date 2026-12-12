
import pandas as pd

from sklearn.pipeline import Pipeline
from sklearn.feature_selection import SelectKBest, f_classif
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import (
    accuracy_score,
    precision_score,
    recall_score,
    f1_score,
    roc_auc_score
)

X_train = pd.read_csv("X_train_binary.csv", index_col=0)
X_test = pd.read_csv("X_test_binary.csv", index_col=0)

y_train = pd.read_csv(
    "y_train_binary.csv", index_col=0
).squeeze("columns")

y_test = pd.read_csv(
    "y_test_binary.csv", index_col=0
).squeeze("columns")

y_train = y_train.map({"CRC": 1, "nonCRC": 0})
y_test = y_test.map({"CRC": 1, "nonCRC": 0})

results = []

for k in [25, 50, 100, 200]:

    model = Pipeline([
        ("selection", SelectKBest(f_classif, k=k)),
        ("scaler", StandardScaler()),
        ("classifier", LogisticRegression(
            C=0.1,
            class_weight="balanced",
            max_iter=2000,
            random_state=42
        ))
    ])

    model.fit(X_train, y_train)

    predictions = model.predict(X_test)
    probabilities = model.predict_proba(X_test)[:, 1]

    results.append({
        "Features": k,
        "Accuracy": accuracy_score(y_test, predictions),
        "CRC_Precision": precision_score(y_test, predictions),
        "CRC_Recall": recall_score(y_test, predictions),
        "CRC_F1": f1_score(y_test, predictions),
        "ROC_AUC": roc_auc_score(y_test, probabilities)
    })

results_df = pd.DataFrame(results)

print("\nFEATURE SELECTION COMPARISON\n")
print(results_df.to_string(index=False))

results_df.to_csv("binary_feature_experiments.csv", index=False)
