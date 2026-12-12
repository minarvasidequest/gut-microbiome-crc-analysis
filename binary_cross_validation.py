
import pandas as pd

from sklearn.pipeline import Pipeline
from sklearn.feature_selection import SelectKBest, f_classif
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedKFold, cross_validate

X_train = pd.read_csv("X_train_binary.csv", index_col=0)

y_train = pd.read_csv(
    "y_train_binary.csv", index_col=0
).squeeze("columns")

y_train = y_train.map({"CRC": 1, "nonCRC": 0})

model = Pipeline([
    ("selection", SelectKBest(f_classif, k=50)),
    ("scaler", StandardScaler()),
    ("classifier", LogisticRegression(
        C=0.1,
        class_weight="balanced",
        max_iter=2000,
        random_state=42
    ))
])

cv = StratifiedKFold(
    n_splits=5,
    shuffle=True,
    random_state=42
)

scoring = {
    "accuracy": "accuracy",
    "precision": "precision",
    "recall": "recall",
    "f1": "f1",
    "roc_auc": "roc_auc"
}

results = cross_validate(
    model,
    X_train,
    y_train,
    cv=cv,
    scoring=scoring
)

print("5-FOLD CROSS-VALIDATION RESULTS")

for metric in scoring:
    scores = results[f"test_{metric}"]

    print(
        f"{metric}: "
        f"{scores.mean():.4f} "
        f"+/- {scores.std():.4f}"
    )
