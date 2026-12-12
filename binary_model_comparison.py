
import pandas as pd

from sklearn.pipeline import Pipeline
from sklearn.feature_selection import SelectKBest, f_classif
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LogisticRegression
from sklearn.ensemble import RandomForestClassifier
from sklearn.model_selection import StratifiedKFold, cross_validate

X_train = pd.read_csv("X_train_binary.csv", index_col=0)

y_train = pd.read_csv(
    "y_train_binary.csv", index_col=0
).squeeze("columns")

y_train = y_train.map({"CRC": 1, "nonCRC": 0})

cv = StratifiedKFold(
    n_splits=5,
    shuffle=True,
    random_state=42
)

models = {
    "Logistic Regression": Pipeline([
        ("selection", SelectKBest(f_classif, k=50)),
        ("scaler", StandardScaler()),
        ("classifier", LogisticRegression(
            C=0.1,
            class_weight="balanced",
            max_iter=2000,
            random_state=42
        ))
    ]),

    "Random Forest": Pipeline([
        ("selection", SelectKBest(f_classif, k=50)),
        ("classifier", RandomForestClassifier(
            n_estimators=200,
            max_depth=4,
            min_samples_leaf=5,
            class_weight="balanced",
            random_state=42,
            n_jobs=-1
        ))
    ])
}

scoring = ["accuracy", "precision", "recall", "f1", "roc_auc"]

for name, model in models.items():

    results = cross_validate(
        model,
        X_train,
        y_train,
        cv=cv,
        scoring=scoring
    )

    print(f"\n{name}")

    for metric in scoring:
        scores = results[f"test_{metric}"]
        print(
            f"{metric}: {scores.mean():.4f} "
            f"+/- {scores.std():.4f}"
        )
