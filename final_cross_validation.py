
import numpy as np
import pandas as pd

from sklearn.base import BaseEstimator, TransformerMixin
from sklearn.pipeline import Pipeline
from sklearn.feature_selection import SelectKBest, f_classif
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LogisticRegression
from sklearn.ensemble import RandomForestClassifier
from sklearn.model_selection import StratifiedKFold, cross_validate


# 1. Custom prevalence filtering and normalization
class MicrobiomePreprocessor(BaseEstimator, TransformerMixin):

    def __init__(self, prevalence_threshold=0.05):
        self.prevalence_threshold = prevalence_threshold

    def fit(self, X, y=None):
        X = np.asarray(X, dtype=np.float64)

        prevalence = np.mean(X > 0, axis=0)

        self.support_mask_ = (
            prevalence >= self.prevalence_threshold
        )

        if not np.any(self.support_mask_):
            raise ValueError("No OTUs passed prevalence filtering.")

        return self

    def transform(self, X):
        X = np.asarray(X, dtype=np.float64)

        X = X[:, self.support_mask_]

        totals = X.sum(axis=1, keepdims=True)

        if np.any(totals == 0):
            raise ValueError("A sample has zero retained abundance.")

        return X / totals


# 2. Load raw counts
raw_counts = pd.read_csv(
    "binary_raw_counts.csv",
    index_col=0
)

# Samples as rows, OTUs as columns
X_all = raw_counts.T

# Load original training and test sample IDs
X_train_reference = pd.read_csv(
    "X_train_binary.csv", index_col=0
)

X_test_reference = pd.read_csv(
    "X_test_binary.csv", index_col=0
)

X_train_reference.index = X_train_reference.index.astype(str)
X_test_reference.index = X_test_reference.index.astype(str)
X_all.index = X_all.index.astype(str)

# Load labels
y_train = pd.read_csv(
    "y_train_binary.csv",
    index_col=0
).squeeze("columns")

y_train.index = y_train.index.astype(str)
y_train = y_train.loc[X_train_reference.index]

y_train = y_train.map({"CRC": 1, "nonCRC": 0})

# Use only the training samples for cross-validation
X_train = X_all.loc[X_train_reference.index]

print("Training data shape:", X_train.shape)
print("Training labels:", y_train.value_counts().to_dict())


# 3. Cross-validation
cv = StratifiedKFold(
    n_splits=5,
    shuffle=True,
    random_state=42
)

scoring = [
    "accuracy",
    "precision",
    "recall",
    "f1",
    "roc_auc"
]


# 4. Define models
models = {
    "Logistic Regression": Pipeline([
        ("preprocessing", MicrobiomePreprocessor(0.05)),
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
        ("preprocessing", MicrobiomePreprocessor(0.05)),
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


# 5. Evaluate
all_results = []

for name, model in models.items():

    results = cross_validate(
        model,
        X_train,
        y_train,
        cv=cv,
        scoring=scoring,
        n_jobs=1
    )

    print(f"\n{name}")

    row = {"Model": name}

    for metric in scoring:
        scores = results[f"test_{metric}"]

        mean_score = scores.mean()
        std_score = scores.std()

        print(
            f"{metric}: "
            f"{mean_score:.4f} +/- {std_score:.4f}"
        )

        row[metric] = mean_score
        row[f"{metric}_std"] = std_score

    all_results.append(row)


# 6. Save results
results_df = pd.DataFrame(all_results)

results_df.to_csv(
    "final_leakage_controlled_cv_results.csv",
    index=False
)

print("\nSaved final_leakage_controlled_cv_results.csv")
