
import numpy as np
import pandas as pd

from sklearn.base import BaseEstimator, TransformerMixin
from sklearn.pipeline import Pipeline
from sklearn.feature_selection import SelectKBest, f_classif
from sklearn.ensemble import RandomForestClassifier

from sklearn.metrics import (
    accuracy_score,
    classification_report,
    confusion_matrix,
    roc_auc_score
)


class MicrobiomePreprocessor(BaseEstimator, TransformerMixin):

    def __init__(self, prevalence_threshold=0.05):
        self.prevalence_threshold = prevalence_threshold

    def fit(self, X, y=None):
        X = np.asarray(X, dtype=float)

        prevalence = np.mean(X > 0, axis=0)

        self.support_mask_ = (
            prevalence >= self.prevalence_threshold
        )

        if not np.any(self.support_mask_):
            raise ValueError("No OTUs passed prevalence filtering.")

        return self

    def transform(self, X):
        X = np.asarray(X, dtype=float)

        X = X[:, self.support_mask_]

        totals = X.sum(axis=1, keepdims=True)

        if np.any(totals == 0):
            raise ValueError("Zero-abundance sample after filtering.")

        return X / totals


# Load raw counts
raw_counts = pd.read_csv(
    "binary_raw_counts.csv",
    index_col=0
)

X_all = raw_counts.T
X_all.index = X_all.index.astype(str)

# Load sample IDs
X_train_ref = pd.read_csv(
    "X_train_binary.csv", index_col=0
)

X_test_ref = pd.read_csv(
    "X_test_binary.csv", index_col=0
)

X_train_ref.index = X_train_ref.index.astype(str)
X_test_ref.index = X_test_ref.index.astype(str)

# Align raw counts
X_train = X_all.loc[X_train_ref.index]
X_test = X_all.loc[X_test_ref.index]

# Load labels
y_train = pd.read_csv(
    "y_train_binary.csv", index_col=0
).squeeze("columns")

y_test = pd.read_csv(
    "y_test_binary.csv", index_col=0
).squeeze("columns")

y_train.index = y_train.index.astype(str)
y_test.index = y_test.index.astype(str)

y_train = y_train.loc[X_train.index].map(
    {"CRC": 1, "nonCRC": 0}
)

y_test = y_test.loc[X_test.index].map(
    {"CRC": 1, "nonCRC": 0}
)

# Final model
model = Pipeline([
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

# Train on all training samples
model.fit(X_train, y_train)

# Extract selected OTU names
preprocessor = model.named_steps["preprocessing"]

retained_otus = raw_counts.index[
    preprocessor.support_mask_
]

selector = model.named_steps["selection"]

selected_otus = retained_otus[
    selector.get_support()
]

# Extract Random Forest feature importance
classifier = model.named_steps["classifier"]

importance_df = pd.DataFrame({
    "OTU": selected_otus,
    "Importance": classifier.feature_importances_
})

importance_df = importance_df.sort_values(
    "Importance",
    ascending=False
)

importance_df.to_csv(
    "random_forest_feature_importance.csv",
    index=False
)

print("\nTOP 20 IMPORTANT MICROBIAL FEATURES")
print(importance_df.head(20).to_string(index=False))


# Test predictions
predictions = model.predict(X_test)
probabilities = model.predict_proba(X_test)[:, 1]

# Evaluation
print("\nFINAL RANDOM FOREST TEST RESULTS")

print("\nAccuracy:")
print(accuracy_score(y_test, predictions))

print("\nConfusion Matrix:")
print(confusion_matrix(y_test, predictions))

print("\nClassification Report:")
print(classification_report(
    y_test,
    predictions,
    target_names=["nonCRC", "CRC"]
))

print("\nROC-AUC:")
print(roc_auc_score(y_test, probabilities))

# Save predictions
output = pd.DataFrame({
    "Actual": y_test,
    "Predicted": predictions,
    "CRC_Probability": probabilities
})

output.to_csv("final_test_predictions.csv")

print("\nSaved final_test_predictions.csv")
