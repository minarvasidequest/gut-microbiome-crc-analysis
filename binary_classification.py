
import pandas as pd

from sklearn.pipeline import Pipeline
from sklearn.feature_selection import SelectKBest, f_classif
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import (
    accuracy_score,
    classification_report,
    confusion_matrix,
    roc_auc_score
)

# Load datasets
X_train = pd.read_csv("X_train_binary.csv", index_col=0)
X_test = pd.read_csv("X_test_binary.csv", index_col=0)

y_train = pd.read_csv(
    "y_train_binary.csv", index_col=0
).squeeze("columns")

y_test = pd.read_csv(
    "y_test_binary.csv", index_col=0
).squeeze("columns")

# Convert labels to binary values
y_train = y_train.map({"CRC": 1, "nonCRC": 0})
y_test = y_test.map({"CRC": 1, "nonCRC": 0})

# Build pipeline
model = Pipeline([
    ("feature_selection", SelectKBest(score_func=f_classif, k=100)),
    ("scaler", StandardScaler()),
    ("classifier", LogisticRegression(
        C=0.1,
        class_weight="balanced",
        max_iter=2000,
        random_state=42
    ))
])

# Train
model.fit(X_train, y_train)

# Predict
y_pred = model.predict(X_test)
y_prob = model.predict_proba(X_test)[:, 1]

# Evaluate
print("BINARY LOGISTIC REGRESSION RESULTS")

print("\nAccuracy:", accuracy_score(y_test, y_pred))

print("\nConfusion Matrix:")
print(confusion_matrix(y_test, y_pred))

print("\nClassification Report:")
print(classification_report(
    y_test,
    y_pred,
    target_names=["nonCRC", "CRC"]
))

print("ROC-AUC:", roc_auc_score(y_test, y_prob))
