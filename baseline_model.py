import pandas as pd

from sklearn.dummy import DummyClassifier
from sklearn.metrics import accuracy_score, classification_report

# Load training and testing labels
y_train = pd.read_csv("y_train.csv", index_col=0).squeeze("columns")
y_test = pd.read_csv("y_test.csv", index_col=0).squeeze("columns")

# Create a simple majority-class baseline
baseline = DummyClassifier(strategy="most_frequent")

# Train and predict
baseline.fit(y_train.to_frame(), y_train)
y_pred = baseline.predict(y_test.to_frame())

# Evaluate
print("Baseline Accuracy:", accuracy_score(y_test, y_pred))
print("\nClassification Report:")
print(classification_report(y_test, y_pred, zero_division=0))