import pandas as pd
import matplotlib.pyplot as plt

from sklearn.feature_selection import SelectKBest, f_classif
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LogisticRegression
from sklearn.pipeline import Pipeline
from sklearn.metrics import (
    accuracy_score,
    classification_report,
    confusion_matrix,
    ConfusionMatrixDisplay
)

# 1. Load training and testing data
X_train = pd.read_csv("X_train_corrected.csv", index_col=0)
X_test = pd.read_csv("X_test_corrected.csv", index_col=0)
print("Training shape:", X_train.shape)
print("Testing shape:", X_test.shape)

y_train = pd.read_csv("y_train.csv", index_col=0).squeeze("columns")
y_test = pd.read_csv("y_test.csv", index_col=0).squeeze("columns")

# 2. Create the machine-learning pipeline
model = Pipeline([
    ("feature_selection", SelectKBest(score_func=f_classif, k=100)),
    ("scaling", StandardScaler()),
    ("classifier", LogisticRegression(
        class_weight="balanced",
        max_iter=2000,
        random_state=42
    ))
])

# 3. Train the model
model.fit(X_train, y_train)

print("Logistic Regression training completed!")

# 4. Generate predictions
y_pred = model.predict(X_test)

# 5. Evaluate the model
print("\nAccuracy:", accuracy_score(y_test, y_pred))

print("\nClassification Report:")
print(classification_report(y_test, y_pred))

# 6. Generate confusion matrix
labels = ["CRC", "H", "nonCRC"]

cm = confusion_matrix(y_test, y_pred, labels=labels)

disp = ConfusionMatrixDisplay(
    confusion_matrix=cm,
    display_labels=labels
)

disp.plot(cmap="Blues")
plt.title("Logistic Regression - Confusion Matrix")
plt.tight_layout()
plt.savefig("logistic_regression_confusion_matrix.png", dpi=300)
plt.show()

# 7. Display selected feature count
print("\nSelected features:", model.named_steps["feature_selection"].get_support().sum())