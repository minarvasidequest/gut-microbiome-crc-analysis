import pandas as pd

from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import (
    accuracy_score,
    classification_report,
    confusion_matrix,
    ConfusionMatrixDisplay
)
import matplotlib.pyplot as plt

# Load datasets
X_train = pd.read_csv("X_train_corrected.csv", index_col=0)
X_test = pd.read_csv("X_test_corrected.csv", index_col=0)
print("Training shape:", X_train.shape)
print("Testing shape:", X_test.shape)
y_train = pd.read_csv("y_train.csv", index_col=0).squeeze("columns")
y_test = pd.read_csv("y_test.csv", index_col=0).squeeze("columns")
# Initialize Random Forest
rf_model = RandomForestClassifier(
    n_estimators=100,
    random_state=42,
    class_weight="balanced",
    n_jobs=-1
)

# Train the model
rf_model.fit(X_train, y_train)

print("Random Forest training completed!")
# Predict disease groups
y_pred = rf_model.predict(X_test)

# Calculate accuracy
accuracy = accuracy_score(y_test, y_pred)

print("\nAccuracy:", accuracy)

# Detailed evaluation
print("\nClassification Report:")
print(classification_report(y_test, y_pred))

# Confusion matrix
cm = confusion_matrix(
    y_test,
    y_pred,
    labels=["CRC", "H", "nonCRC"]
)

disp = ConfusionMatrixDisplay(
    confusion_matrix=cm,
    display_labels=["CRC", "H", "nonCRC"]
)

disp.plot(cmap="Blues")
plt.title("Random Forest - Confusion Matrix")
plt.tight_layout()
plt.savefig("random_forest_confusion_matrix.png", dpi=300)
plt.show()
