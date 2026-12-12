import pandas as pd
import matplotlib.pyplot as plt

from xgboost import XGBClassifier
from sklearn.preprocessing import LabelEncoder
from sklearn.metrics import (
    accuracy_score,
    classification_report,
    confusion_matrix,
    ConfusionMatrixDisplay
)

# 1. Load corrected datasets
X_train = pd.read_csv("X_train_corrected.csv", index_col=0)
X_test = pd.read_csv("X_test_corrected.csv", index_col=0)

y_train = pd.read_csv("y_train.csv", index_col=0).squeeze("columns")
y_test = pd.read_csv("y_test.csv", index_col=0).squeeze("columns")

print("Training shape:", X_train.shape)
print("Testing shape:", X_test.shape)

# 2. Encode class labels
encoder = LabelEncoder()

y_train_encoded = encoder.fit_transform(y_train)
y_test_encoded = encoder.transform(y_test)

# 3. Initialize XGBoost
xgb_model = XGBClassifier(
    n_estimators=100,
    max_depth=3,
    learning_rate=0.05,
    subsample=0.8,
    colsample_bytree=0.8,
    objective="multi:softprob",
    num_class=3,
    eval_metric="mlogloss",
    random_state=42,
    n_jobs=-1
)

# 4. Train
xgb_model.fit(X_train, y_train_encoded)

print("\nXGBoost training completed!")

# 5. Predict
y_pred_encoded = xgb_model.predict(X_test)
y_pred = encoder.inverse_transform(y_pred_encoded)

# 6. Evaluate
print("\nAccuracy:", accuracy_score(y_test, y_pred))

print("\nClassification Report:")
print(classification_report(
    y_test,
    y_pred,
    labels=["CRC", "H", "nonCRC"],
    zero_division=0
))

# 7. Confusion matrix
labels = ["CRC", "H", "nonCRC"]

cm = confusion_matrix(y_test, y_pred, labels=labels)

disp = ConfusionMatrixDisplay(
    confusion_matrix=cm,
    display_labels=labels
)

disp.plot(cmap="Blues")
plt.title("XGBoost - Confusion Matrix")
plt.tight_layout()
plt.savefig("xgboost_confusion_matrix.png", dpi=300)
plt.show()