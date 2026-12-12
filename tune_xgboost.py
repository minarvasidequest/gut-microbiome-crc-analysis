import pandas as pd
import matplotlib.pyplot as plt

from xgboost import XGBClassifier
from sklearn.model_selection import train_test_split
from sklearn.preprocessing import LabelEncoder
from sklearn.metrics import (
    accuracy_score,
    f1_score,
    classification_report,
    confusion_matrix,
    ConfusionMatrixDisplay
)

# 1. Load corrected training data
X_train = pd.read_csv("X_train_corrected.csv", index_col=0)
y_train = pd.read_csv("y_train.csv", index_col=0).squeeze("columns")

print("Training dataset:", X_train.shape)

# 2. Encode disease labels
encoder = LabelEncoder()
y_encoded = encoder.fit_transform(y_train)

# 3. Create internal training and validation sets
X_subtrain, X_val, y_subtrain, y_val = train_test_split(
    X_train,
    y_encoded,
    test_size=0.20,
    random_state=42,
    stratify=y_encoded
)

print("Subtraining samples:", X_subtrain.shape)
print("Validation samples:", X_val.shape)

# 4. Initialize regularized XGBoost
model = XGBClassifier(
    n_estimators=50,
    max_depth=2,
    learning_rate=0.03,
    min_child_weight=10,
    subsample=0.8,
    colsample_bytree=0.8,
    reg_alpha=1,
    reg_lambda=5,
    objective="multi:softprob",
    num_class=3,
    eval_metric="mlogloss",
    random_state=42,
    n_jobs=-1
)

# 5. Train
model.fit(X_subtrain, y_subtrain)

print("\nRegularized XGBoost training completed!")

# 6. Predict on training and validation sets
train_pred = model.predict(X_subtrain)
val_pred = model.predict(X_val)

# 7. Compare performance
print("\nSUBTRAINING PERFORMANCE")
print("Accuracy:", accuracy_score(y_subtrain, train_pred))
print("Macro F1:", f1_score(y_subtrain, train_pred, average="macro"))

print("\nVALIDATION PERFORMANCE")
print("Accuracy:", accuracy_score(y_val, val_pred))
print("Macro F1:", f1_score(y_val, val_pred, average="macro"))

# 8. Classification report
print("\nValidation Classification Report:")
print(classification_report(
    y_val,
    val_pred,
    labels=[0, 1, 2],
    target_names=encoder.classes_,
    zero_division=0
))

# 9. Confusion matrix
cm = confusion_matrix(y_val, val_pred, labels=[0, 1, 2])

disp = ConfusionMatrixDisplay(
    confusion_matrix=cm,
    display_labels=encoder.classes_
)

disp.plot(cmap="Blues")
plt.title("Regularized XGBoost - Validation")
plt.tight_layout()
plt.savefig("tuned_xgboost_validation.png", dpi=300)
plt.show()