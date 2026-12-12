import pandas as pd

from xgboost import XGBClassifier
from sklearn.preprocessing import LabelEncoder
from sklearn.metrics import accuracy_score, f1_score

# 1. Load corrected datasets
X_train = pd.read_csv("X_train_corrected.csv", index_col=0)
X_test = pd.read_csv("X_test_corrected.csv", index_col=0)

y_train = pd.read_csv("y_train.csv", index_col=0).squeeze("columns")
y_test = pd.read_csv("y_test.csv", index_col=0).squeeze("columns")

# 2. Encode labels
encoder = LabelEncoder()
y_train_encoded = encoder.fit_transform(y_train)
y_test_encoded = encoder.transform(y_test)

# 3. Initialize XGBoost with the same parameters
model = XGBClassifier(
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
model.fit(X_train, y_train_encoded)

# 5. Predict on both datasets
train_pred = model.predict(X_train)
test_pred = model.predict(X_test)

# 6. Calculate metrics
print("TRAINING PERFORMANCE")
print("Accuracy:", accuracy_score(y_train_encoded, train_pred))
print("Macro F1:", f1_score(
    y_train_encoded, train_pred, average="macro"
))

print("\nTESTING PERFORMANCE")
print("Accuracy:", accuracy_score(y_test_encoded, test_pred))
print("Macro F1:", f1_score(
    y_test_encoded, test_pred, average="macro"
))