import pandas as pd
from sklearn.model_selection import train_test_split

# 1. Load the prepared dataset
df = pd.read_csv("ml_dataset.csv", index_col=0)

# 2. Separate features and target
X = df.drop(columns=["DiseaseState"])
y = df["DiseaseState"]

# 3. Split into training and testing sets
X_train, X_test, y_train, y_test = train_test_split(
    X,
    y,
    test_size=0.20,
    random_state=42,
    stratify=y
)

# 4. Save the split datasets
X_train.to_csv("X_train.csv")
X_test.to_csv("X_test.csv")
y_train.to_csv("y_train.csv")
y_test.to_csv("y_test.csv")

# 5. Display results
print("Training features:", X_train.shape)
print("Testing features:", X_test.shape)

print("\nTraining class distribution:")
print(y_train.value_counts())

print("\nTesting class distribution:")
print(y_test.value_counts())

print("\nTraining percentage:", len(X_train) / len(df) * 100)
print("Testing percentage:", len(X_test) / len(df) * 100)