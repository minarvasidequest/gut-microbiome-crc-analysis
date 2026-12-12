
import pandas as pd

# Load the corrected train/test datasets
X_train = pd.read_csv("X_train_corrected.csv", index_col=0)
X_test = pd.read_csv("X_test_corrected.csv", index_col=0)

y_train = pd.read_csv("y_train.csv", index_col=0).squeeze("columns")
y_test = pd.read_csv("y_test.csv", index_col=0).squeeze("columns")

# Align sample identifiers
X_train.index = X_train.index.astype(str)
X_test.index = X_test.index.astype(str)

y_train.index = y_train.index.astype(str)
y_test.index = y_test.index.astype(str)

y_train = y_train.loc[X_train.index]
y_test = y_test.loc[X_test.index]

# Keep only CRC and nonCRC
train_mask = y_train.isin(["CRC", "nonCRC"])
test_mask = y_test.isin(["CRC", "nonCRC"])

X_train_binary = X_train.loc[train_mask]
X_test_binary = X_test.loc[test_mask]

y_train_binary = y_train.loc[train_mask]
y_test_binary = y_test.loc[test_mask]

# Save datasets
X_train_binary.to_csv("X_train_binary.csv")
X_test_binary.to_csv("X_test_binary.csv")

y_train_binary.to_csv("y_train_binary.csv", header=["DiseaseState"])
y_test_binary.to_csv("y_test_binary.csv", header=["DiseaseState"])

print("BINARY DATASET SUMMARY")
print("\nTraining:")
print(y_train_binary.value_counts())

print("\nTesting:")
print(y_test_binary.value_counts())

print("\nShapes:")
print("X_train:", X_train_binary.shape)
print("X_test:", X_test_binary.shape)
