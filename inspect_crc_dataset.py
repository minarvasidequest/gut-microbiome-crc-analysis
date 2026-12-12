
import pandas as pd
file_path = "gut microbiome analysis_/crc_baxter_results/crc_baxter.metadata.txt"

df = pd.read_csv(file_path, sep="\t")

print("DATASET SHAPE:")
print(df.shape)

print("\nDISEASE STATE DISTRIBUTION:")
print(df["DiseaseState"].value_counts(dropna=False))

print("\nDETAILED DIAGNOSIS DISTRIBUTION:")
print(df["diagnosis_s"].value_counts(dropna=False))

print("\nSAMPLE SOURCE DISTRIBUTION:")
print(df["env_feature_s"].value_counts(dropna=False))

print("\nSAMPLE MATERIAL DISTRIBUTION:")
print(df["env_material_s"].value_counts(dropna=False))

print("\nDUPLICATE SAMPLE IDENTIFIERS:")
print(df["Sample_Name_s"].duplicated().sum())

print("\nMISSING VALUES IN IMPORTANT COLUMNS:")
columns = [
    "Sample_Name_s",
    "Age_s",
    "BMI_s",
    "Gender_s",
    "DiseaseState",
    "diagnosis_s",
    "env_feature_s",
    "env_material_s",
    "total_reads"
]

print(df[columns].isnull().sum())

print("\nDISEASE STATE VS DIAGNOSIS:")

print(
    pd.crosstab(
        df["DiseaseState"],
        df["diagnosis_s"],
        margins=True
    )
)

print("\nGENDER DISTRIBUTION:")
print(df["Gender_s"].value_counts())

print("\nAGE SUMMARY:")
print(df["Age_s"].describe())

print("\nBMI SUMMARY:")
print(df["BMI_s"].describe())
print("\nBMI DATA TYPE:")
print(df["BMI_s"].dtype)

print("\nNON-NUMERIC BMI VALUES:")
bmi_numeric = pd.to_numeric(df["BMI_s"], errors="coerce")

print(df.loc[bmi_numeric.isna(), "BMI_s"].value_counts())

print("\nDEMOGRAPHICS BY DISEASE STATE:")
print(
    df.groupby("DiseaseState").agg(
        Samples=("Sample_Name_s", "count"),
        Mean_Age=("Age_s", "mean"),
        Mean_BMI=("BMI_s", lambda x: pd.to_numeric(x, errors="coerce").mean())
    )
)
df["BMI_s"] = pd.to_numeric(df["BMI_s"], errors="coerce")