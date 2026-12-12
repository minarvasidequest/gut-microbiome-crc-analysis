import pandas as pd
import requests
import io

df = pd.read_csv("c_group_accessions.csv")
runs = "SRP537980"

url = "https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo"

response = requests.get(
    url,
    params={"acc": runs},
    timeout=60
)

response.raise_for_status()

ncbi = pd.read_csv(io.StringIO(response.text))

# Keep required NCBI fields
# Keep required NCBI fields
ncbi.to_csv("ncbi_sra_full_metadata.csv", index=False)
ncbi = ncbi[["Run", "Sample", "BioSample"]]
# Compare both datasets
result = df.merge(
    ncbi,
    on="Run",
    how="outer",
    suffixes=("_local", "_ncbi"),
    indicator=True,
    validate="one_to_one"
)

result["BioSample_match"] = (
    result["BioSample_local"] == result["BioSample_ncbi"]
)
print("\nNCBI VALIDATION SUMMARY")

print("Local records:", len(df))
print("NCBI records:", len(ncbi))

print("Matched Runs:",
      (result["_merge"] == "both").sum())

print("BioSample matches:",
      result["BioSample_match"].sum())

print("\nMISMATCHED RECORDS")

mismatches = result[
    (result["_merge"] != "both") |
    (~result["BioSample_match"])
]

print(mismatches.to_string(index=False))

# Save validation results
result.to_csv("ncbi_validation_results.csv", index=False)

print("\nValidation results saved successfully.")