
import pandas as pd
import requests
import xml.etree.ElementTree as ET

# Load the 74 C-group accessions
df = pd.read_csv("c_group_accessions.csv")

accessions = df["BioSample"].dropna().astype(str).unique().tolist()

print("Total BioSamples:", len(accessions))

# Fetch records from NCBI
url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"

response = requests.get(
    url,
    params={
        "db": "biosample",
        "id": ",".join(accessions),
        "retmode": "xml"
    },
    timeout=90
)

response.raise_for_status()

root = ET.fromstring(response.content)

records = []

for sample in root.findall(".//BioSample"):

    accession = sample.attrib.get("accession")

    attributes = {}

    for attr in sample.findall(".//Attributes/Attribute"):
        name = attr.attrib.get("attribute_name", "unknown")
        value = (attr.text or "").strip()
        attributes[name] = value

    records.append({
        "BioSample": accession,
        **attributes
    })

result = pd.DataFrame(records)

# Attach original sample names
result = df.merge(
    result,
    on="BioSample",
    how="left"
)

result.to_csv(
    "c_group_detailed_biosample_metadata.csv",
    index=False
)

print("\nRETRIEVED RECORDS:", len(records))

print("\nAVAILABLE BIOLOGICAL ATTRIBUTES:")
for col in result.columns:
    if col not in df.columns:
        print(col)

print("\nFIRST 10 RECORDS:")
print(result.head(10).to_string(index=False))

print("\nSaved: c_group_detailed_biosample_metadata.csv")
import requests
import xml.etree.ElementTree as ET

accessions = ["SAMN44106943", "SAMN44107038"]

url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"

response = requests.get(
    url,
    params={
        "db": "biosample",
        "id": ",".join(accessions),
        "retmode": "xml"
    },
    timeout=30
)

response.raise_for_status()

root = ET.fromstring(response.text)

for sample in root.findall(".//BioSample"):
    accession = sample.attrib.get("accession")

    print(f"\n{'=' * 45}")
    print("BIOSAMPLE:", accession)

    for attribute in sample.findall(".//Attribute"):
        name = attribute.attrib.get("harmonized_name") or attribute.attrib.get("attribute_name")
        value = attribute.text
        print(f"{name}: {value}")