
import requests
import xml.etree.ElementTree as ET

BASE_URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"


def fetch_record(database, accession):
    params = {
        "db": database,
        "id": accession,
        "retmode": "xml"
    }

    response = requests.get(BASE_URL, params=params, timeout=30)
    response.raise_for_status()

    return ET.fromstring(response.content)



def get_text(root, tag):
    for element in root.iter():
        if element.tag.split("}")[-1] == tag:

            # Extract direct text
            if element.text and element.text.strip():
                return element.text.strip()

            # Extract nested XML information
            children = []

            for child in element.iter():
                if child is element:
                    continue

                name = child.tag.split("}")[-1]
                value = child.text.strip() if child.text else ""

                if value:
                    children.append(f"{name}: {value}")

            if children:
                return " | ".join(children)

    return "Not available"

def get_library_layout(root):
    for element in root.iter():
        if element.tag.split("}")[-1] == "LIBRARY_LAYOUT":
            layouts = [
                child.tag.split("}")[-1]
                for child in element
            ]

            return ", ".join(layouts) if layouts else "Not available"

    return "Not available"
# ==========================================
# MAIN EXECUTION
# ==========================================

experiment_id = "SRX26355669"
biosample_id = "SAMN44107042"

# Fetch experiment metadata
experiment = fetch_record("sra", experiment_id)

print("\n========== EXPERIMENT METADATA ==========")

fields = [
    "TITLE",
    "DESIGN_DESCRIPTION",
    "LIBRARY_NAME",
    "LIBRARY_STRATEGY",
    "LIBRARY_SOURCE",
    "LIBRARY_SELECTION",
    "LIBRARY_LAYOUT",
    "INSTRUMENT_MODEL"
]

for field in fields:
    if field == "LIBRARY_LAYOUT":
        value = get_library_layout(experiment)
    else:
        value = get_text(experiment, field)

    print(f"{field}: {value}")


# Fetch BioSample metadata
biosample = fetch_record("biosample", biosample_id)

print("\n========== BIOSAMPLE METADATA ==========")

print("Title:", get_text(biosample, "Title"))

print("\nSample attributes:")

for element in biosample.iter():
    if element.tag.split("}")[-1] == "Attribute":
        name = element.attrib.get("attribute_name", "Unknown")
        value = (element.text or "").strip()
        print(f"{name}: {value}")
