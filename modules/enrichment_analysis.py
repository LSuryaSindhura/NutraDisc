
import requests
import json
from pathlib import Path

BASE_DIR = Path(__file__).resolve().parent.parent

STRING_API = "https://version-12-0.string-db.org/api"


def get_enrichment(network_data):

    genes = [
        node["data"]["id"]
        for node in network_data["nodes"]
    ]

    if not genes:
        raise ValueError("No genes available")

    url = f"{STRING_API}/json/enrichment"

    parameters = {
        "identifiers": "\r".join(genes),
        "species": 9606,
        "caller_identity": "NutraDisc"
    }

    response = requests.post(
        url,
        data=parameters,
        timeout=60
    )

    response.raise_for_status()

    enrichment_data = response.json()

    go_results = []
    kegg_results = []

    for item in enrichment_data:

        fdr = float(item["fdr"])

        if fdr >= 0.05:
            continue

        result = {
            "term": item["term"],
            "description": item["description"],
            "gene_count": item["number_of_genes"],
            "fdr": fdr,
            "genes": item.get("preferredNames", [])
        }

        if item["category"] == "Process":

            go_results.append(result)

        elif item["category"] == "KEGG":

            kegg_results.append(result)

    go_results.sort(key=lambda x: x["fdr"])

    kegg_results.sort(key=lambda x: x["fdr"])

    return {
        "status": "success",
        "input_gene_count": len(genes),
        "go_total": len(go_results),
        "kegg_total": len(kegg_results),
        "go": go_results[:10],
        "kegg": kegg_results[:10]
    }


if __name__ == "__main__":

    network_file = BASE_DIR / "data" / "ppi_network.json"

    with open(network_file, "r") as file:

        network_data = json.load(file)

    result = get_enrichment(network_data)

    print(json.dumps(result, indent=4))

    output_file = (
        BASE_DIR / "data" / "enrichment_results.json"
    )

    output_file.write_text(
        json.dumps(result, indent=4),
        encoding="utf-8"
    )

    print("Enrichment analysis completed.")
