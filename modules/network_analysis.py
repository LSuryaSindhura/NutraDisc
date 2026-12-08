
import requests
import networkx as nx
import json
from pathlib import Path

BASE_DIR = Path(__file__).resolve().parent.parent

STRING_API = "https://version-12-0.string-db.org/api"

GENES = [
    "ADAMTS5",
    "MMP7",
    "MMP13",
    "MMP19",
    "TNF",
    "IL6",
    "IL1B",
    "IKBKB",
    "NLRP3",
    "LY96",
    "HIF1A",
    "SIRT1",
    "SOX9",
    "STAT3",
    "COL2A1",
    "ACAN"
]


def get_network():

    url = f"{STRING_API}/json/network"

    parameters = {
        "identifiers": "\r".join(GENES),
        "species": 9606,
        "required_score": 700,
        "network_type": "functional",
        "add_nodes": 5,
        "caller_identity": "NutraDisc"
    }

    response = requests.post(
        url,
        data=parameters,
        timeout=60
    )

    response.raise_for_status()

    interactions = response.json()

    if not interactions:
        raise ValueError("No protein interactions found")

    G = nx.Graph()

    for interaction in interactions:

        protein1 = interaction["preferredName_A"]

        protein2 = interaction["preferredName_B"]

        score = float(interaction["score"])

        G.add_edge(
            protein1,
            protein2,
            weight=score
        )

    nodes = []

    for protein in G.nodes():

        nodes.append({
            "data": {
                "id": protein,
                "label": protein,
                "degree": G.degree(protein)
            }
        })

    edges = []

    for index, (source, target, attributes) in enumerate(
        G.edges(data=True)
    ):

        edges.append({
            "data": {
                "id": f"edge_{index}",
                "source": source,
                "target": target,
                "score": attributes["weight"]
            }
        })

    total_nodes = G.number_of_nodes()

    total_edges = G.number_of_edges()

    average_degree = (
        2 * total_edges / total_nodes
        if total_nodes else 0
    )

    result = {
        "status": "success",
        "nodes": nodes,
        "edges": edges,
        "statistics": {
            "total_nodes": total_nodes,
            "total_edges": total_edges,
            "average_degree": round(average_degree, 2),
            "clustering_coefficient": round(
                nx.average_clustering(G), 3
            )
        }
    }

    return result


if __name__ == "__main__":

    result = get_network()

    print(json.dumps(
        result["statistics"],
        indent=4
    ))

    output_file = BASE_DIR / "data" / "ppi_network.json"

    output_file.write_text(
        json.dumps(result, indent=4),
        encoding="utf-8"
    )

    print("PPI network saved successfully.")
