
import networkx as nx
import math
import json
from pathlib import Path

BASE_DIR = Path(__file__).resolve().parent.parent


def identify_hubs(network_data):

    G = nx.Graph()

    for node in network_data["nodes"]:
        G.add_node(node["data"]["id"])

    for edge in network_data["edges"]:

        G.add_edge(
            edge["data"]["source"],
            edge["data"]["target"]
        )

    mcc_scores = {
        node: 0 for node in G.nodes()
    }

    # Find maximal cliques

    for clique in nx.find_cliques(G):

        score = math.factorial(len(clique) - 1)

        for node in clique:
            mcc_scores[node] += score

    # Calculate additional centrality metrics

    betweenness = nx.betweenness_centrality(G)

    ranked_genes = sorted(
        mcc_scores.items(),
        key=lambda item: (-item[1], item[0])
    )

    hub_genes = []

    for rank, (gene, score) in enumerate(
        ranked_genes[:10], start=1
    ):

        hub_genes.append({
            "rank": rank,
            "gene": gene,
            "mcc_score": score,
            "degree": G.degree(gene),
            "betweenness": round(
                betweenness[gene], 4
            )
        })

    return hub_genes


if __name__ == "__main__":

    file_path = BASE_DIR / "data" / "ppi_network.json"

    with open(file_path, "r") as file:

        network_data = json.load(file)

    hubs = identify_hubs(network_data)

    print(json.dumps(hubs, indent=4))

    output_file = BASE_DIR / "data" / "hub_genes.json"

    output_file.write_text(
        json.dumps(hubs, indent=4),
        encoding="utf-8"
    )

    print("Hub gene analysis completed.")
