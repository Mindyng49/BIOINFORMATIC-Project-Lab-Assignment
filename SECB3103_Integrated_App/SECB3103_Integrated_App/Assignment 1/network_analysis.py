
from pathlib import Path
import pandas as pd
import networkx as nx


# Locate the Assignment 1 data folder
BASE_DIR = Path(__file__).resolve().parent
DATA_DIR = BASE_DIR / "data"


def build_network():

    # Read the two CSV files
    selected = pd.read_csv(DATA_DIR / "selected_proteins.csv")
    interactions = pd.read_csv(DATA_DIR / "ppi_network.csv")

    # Standardise protein names
    selected["gene"] = selected["gene"].str.strip().str.upper()
    interactions["preferredName_A"] = (
        interactions["preferredName_A"].str.strip().str.upper()
    )
    interactions["preferredName_B"] = (
        interactions["preferredName_B"].str.strip().str.upper()
    )

    # Create an undirected graph
    graph = nx.Graph()

    # Add all 21 selected proteins as nodes
    proteins = selected["gene"].unique()
    graph.add_nodes_from(proteins)

    # Add interactions as weighted edges
    for _, row in interactions.iterrows():

        protein_a = row["preferredName_A"]
        protein_b = row["preferredName_B"]
        score = row["score"]

        # Only include interactions between selected proteins
        if protein_a in graph and protein_b in graph:
            graph.add_edge(
                protein_a,
                protein_b,
                weight=float(score)
            )

    return graph


def calculate_centrality(graph):
    """
    Calculate five centrality measurements
    for every protein in the network.
    """

    degree = nx.degree_centrality(graph)

    betweenness = nx.betweenness_centrality(graph)

    closeness = nx.closeness_centrality(graph)

    eigenvector = nx.eigenvector_centrality(
        graph,
        weight="weight",
        max_iter=1000
    )

    pagerank = nx.pagerank(
        graph,
        weight="weight"
    )

    # Combine all measurements into one DataFrame
    results = pd.DataFrame({
        "gene": list(graph.nodes()),
        "degree_centrality": [
            degree[node] for node in graph.nodes()
        ],
        "betweenness_centrality": [
            betweenness[node] for node in graph.nodes()
        ],
        "closeness_centrality": [
            closeness[node] for node in graph.nodes()
        ],
        "eigenvector_centrality": [
            eigenvector[node] for node in graph.nodes()
        ],
        "pagerank": [
            pagerank[node] for node in graph.nodes()
        ]
    })

    return results


def save_centrality(results):
    """
    Save centrality measurements to a CSV file.
    """

    output_file = DATA_DIR / "centrality_results.csv"

    results.to_csv(output_file, index=False)

    print("\nCentrality results saved to:", output_file)


if __name__ == "__main__":
    graph = build_network()

    print("Protein Interaction Network")
    print("Number of nodes:", graph.number_of_nodes())
    print("Number of edges:", graph.number_of_edges())
    print("Isolated proteins:", list(nx.isolates(graph)))

    results = calculate_centrality(graph)

    print("\nCentrality Results:")
    print(results.round(4).to_string(index=False))

    save_centrality(results)
