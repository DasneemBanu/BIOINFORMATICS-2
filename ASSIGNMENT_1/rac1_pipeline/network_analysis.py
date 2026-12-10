import networkx as nx
import pandas as pd


def generate_network(dataframe: pd.DataFrame, min_score: float = 0.7) -> nx.Graph:
    #Build and return a NetworkX graph from a STRING interaction DataFrame.
    graph = nx.Graph()
    if dataframe is None or dataframe.empty:
        return graph

    for _, row in dataframe.iterrows():
        u = str(row.get("preferredName_A", row.get("stringId_A", ""))).strip()
        v = str(row.get("preferredName_B", row.get("stringId_B", ""))).strip()
        if not u or not v or u == v:
            continue

        score = float(row.get("score", min_score))
        if score < min_score:
            continue

        if graph.has_edge(u, v):
            if score > graph[u][v].get("weight", 0.0):
                graph[u][v]["weight"] = score
        else:
            graph.add_edge(u, v, weight=score)

    return graph


def get_centralities(network_graph: nx.Graph) -> pd.DataFrame:
    #Compute the five centrality measures in Appendix B for every protein: Degree, Betweenness, Closeness, Eigenvector, and PageRank.
    
    columns = [
        "protein",
        "degree_centrality",
        "betweenness_centrality",
        "closeness_centrality",
        "eigenvector_centrality",
        "pagerank",
    ]
    if network_graph is None or network_graph.number_of_nodes() == 0:
        return pd.DataFrame(columns=columns)

    deg_cent = nx.degree_centrality(network_graph)
    bet_cent = nx.betweenness_centrality(network_graph, normalized=True)
    clo_cent = nx.closeness_centrality(network_graph)

    try:
        eig_cent = nx.eigenvector_centrality(network_graph, max_iter=1000, weight="weight")
    except nx.PowerIterationFailedConvergence:
        eig_cent = {node: 0.0 for node in network_graph.nodes()}

    try:
        pr_cent = nx.pagerank(network_graph, weight="weight")
    except Exception:
        pr_cent = nx.pagerank(network_graph)

    rows = []
    for node in network_graph.nodes():
        rows.append(
            {
                "protein": node,
                "degree_centrality": round(deg_cent.get(node, 0.0), 4),
                "betweenness_centrality": round(bet_cent.get(node, 0.0), 4),
                "closeness_centrality": round(clo_cent.get(node, 0.0), 4),
                "eigenvector_centrality": round(eig_cent.get(node, 0.0), 4),
                "pagerank": round(pr_cent.get(node, 0.0), 4),
            }
        )

    df = pd.DataFrame(rows, columns=columns)
    return df.sort_values(
        by=["degree_centrality", "pagerank", "protein"],
        ascending=[False, False, True],
    ).reset_index(drop=True)