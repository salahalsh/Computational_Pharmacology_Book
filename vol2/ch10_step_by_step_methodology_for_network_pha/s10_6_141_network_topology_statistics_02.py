# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: 10.6 Data Analysis and Interpretation > 10.6.1 Step 14: Statistical Analysis of Network Results > 14.1 Network Topology Statistics
# Source file: chapter_10_section_6_data_interpretation.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import numpy as np
import networkx as nx

def analyze_small_world_properties(G):
    """
    Calculate small-world coefficients
    
    Parameters:
    -----------
    G : networkx.Graph
        Network to analyze
        
    Returns:
    --------
    dict : Small-world metrics
    """
    # Calculate actual network properties
    C_actual = nx.average_clustering(G)
    
    # For connected graphs
    if nx.is_connected(G):
        L_actual = nx.average_shortest_path_length(G)
    else:
        # Use largest connected component
        largest_cc = max(nx.connected_components(G), key=len)
        G_cc = G.subgraph(largest_cc).copy()
        L_actual = nx.average_shortest_path_length(G_cc)
    
    # Generate random graph with same n and m
    n = G.number_of_nodes()
    m = G.number_of_edges()
    p = (2 * m) / (n * (n - 1))  # Edge probability
    
    # Average over 100 random graphs
    C_random_list = []
    L_random_list = []
    
    for _ in range(100):
        G_random = nx.erdos_renyi_graph(n, p)
        C_random_list.append(nx.average_clustering(G_random))
        
        if nx.is_connected(G_random):
            L_random_list.append(nx.average_shortest_path_length(G_random))
    
    C_random = np.mean(C_random_list)
    L_random = np.mean(L_random_list)
    
    # Small-world coefficient
    # σ = (C/C_random) / (L/L_random)
    # σ > 1 indicates small-world network
    
    sigma = (C_actual / C_random) / (L_actual / L_random)
    
    results = {
        'clustering_coefficient': C_actual,
        'avg_path_length': L_actual,
        'random_clustering': C_random,
        'random_path_length': L_random,
        'small_world_sigma': sigma,
        'is_small_world': sigma > 1
    }
    
    print(f"✅ Small-World Analysis:")
    print(f"   - Clustering coefficient: {C_actual:.3f} (random: {C_random:.3f})")
    print(f"   - Average path length: {L_actual:.2f} (random: {L_random:.2f})")
    print(f"   - Small-world coefficient (σ): {sigma:.2f}")
    print(f"   - Small-world network: {'Yes (σ>1)' if sigma > 1 else 'No'}")
    
    return results

# Example:
# sw_results = analyze_small_world_properties(G)
