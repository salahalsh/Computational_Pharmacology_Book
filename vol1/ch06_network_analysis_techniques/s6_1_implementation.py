# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 6: Network Analysis Techniques
# Section: 6.1 Topological Analysis > 6.1.3 Path Length and Network Diameter > Implementation
# Source file: section_6_1_topological_analysis.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import matplotlib.pyplot as plt
import networkx as nx

def analyze_path_metrics(G):
    """
    Compute path-based topological metrics.
    """
    # Check if network is connected
    if not nx.is_connected(G):
        # Use largest connected component
        largest_cc = max(nx.connected_components(G), key=len)
        G_connected = G.subgraph(largest_cc).copy()
        print(f"Network has {nx.number_connected_components(G)} components. Using largest ({len(largest_cc)} nodes).")
    else:
        G_connected = G
    
    # Average shortest path length
    avg_path_length = nx.average_shortest_path_length(G_connected)
    
    # Diameter
    diameter = nx.diameter(G_connected)
    
    # Radius (minimum eccentricity)
    radius = nx.radius(G_connected)
    
    # All shortest paths (for distribution)
    all_paths = dict(nx.all_pairs_shortest_path_length(G_connected))
    path_lengths = []
    for source in all_paths:
        for target in all_paths[source]:
            if source != target:
                path_lengths.append(all_paths[source][target])
    
    metrics = {
        'average_path_length': avg_path_length,
        'diameter': diameter,
        'radius': radius,
        'path_length_distribution': path_lengths,
        'num_nodes_analyzed': G_connected.number_of_nodes(),
        'num_edges_analyzed': G_connected.number_of_edges()
    }
    
    return metrics

def plot_path_analysis(path_metrics, network_name="Network"):
    """
    Visualize path length distribution.
    """
    path_lengths = path_metrics['path_length_distribution']
    
    plt.figure(figsize=(10, 6))
    plt.hist(path_lengths, bins=range(1, max(path_lengths) + 2), color='purple', alpha=0.7, edgecolor='black')
    plt.axvline(path_metrics['average_path_length'], color='red', linestyle='--', linewidth=2,
                label=f'Average = {path_metrics["average_path_length"]:.2f}')
    plt.axvline(path_metrics['diameter'], color='blue', linestyle=':', linewidth=2,
                label=f'Diameter = {path_metrics["diameter"]}')
    
    plt.xlabel('Shortest Path Length', fontsize=12)
    plt.ylabel('Frequency', fontsize=12)
    plt.title(f'{network_name}: Path Length Distribution', fontsize=14, fontweight='bold')
    plt.legend()
    plt.grid(alpha=0.3)
    plt.tight_layout()
    plt.show()

# Analyze paths
path_stats = analyze_path_metrics(ppi_network)

print("\n=== Path Length Analysis ===")
print(f"Average shortest path length: {path_stats['average_path_length']:.2f}")
print(f"Network diameter: {path_stats['diameter']}")
print(f"Network radius: {path_stats['radius']}")
print(f"Number of nodes in connected component: {path_stats['num_nodes_analyzed']}")

plot_path_analysis(path_stats, "Human PPI Network")

# Small-world test
# For comparison, random graph with same N and E
n = ppi_network.number_of_nodes()
m = ppi_network.number_of_edges()
random_graph = nx.gnm_random_graph(n, m, seed=42)

if nx.is_connected(random_graph):
    random_L = nx.average_shortest_path_length(random_graph)
    random_C = nx.average_clustering(random_graph)
    
    real_L = path_stats['average_path_length']
    real_C = clustering_stats['average_clustering']
    
    print(f"\n=== Small-World Test ===")
    print(f"Real network: L = {real_L:.2f}, C = {real_C:.4f}")
    print(f"Random network: L = {random_L:.2f}, C = {random_C:.4f}")
    print(f"Small-world criteria: L_real ≈ L_random AND C_real >> C_random")
    print(f"Is small-world? {abs(real_L - random_L) < 0.5 * random_L and real_C > 5 * random_C}")
