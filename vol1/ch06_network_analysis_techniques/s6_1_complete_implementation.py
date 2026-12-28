# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 6: Network Analysis Techniques
# Section: 6.1 Topological Analysis > 6.1.2 Clustering Coefficient and Network Density > Complete Implementation
# Source file: section_6_1_topological_analysis.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import numpy as np
import matplotlib.pyplot as plt
import networkx as nx

def compute_clustering_metrics(G):
    """
    Compute comprehensive clustering metrics.
    
    Returns:
        dict with local and global clustering statistics
    """
    # Local clustering coefficients
    local_clustering = nx.clustering(G)
    
    # Global clustering (transitivity)
    global_clustering = nx.transitivity(G)
    
    # Average clustering
    avg_clustering = nx.average_clustering(G)
    
    # Network density
    density = nx.density(G)
    
    # Triangle count
    triangles = sum(nx.triangles(G).values()) // 3  # Each triangle counted 3 times
    
    metrics = {
        'global_clustering': global_clustering,
        'average_clustering': avg_clustering,
        'density': density,
        'num_triangles': triangles,
        'local_clustering': local_clustering
    }
    
    # Identify proteins with high vs. low clustering
    high_clustering_nodes = [n for n, c in local_clustering.items() if c > 0.7]
    low_clustering_nodes = [n for n, c in local_clustering.items() if c < 0.2 and G.degree(n) > 5]
    
    metrics['high_clustering_nodes'] = high_clustering_nodes
    metrics['low_clustering_bridges'] = low_clustering_nodes
    
    return metrics

def plot_clustering_analysis(G, network_name="Network"):
    """
    Visualize clustering patterns.
    """
    local_clustering = nx.clustering(G)
    degrees = dict(G.degree())
    
    fig, axes = plt.subplots(1, 2, figsize=(14, 5))
    
    # Clustering coefficient distribution
    ax1 = axes[0]
    clustering_values = list(local_clustering.values())
    ax1.hist(clustering_values, bins=50, color='green', alpha=0.7, edgecolor='black')
    ax1.axvline(np.mean(clustering_values), color='red', linestyle='--', linewidth=2, 
                label=f'Mean = {np.mean(clustering_values):.3f}')
    ax1.set_xlabel('Clustering Coefficient', fontsize=12)
    ax1.set_ylabel('Frequency', fontsize=12)
    ax1.set_title(f'{network_name}: Clustering Distribution', fontsize=14, fontweight='bold')
    ax1.legend()
    ax1.grid(alpha=0.3)
    
    # Degree vs. Clustering (reveals hierarchical structure)
    ax2 = axes[1]
    degree_list = [degrees[n] for n in G.nodes()]
    clustering_list = [local_clustering[n] for n in G.nodes()]
    
    ax2.scatter(degree_list, clustering_list, alpha=0.5, s=50, color='green', edgecolors='black')
    ax2.set_xlabel('Degree (k)', fontsize=12)
    ax2.set_ylabel('Clustering Coefficient C(k)', fontsize=12)
    ax2.set_title(f'{network_name}: Degree vs. Clustering', fontsize=14, fontweight='bold')
    ax2.set_xscale('log')
    ax2.grid(alpha=0.3)
    
    # Hierarchical networks show C(k) ~ k^(-1) (clustering decreases with degree)
    # Add trend line
    if len(degree_list) > 10:
        log_degree = np.log([d for d in degree_list if d > 0])
        log_clustering = np.log([clustering_list[i] for i, d in enumerate(degree_list) if d > 0 and clustering_list[i] > 0])
        
        if len(log_degree) > 2:
            coeffs = np.polyfit(log_degree, log_clustering, 1)
            fit_line = np.exp(coeffs[1]) * np.array([d for d in sorted(set(degree_list)) if d > 0]) ** coeffs[0]
            ax2.plot(sorted(set([d for d in degree_list if d > 0])), fit_line, 'r--', linewidth=2, 
                    label=f'Trend: C(k) ~ k^{{{coeffs[0]:.2f}}}')
            ax2.legend()
    
    plt.tight_layout()
    plt.show()

# Analyze clustering
clustering_stats = compute_clustering_metrics(ppi_network)

print("\n=== Clustering Analysis ===")
print(f"Global clustering (transitivity): {clustering_stats['global_clustering']:.4f}")
print(f"Average local clustering: {clustering_stats['average_clustering']:.4f}")
print(f"Network density: {clustering_stats['density']:.6f}")
print(f"Number of triangles: {clustering_stats['num_triangles']}")
print(f"Nodes with high clustering (C > 0.7): {len(clustering_stats['high_clustering_nodes'])}")
print(f"Bridge proteins (C < 0.2, degree > 5): {len(clustering_stats['low_clustering_bridges'])}")

plot_clustering_analysis(ppi_network, "Human PPI Network")
