# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 6: Network Analysis Techniques
# Section: 6.2 Module Detection and Functional Enrichment > 6.2.1 Community Detection Algorithms > Visualization of Communities
# Source file: section_6_2_module_detection_enrichment.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import numpy as np
import matplotlib.pyplot as plt
import networkx as nx

def visualize_communities(G, communities_result, layout='spring', figsize=(14, 10)):
    """
    Visualize network with communities colored.
    """
    import matplotlib.cm as cm
    
    node_to_comm = communities_result['node_to_community']
    num_communities = communities_result['num_communities']
    
    # Generate colors
    colors = cm.tab20(np.linspace(0, 1, num_communities))
    node_colors = [colors[node_to_comm[n]] for n in G.nodes()]
    
    # Layout
    if layout == 'spring':
        pos = nx.spring_layout(G, seed=42, k=0.5)
    elif layout == 'kamada_kawai':
        pos = nx.kamada_kawai_layout(G)
    else:
        pos = nx.circular_layout(G)
    
    # Plot
    plt.figure(figsize=figsize)
    
    # Draw edges
    nx.draw_networkx_edges(G, pos, alpha=0.2, width=0.5)
    
    # Draw nodes
    nx.draw_networkx_nodes(G, pos, node_color=node_colors, node_size=100,
                           alpha=0.8, edgecolors='black', linewidths=0.5)
    
    # Draw labels for hub proteins only (degree > 90th percentile)
    degrees = dict(G.degree())
    threshold = np.percentile(list(degrees.values()), 90)
    labels = {n: n for n in G.nodes() if degrees[n] >= threshold}
    nx.draw_networkx_labels(G, pos, labels, font_size=8)
    
    plt.title(f'Network Communities (Modularity: {communities_result["modularity"]:.3f})',
              fontsize=16, fontweight='bold')
    plt.axis('off')
    plt.tight_layout()
    plt.show()

# Visualize
visualize_communities(ppi_network, louvain_result, layout='spring')
