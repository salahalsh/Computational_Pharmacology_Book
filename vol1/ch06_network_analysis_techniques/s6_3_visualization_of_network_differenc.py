# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 6: Network Analysis Techniques
# Section: 6.3 Network Comparison and Differential Analysis > 6.3.1 Edge-Based Differential Analysis > Visualization of Network Differences
# Source file: section_6_3_network_comparison_differential.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import matplotlib.pyplot as plt
import networkx as nx

def visualize_network_differences(G_disease, G_healthy, edge_diff_results, layout_seed=42):
    """
    Visualize network differences with color-coded edges.
    """
    fig, axes = plt.subplots(1, 3, figsize=(20, 6))
    
    # Use same layout for both networks
    # Combine nodes from both
    all_nodes = set(G_disease.nodes()) | set(G_healthy.nodes())
    G_combined = nx.Graph()
    G_combined.add_nodes_from(all_nodes)
    G_combined.add_edges_from(G_disease.edges())
    G_combined.add_edges_from(G_healthy.edges())
    
    pos = nx.spring_layout(G_combined, seed=layout_seed, k=0.5)
    
    # Plot 1: Healthy network
    ax1 = axes[0]
    nx.draw_networkx_edges(G_healthy, pos, ax=ax1, alpha=0.3, width=0.5, edge_color='blue')
    nx.draw_networkx_nodes(G_healthy, pos, ax=ax1, node_size=50, node_color='lightblue', 
                           edgecolors='black', linewidths=0.5)
    ax1.set_title('Healthy Network', fontsize=14, fontweight='bold')
    ax1.axis('off')
    
    # Plot 2: Disease network
    ax2 = axes[1]
    nx.draw_networkx_edges(G_disease, pos, ax=ax2, alpha=0.3, width=0.5, edge_color='red')
    nx.draw_networkx_nodes(G_disease, pos, ax=ax2, node_size=50, node_color='lightcoral',
                           edgecolors='black', linewidths=0.5)
    ax2.set_title('Disease Network', fontsize=14, fontweight='bold')
    ax2.axis('off')
    
    # Plot 3: Differential network (overlay)
    ax3 = axes[2]
    
    # Draw conserved edges (gray)
    conserved_edges = [(u, v) for u, v in edge_diff_results['conserved_edges'] 
                       if G_combined.has_edge(u, v)]
    nx.draw_networkx_edges(G_combined, pos, edgelist=conserved_edges, ax=ax3,
                           alpha=0.2, width=0.5, edge_color='gray')
    
    # Draw gained edges (red)
    gained_edges = [(u, v) for u, v in edge_diff_results['gained_edges']
                    if G_combined.has_edge(u, v)]
    nx.draw_networkx_edges(G_combined, pos, edgelist=gained_edges, ax=ax3,
                           alpha=0.7, width=2, edge_color='red')
    
    # Draw lost edges (blue, dashed)
    lost_edges = [(u, v) for u, v in edge_diff_results['lost_edges']
                  if G_combined.has_edge(u, v)]
    nx.draw_networkx_edges(G_combined, pos, edgelist=lost_edges, ax=ax3,
                           alpha=0.7, width=2, edge_color='blue', style='dashed')
    
    # Draw nodes
    nx.draw_networkx_nodes(G_combined, pos, ax=ax3, node_size=50, node_color='lightgray',
                           edgecolors='black', linewidths=0.5)
    
    # Highlight most rewired nodes
    rewired_nodes, _ = identify_hub_rewiring(G_disease, G_healthy, edge_diff_results)
    top_rewired = [n for n, _ in rewired_nodes[:5]]
    nx.draw_networkx_nodes(G_combined, pos, nodelist=top_rewired, ax=ax3,
                           node_size=200, node_color='yellow', edgecolors='black', linewidths=2)
    
    # Legend
    from matplotlib.lines import Line2D
    legend_elements = [
        Line2D([0], [0], color='red', linewidth=2, label='Gained (disease-specific)'),
        Line2D([0], [0], color='blue', linewidth=2, linestyle='--', label='Lost'),
        Line2D([0], [0], color='gray', linewidth=1, label='Conserved'),
        Line2D([0], [0], marker='o', color='w', markerfacecolor='yellow', markersize=10,
               markeredgecolor='black', markeredgewidth=2, label='Highly rewired nodes')
    ]
    ax3.legend(handles=legend_elements, loc='upper right', fontsize=10)
    ax3.set_title('Differential Network', fontsize=14, fontweight='bold')
    ax3.axis('off')
    
    plt.tight_layout()
    plt.show()

# Visualize
visualize_network_differences(G_disease, G_healthy, edge_comparison)
