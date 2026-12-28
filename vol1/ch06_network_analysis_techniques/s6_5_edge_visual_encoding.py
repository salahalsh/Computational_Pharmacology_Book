# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 6: Network Analysis Techniques
# Section: 6.5 Network Visualization and Interpretation > 6.5.2 Visual Encoding: Color, Size, and Edge Attributes > Edge Visual Encoding
# Source file: section_6_5_network_visualization_interpretation.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import numpy as np
import matplotlib.pyplot as plt
import networkx as nx

def encode_edge_attributes(G, pos=None, figsize=(14, 5)):
    """
    Encode edge attributes (weight, type, confidence).
    """
    if pos is None:
        pos = nx.spring_layout(G, k=0.5, iterations=50, seed=42)
    
    # Add edge weights (simulated interaction strength)
    for u, v in G.edges():
        G[u][v]['weight'] = np.random.uniform(0.3, 1.0)
        G[u][v]['type'] = 'intra-module' if G.nodes[u]['module_id'] == G.nodes[v]['module_id'] else 'inter-module'
    
    fig, axes = plt.subplots(1, 2, figsize=figsize)
    
    # 1. Edge width by weight
    ax = axes[0]
    edge_widths = [G[u][v]['weight'] * 3 for u, v in G.edges()]
    
    nx.draw_networkx_edges(G, pos, ax=ax, width=edge_widths, alpha=0.5, edge_color='gray')
    nx.draw_networkx_nodes(G, pos, ax=ax, node_size=300, node_color='steelblue', 
                          alpha=0.9, edgecolors='black', linewidths=0.5)
    nx.draw_networkx_labels(G, pos, ax=ax, font_size=7)
    
    ax.set_title('Edge Width by Interaction Strength', fontsize=12, fontweight='bold')
    ax.axis('off')
    
    # 2. Edge color by type
    ax = axes[1]
    intra_edges = [(u, v) for u, v in G.edges() if G[u][v]['type'] == 'intra-module']
    inter_edges = [(u, v) for u, v in G.edges() if G[u][v]['type'] == 'inter-module']
    
    nx.draw_networkx_edges(G, pos, edgelist=intra_edges, ax=ax, 
                          width=1, alpha=0.4, edge_color='lightgray', style='solid')
    nx.draw_networkx_edges(G, pos, edgelist=inter_edges, ax=ax,
                          width=2, alpha=0.8, edge_color='red', style='dashed')
    nx.draw_networkx_nodes(G, pos, ax=ax, node_size=300, node_color='steelblue',
                          alpha=0.9, edgecolors='black', linewidths=0.5)
    nx.draw_networkx_labels(G, pos, ax=ax, font_size=7)
    
    # Legend
    from matplotlib.lines import Line2D
    legend_elements = [
        Line2D([0], [0], color='lightgray', linewidth=2, label='Intra-module'),
        Line2D([0], [0], color='red', linewidth=2, linestyle='--', label='Inter-module')
    ]
    ax.legend(handles=legend_elements, loc='upper left', fontsize=9)
    ax.set_title('Edge Color by Interaction Type', fontsize=12, fontweight='bold')
    ax.axis('off')
    
    plt.tight_layout()
    plt.show()

print("\n=== Edge Visual Encoding ===")
encode_edge_attributes(G)
