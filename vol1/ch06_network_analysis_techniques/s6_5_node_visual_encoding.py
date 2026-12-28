# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 6: Network Analysis Techniques
# Section: 6.5 Network Visualization and Interpretation > 6.5.2 Visual Encoding: Color, Size, and Edge Attributes > Node Visual Encoding
# Source file: section_6_5_network_visualization_interpretation.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import matplotlib.pyplot as plt
import networkx as nx

def encode_node_attributes(G, pos=None, figsize=(14, 6)):
    """
    Demonstrate different visual encoding strategies.
    """
    if pos is None:
        pos = nx.spring_layout(G, k=0.5, iterations=50, seed=42)
    
    fig, axes = plt.subplots(1, 3, figsize=figsize)
    
    # 1. Color by module
    ax = axes[0]
    module_colors = {1: '#FF6B6B', 2: '#4ECDC4', 3: '#95E1D3'}
    node_colors = [module_colors[G.nodes[node]['module_id']] for node in G.nodes()]
    
    nx.draw_networkx_edges(G, pos, ax=ax, alpha=0.2, width=0.5)
    nx.draw_networkx_nodes(G, pos, ax=ax, node_color=node_colors, 
                          node_size=400, alpha=0.9, edgecolors='black', linewidths=0.5)
    nx.draw_networkx_labels(G, pos, ax=ax, font_size=7)
    
    # Legend
    from matplotlib.patches import Patch
    legend_elements = [
        Patch(facecolor='#FF6B6B', label='Cell Cycle'),
        Patch(facecolor='#4ECDC4', label='Apoptosis'),
        Patch(facecolor='#95E1D3', label='DNA Repair')
    ]
    ax.legend(handles=legend_elements, loc='upper left', fontsize=9)
    ax.set_title('Color by Module', fontsize=12, fontweight='bold')
    ax.axis('off')
    
    # 2. Size by degree
    ax = axes[1]
    node_sizes = [G.degree(node) * 80 for node in G.nodes()]
    
    nx.draw_networkx_edges(G, pos, ax=ax, alpha=0.2, width=0.5)
    nx.draw_networkx_nodes(G, pos, ax=ax, node_color='steelblue', 
                          node_size=node_sizes, alpha=0.8, edgecolors='black', linewidths=0.5)
    nx.draw_networkx_labels(G, pos, ax=ax, font_size=7)
    
    ax.set_title('Size by Degree (Hub Detection)', fontsize=12, fontweight='bold')
    ax.axis('off')
    
    # 3. Combined: Color + Size
    ax = axes[2]
    betweenness = nx.betweenness_centrality(G)
    node_sizes = [betweenness[node] * 5000 + 100 for node in G.nodes()]
    
    nx.draw_networkx_edges(G, pos, ax=ax, alpha=0.2, width=0.5)
    nx.draw_networkx_nodes(G, pos, ax=ax, node_color=node_colors, 
                          node_size=node_sizes, alpha=0.9, edgecolors='black', linewidths=1)
    nx.draw_networkx_labels(G, pos, ax=ax, font_size=7)
    
    ax.set_title('Color (Module) + Size (Betweenness)', fontsize=12, fontweight='bold')
    ax.axis('off')
    
    plt.tight_layout()
    plt.show()

print("\n=== Visual Encoding Strategies ===")
encode_node_attributes(G)
