# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 6: Network Analysis Techniques
# Section: 6.5 Network Visualization and Interpretation > 6.5.4 Publication-Quality Network Figures > Complete Publication Figure
# Source file: section_6_5_network_visualization_interpretation.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import matplotlib.pyplot as plt
import networkx as nx

def create_publication_figure(G, figsize=(12, 10), dpi=300):
    """
    Create publication-quality network figure with all best practices.
    """
    # Layout
    pos = nx.spring_layout(G, k=0.5, iterations=50, seed=42)
    
    # Create figure
    fig = plt.figure(figsize=figsize, dpi=dpi)
    ax = fig.add_subplot(111)
    
    # Colorblind-safe palette
    module_colors = {1: '#E69F00', 2: '#56B4E9', 3: '#009E73'}
    node_colors = [module_colors[G.nodes[node]['module_id']] for node in G.nodes()]
    
    # Compute centrality for node sizing
    betweenness = nx.betweenness_centrality(G)
    node_sizes = [betweenness[node] * 5000 + 200 for node in G.nodes()]
    
    # Edge attributes
    edge_widths = []
    edge_colors = []
    edge_styles = []
    
    for u, v in G.edges():
        if G.nodes[u]['module_id'] == G.nodes[v]['module_id']:
            # Intra-module
            edge_widths.append(1.0)
            edge_colors.append('#CCCCCC')
            edge_styles.append('solid')
        else:
            # Inter-module
            edge_widths.append(2.0)
            edge_colors.append('#666666')
            edge_styles.append('dashed')
    
    # Draw edges
    for idx, (u, v) in enumerate(G.edges()):
        nx.draw_networkx_edges(G, pos, edgelist=[(u, v)], ax=ax,
                              width=edge_widths[idx], alpha=0.5,
                              edge_color=edge_colors[idx], style=edge_styles[idx])
    
    # Draw nodes
    nx.draw_networkx_nodes(G, pos, ax=ax, node_color=node_colors,
                          node_size=node_sizes, alpha=0.9,
                          edgecolors='black', linewidths=1.5)
    
    # Labels (only for high-betweenness nodes to avoid clutter)
    high_betweenness_nodes = {node: node for node in G.nodes() if betweenness[node] > 0.05}
    nx.draw_networkx_labels(G, pos, labels=high_betweenness_nodes, ax=ax,
                           font_size=9, font_weight='bold')
    
    # Legend
    from matplotlib.patches import Patch
    from matplotlib.lines import Line2D
    
    legend_elements = [
        Patch(facecolor='#E69F00', edgecolor='black', label='Cell Cycle'),
        Patch(facecolor='#56B4E9', edgecolor='black', label='Apoptosis'),
        Patch(facecolor='#009E73', edgecolor='black', label='DNA Repair'),
        Line2D([0], [0], color='#CCCCCC', linewidth=2, label='Intra-module'),
        Line2D([0], [0], color='#666666', linewidth=2, linestyle='--', label='Inter-module')
    ]
    ax.legend(handles=legend_elements, loc='upper right', fontsize=10,
             frameon=True, fancybox=True, shadow=True)
    
    # Title
    ax.set_title('Protein-Protein Interaction Network\n(Node size: Betweenness centrality)',
                fontsize=14, fontweight='bold', pad=20)
    
    ax.axis('off')
    ax.set_aspect('equal')
    
    plt.tight_layout()
    plt.show()
    
    return fig

print("\n=== Publication-Quality Figure ===")
fig = create_publication_figure(G, dpi=150)  # Use dpi=300 for actual publication
