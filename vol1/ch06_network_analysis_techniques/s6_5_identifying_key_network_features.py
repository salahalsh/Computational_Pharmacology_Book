# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 6: Network Analysis Techniques
# Section: 6.5 Network Visualization and Interpretation > 6.5.6 Interpretation Strategies > Identifying Key Network Features
# Source file: section_6_5_network_visualization_interpretation.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import numpy as np
import matplotlib.pyplot as plt
import networkx as nx

def annotate_network_features(G, pos=None, figsize=(12, 10)):
    """
    Highlight key network features with annotations.
    """
    if pos is None:
        pos = nx.spring_layout(G, k=0.5, iterations=50, seed=42)
    
    # Compute metrics
    degree_cent = nx.degree_centrality(G)
    betweenness_cent = nx.betweenness_centrality(G)
    
    # Identify features
    hub_nodes = [node for node, deg in degree_cent.items() if deg > 0.3]
    bottleneck_nodes = [node for node, bet in betweenness_cent.items() if bet > 0.1]
    
    # Detect modules
    communities = nx.community.louvain_communities(G, seed=42)
    
    # Create figure
    fig, ax = plt.subplots(figsize=figsize)
    
    # Draw base network
    module_colors = {1: '#E69F00', 2: '#56B4E9', 3: '#009E73'}
    node_colors = [module_colors[G.nodes[node]['module_id']] for node in G.nodes()]
    
    nx.draw_networkx_edges(G, pos, ax=ax, alpha=0.2, width=0.5)
    nx.draw_networkx_nodes(G, pos, ax=ax, node_color=node_colors,
                          node_size=400, alpha=0.7, edgecolors='black', linewidths=0.5)
    nx.draw_networkx_labels(G, pos, ax=ax, font_size=8)
    
    # Highlight hubs
    nx.draw_networkx_nodes(G, pos, nodelist=hub_nodes, ax=ax,
                          node_color='red', node_size=600, alpha=0.3,
                          edgecolors='red', linewidths=3)
    
    # Highlight bottlenecks
    nx.draw_networkx_nodes(G, pos, nodelist=bottleneck_nodes, ax=ax,
                          node_color='none', node_size=800, alpha=1.0,
                          edgecolors='purple', linewidths=3, node_shape='s')
    
    # Draw module boundaries
    for idx, community in enumerate(communities):
        if len(community) > 2:
            # Get positions of community nodes
            community_pos = {node: pos[node] for node in community if node in pos}
            if len(community_pos) > 0:
                x_coords = [pos[0] for pos in community_pos.values()]
                y_coords = [pos[1] for pos in community_pos.values()]
                
                # Draw convex hull
                from scipy.spatial import ConvexHull
                if len(x_coords) > 2:
                    points = np.column_stack([x_coords, y_coords])
                    hull = ConvexHull(points)
                    
                    for simplex in hull.simplices:
                        ax.plot(points[simplex, 0], points[simplex, 1], 
                               'k--', alpha=0.3, linewidth=1)
    
    # Annotations
    ax.text(0.02, 0.98, 'Network Features:', transform=ax.transAxes,
           fontsize=12, fontweight='bold', verticalalignment='top',
           bbox=dict(boxstyle='round', facecolor='wheat', alpha=0.5))
    
    ax.text(0.02, 0.92, f'● Hubs (red): {len(hub_nodes)} nodes',
           transform=ax.transAxes, fontsize=10, verticalalignment='top')
    ax.text(0.02, 0.88, f'■ Bottlenecks (purple): {len(bottleneck_nodes)} nodes',
           transform=ax.transAxes, fontsize=10, verticalalignment='top')
    ax.text(0.02, 0.84, f'--- Modules: {len(communities)} communities',
           transform=ax.transAxes, fontsize=10, verticalalignment='top')
    
    ax.set_title('Network Feature Annotation', fontsize=14, fontweight='bold')
    ax.axis('off')
    
    plt.tight_layout()
    plt.show()

print("\n=== Network Feature Annotation ===")
annotate_network_features(G)
