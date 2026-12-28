# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 6: Network Analysis Techniques
# Section: 6.5 Network Visualization and Interpretation > 6.5.1 Layout Algorithms > Force-Directed Layout (Detailed)
# Source file: section_6_5_network_visualization_interpretation.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import matplotlib.pyplot as plt
import networkx as nx

def visualize_spring_layout_iterations(G, iterations=[0, 10, 50, 200]):
    """
    Show how spring layout evolves over iterations.
    """
    fig, axes = plt.subplots(1, 4, figsize=(16, 4))
    
    # Initialize random positions
    pos = nx.random_layout(G, seed=42)
    
    for idx, n_iter in enumerate(iterations):
        ax = axes[idx]
        
        # Compute layout with specified iterations
        if n_iter > 0:
            pos = nx.spring_layout(G, pos=pos, k=0.5, iterations=n_iter, seed=42)
        
        # Draw
        nx.draw_networkx_edges(G, pos, ax=ax, alpha=0.3, width=0.5)
        nx.draw_networkx_nodes(G, pos, ax=ax, node_size=200, 
                              node_color='steelblue', alpha=0.8)
        
        ax.set_title(f'Iteration {n_iter}', fontsize=12, fontweight='bold')
        ax.axis('off')
    
    plt.tight_layout()
    plt.show()

print("\n=== Spring Layout Evolution ===")
visualize_spring_layout_iterations(G)
