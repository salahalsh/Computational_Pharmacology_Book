# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 6: Network Analysis Techniques
# Section: 6.5 Network Visualization and Interpretation > 6.5.3 Color Schemes and Accessibility > Colorblind-Friendly Palettes
# Source file: section_6_5_network_visualization_interpretation.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import matplotlib.pyplot as plt
import networkx as nx

def demonstrate_color_palettes(G, pos=None):
    """
    Show colorblind-friendly color schemes.
    """
    if pos is None:
        pos = nx.spring_layout(G, k=0.5, iterations=50, seed=42)
    
    # Color palettes
    palettes = {
        'Default (Poor)': {1: '#FF0000', 2: '#00FF00', 3: '#0000FF'},  # Red-green problematic
        'Colorblind-Safe (Okabe-Ito)': {1: '#E69F00', 2: '#56B4E9', 3: '#009E73'},
        'Viridis (Perceptually Uniform)': {1: '#440154', 2: '#21918c', 3: '#fde725'},
        'Grayscale (Print-Safe)': {1: '#000000', 2: '#666666', 3: '#CCCCCC'}
    }
    
    fig, axes = plt.subplots(2, 2, figsize=(14, 10))
    axes = axes.flatten()
    
    for idx, (palette_name, colors) in enumerate(palettes.items()):
        ax = axes[idx]
        
        node_colors = [colors[G.nodes[node]['module_id']] for node in G.nodes()]
        
        nx.draw_networkx_edges(G, pos, ax=ax, alpha=0.2, width=0.5)
        nx.draw_networkx_nodes(G, pos, ax=ax, node_color=node_colors,
                              node_size=400, alpha=0.9, edgecolors='black', linewidths=0.5)
        nx.draw_networkx_labels(G, pos, ax=ax, font_size=7)
        
        # Legend
        from matplotlib.patches import Patch
        legend_elements = [
            Patch(facecolor=colors[1], label='Cell Cycle'),
            Patch(facecolor=colors[2], label='Apoptosis'),
            Patch(facecolor=colors[3], label='DNA Repair')
        ]
        ax.legend(handles=legend_elements, loc='upper left', fontsize=8)
        
        ax.set_title(palette_name, fontsize=12, fontweight='bold')
        ax.axis('off')
    
    plt.tight_layout()
    plt.show()

print("\n=== Colorblind-Friendly Palettes ===")
demonstrate_color_palettes(G)
