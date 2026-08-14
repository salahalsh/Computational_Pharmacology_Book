# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 6: Network Analysis Techniques
# Section: 6.5 Network Visualization and Interpretation > 6.5.1 Layout Algorithms > Complete Python Implementations
# Source file: section_6_5_network_visualization_interpretation.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import networkx as nx
import matplotlib.pyplot as plt
import numpy as np
from matplotlib import patches
import warnings
warnings.filterwarnings('ignore')

def create_example_network():
    """
    Create example protein-protein interaction network.
    """
    # Fix the RNG so the network is reproducible and its statistics
    # match the figure legend reported later in this section.
    np.random.seed(15602)

    # Create network with community structure
    G = nx.Graph()
    
    # Module 1: Cell cycle proteins
    module1 = ['CDK1', 'CDK2', 'CDK4', 'CCNA2', 'CCNB1', 'CCND1', 'RB1', 'E2F1']
    G.add_edges_from([(module1[i], module1[j]) for i in range(len(module1)) 
                      for j in range(i+1, len(module1)) if np.random.random() > 0.6])
    
    # Module 2: Apoptosis proteins
    module2 = ['TP53', 'BAX', 'BCL2', 'CASP3', 'CASP8', 'CASP9', 'APAF1', 'CYCS']
    G.add_edges_from([(module2[i], module2[j]) for i in range(len(module2)) 
                      for j in range(i+1, len(module2)) if np.random.random() > 0.6])
    
    # Module 3: DNA repair
    module3 = ['BRCA1', 'BRCA2', 'ATM', 'ATR', 'CHEK1', 'CHEK2', 'RAD51', 'XRCC1']
    G.add_edges_from([(module3[i], module3[j]) for i in range(len(module3)) 
                      for j in range(i+1, len(module3)) if np.random.random() > 0.6])
    
    # Inter-module edges
    G.add_edges_from([
        ('TP53', 'CDK2'), ('TP53', 'CCNB1'),  # p53 regulates cell cycle
        ('TP53', 'ATM'), ('TP53', 'CHEK2'),   # p53 in DNA damage response
        ('RB1', 'E2F1'), ('CDK4', 'RB1'),     # RB-E2F pathway
        ('CASP3', 'BRCA1'),                    # Apoptosis-DNA repair crosstalk
    ])
    
    # Add node attributes
    for node in module1:
        G.nodes[node]['module'] = 'Cell Cycle'
        G.nodes[node]['module_id'] = 1
    for node in module2:
        G.nodes[node]['module'] = 'Apoptosis'
        G.nodes[node]['module_id'] = 2
    for node in module3:
        G.nodes[node]['module'] = 'DNA Repair'
        G.nodes[node]['module_id'] = 3
    
    # Add degree as node attribute
    for node in G.nodes():
        G.nodes[node]['degree'] = G.degree(node)
    
    return G

G = create_example_network()
print(f"Example network: {G.number_of_nodes()} nodes, {G.number_of_edges()} edges")

def compare_layouts(G, figsize=(16, 10)):
    """
    Compare different layout algorithms side by side.
    """
    # Compute layouts
    layouts = {
        'Spring (Force-Directed)': nx.spring_layout(G, k=0.5, iterations=50, seed=42),
        'Kamada-Kawai': nx.kamada_kawai_layout(G),
        'Circular': nx.circular_layout(G),
        'Spectral': nx.spectral_layout(G),
        'Shell (Modules)': nx.shell_layout(G, nlist=[
            [n for n in G.nodes() if G.nodes[n]['module_id'] == 1],
            [n for n in G.nodes() if G.nodes[n]['module_id'] == 2],
            [n for n in G.nodes() if G.nodes[n]['module_id'] == 3]
        ]),
        'Random': nx.random_layout(G, seed=42)
    }
    
    # Plot
    fig, axes = plt.subplots(2, 3, figsize=figsize)
    axes = axes.flatten()
    
    for idx, (layout_name, pos) in enumerate(layouts.items()):
        ax = axes[idx]
        
        # Draw network
        nx.draw_networkx_edges(G, pos, ax=ax, alpha=0.3, width=0.5)
        nx.draw_networkx_nodes(G, pos, ax=ax, node_size=300, 
                              node_color='steelblue', alpha=0.8)
        nx.draw_networkx_labels(G, pos, ax=ax, font_size=6)
        
        ax.set_title(layout_name, fontsize=12, fontweight='bold')
        ax.axis('off')
    
    plt.tight_layout()
    plt.show()

# Compare layouts
print("\n=== Comparing Layout Algorithms ===")
compare_layouts(G)
