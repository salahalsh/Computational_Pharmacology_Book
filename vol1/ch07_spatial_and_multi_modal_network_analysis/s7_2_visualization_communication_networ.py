# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 7: Spatial and Multi-Modal Network Analysis
# Section: 7.2 Spatial Network Reconstruction > 7.2.1 Cell-Cell Communication Networks > Visualization: Communication Network Diagrams
# Source file: section_7_2_spatial_network_reconstruction.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns

def visualize_ccc_network(comm_network, top_n=20, min_strength=0.01, figsize=(12, 10)):
    """
    Visualize cell-cell communication network as chord diagram or network graph.
    
    Parameters
    ----------
    comm_network : DataFrame
        Communication network from infer_lr_communication()
    top_n : int
        Show only top N strongest interactions
    min_strength : float
        Minimum strength threshold
    """
    import networkx as nx
    from matplotlib.patches import FancyArrowPatch
    
    # Filter
    df = comm_network[comm_network['strength'] >= min_strength].copy()
    df = df.nlargest(top_n, 'strength')
    
    # Aggregate by cell type pair (sum all L-R interactions)
    agg = df.groupby(['sender_type', 'receiver_type']).agg({
        'strength': 'sum',
        'interaction': lambda x: ', '.join(x.head(3))  # Top 3 interactions
    }).reset_index()
    
    fig, axes = plt.subplots(1, 2, figsize=figsize)
    
    # 1. Directed network graph
    ax = axes[0]
    G = nx.DiGraph()
    
    # Add nodes (cell types)
    cell_types = pd.concat([agg['sender_type'], agg['receiver_type']]).unique()
    for ct in cell_types:
        G.add_node(ct)
    
    # Add edges (communication)
    for _, row in agg.iterrows():
        G.add_edge(row['sender_type'], row['receiver_type'], weight=row['strength'])
    
    # Layout
    pos = nx.spring_layout(G, k=2, iterations=50, seed=42)
    
    # Draw nodes
    nx.draw_networkx_nodes(G, pos, node_size=3000, node_color='lightblue', 
                          edgecolors='steelblue', linewidths=2, ax=ax)
    
    # Draw edges with width proportional to strength
    edges = G.edges()
    weights = [G[u][v]['weight'] for u, v in edges]
    max_weight = max(weights)
    
    for (u, v), weight in zip(edges, weights):
        width = 1 + 10 * (weight / max_weight)  # Scale to 1-11
        ax.annotate('', xy=pos[v], xytext=pos[u],
                   arrowprops=dict(arrowstyle='->', lw=width, color='gray', alpha=0.6))
    
    # Draw labels
    nx.draw_networkx_labels(G, pos, font_size=10, font_weight='bold', ax=ax)
    
    ax.set_title('Cell-Cell Communication Network', fontweight='bold', fontsize=14)
    ax.axis('off')
    
    # 2. Heatmap of communication strength
    ax = axes[1]
    pivot = agg.pivot(index='sender_type', columns='receiver_type', values='strength').fillna(0)
    
    sns.heatmap(pivot, annot=True, fmt='.3f', cmap='Reds', square=True, 
               cbar_kws={'label': 'Communication Strength'}, ax=ax)
    ax.set_title('Communication Strength Matrix', fontweight='bold', fontsize=14)
    ax.set_xlabel('Receiver Cell Type', fontweight='bold')
    ax.set_ylabel('Sender Cell Type', fontweight='bold')
    
    plt.tight_layout()
    plt.show()
    
    # Print summary
    print("\n=== Top 10 Cell Type Interactions ===")
    top_interactions = agg.nlargest(10, 'strength')
    for _, row in top_interactions.iterrows():
        print(f"{row['sender_type']} → {row['receiver_type']}: {row['strength']:.4f}")
        print(f"  Key L-R: {row['interaction']}")

print("\n=== CCC Visualization ===")
print("Usage: visualize_ccc_network(comm_network)")
