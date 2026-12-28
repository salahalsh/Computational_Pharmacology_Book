# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 5: AI and Foundation Models in Network Pharmacology
# Section: 5.3 Graph Neural Networks for Biological Data > 5.3.3 Graph Attention Networks (GATs) > Practical Implementation: Drug-Target Interaction Prediction
# Source file: section_5_3_graph_neural_networks.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import torch

def visualize_attention_weights(model, drug_graph):
    """Extract and visualize attention weights from GAT"""
    model.eval()
    with torch.no_grad():
        # Forward pass with attention extraction
        x, edge_index = drug_graph.x, drug_graph.edge_index
        x, (edge_index_out, alpha) = model.drug_gat1(x, edge_index, return_attention_weights=True)
        
        # alpha: attention weights [num_edges, num_heads]
        # Visualize: for each atom, show which neighbors have high attention
        
        import networkx as nx
        import matplotlib.pyplot as plt
        
        G = nx.Graph()
        for i, j in edge_index_out.t().numpy():
            weight = alpha[i].mean().item()  # Average across heads
            G.add_edge(i, j, weight=weight)
        
        pos = nx.spring_layout(G)
        edges = G.edges()
        weights = [G[u][v]['weight'] for u, v in edges]
        
        nx.draw(G, pos, edge_color=weights, edge_cmap=plt.cm.Reds, width=3, with_labels=True)
        plt.title("GAT Attention Weights on Molecular Graph")
        plt.show()
