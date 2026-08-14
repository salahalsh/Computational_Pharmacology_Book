# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 6: Network Analysis Techniques
# Section: 6.5 Network Visualization and Interpretation > 6.5.5 Interactive Visualization Tools > Cytoscape for Advanced Visualization
# Source file: section_6_5_network_visualization_interpretation.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

def export_for_cytoscape(G, node_file='nodes.csv', edge_file='edges.csv'):
    """
    Export network in Cytoscape-compatible format.
    """
    import pandas as pd
    
    # Export nodes
    node_data = []
    for node in G.nodes():
        node_data.append({
            'id': node,
            'label': node,
            'module': G.nodes[node]['module'],
            'module_id': G.nodes[node]['module_id'],
            'degree': G.degree(node)
        })
    
    df_nodes = pd.DataFrame(node_data)
    df_nodes.to_csv(node_file, index=False)
    
    # Export edges
    edge_data = []
    for u, v in G.edges():
        edge_data.append({
            'source': u,
            'target': v,
            'interaction': 'interacts_with',
            'weight': G[u][v].get('weight', 1.0)
        })
    
    df_edges = pd.DataFrame(edge_data)
    df_edges.to_csv(edge_file, index=False)
    
    print(f"✓ Exported for Cytoscape:")
    print(f"  Nodes: {node_file} ({len(df_nodes)} nodes)")
    print(f"  Edges: {edge_file} ({len(df_edges)} edges)")
    print(f"\nTo import in Cytoscape:")
    print(f"  1. File → Import → Network from File → {edge_file}")
    print(f"  2. File → Import → Table from File → {node_file}")
    print(f"  3. Select 'id' column as key for both")

# Export for Cytoscape
print("\n=== Export for Cytoscape ===")
# Uncomment to export
# export_for_cytoscape(G)
print("(Code available - exports CSV files compatible with Cytoscape)")
