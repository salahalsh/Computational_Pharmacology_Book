# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: 10.3 Phase 2: Network Analysis and Visualization > 10.3.3 Step 7: Network Visualization > 7.2 Exporting Network from Python to Cytoscape
# Source file: chapter_10_section_3_phase2_analysis.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

def export_network_as_tables(G, node_file='nodes.csv', edge_file='edges.csv'):
    """
    Export network as separate node and edge tables (Cytoscape Style Networks)
    
    Parameters:
    -----------
    G : networkx.Graph
    node_file : str
        Output filename for nodes
    edge_file : str
        Output filename for edges
    """
    import pandas as pd
    
    # Create node table
    nodes_data = []
    for node in G.nodes():
        node_attrs = {'id': node}
        node_attrs.update(G.nodes[node])
        nodes_data.append(node_attrs)
    
    nodes_df = pd.DataFrame(nodes_data)
    nodes_df.to_csv(node_file, index=False)
    
    # Create edge table
    edges_data = []
    for source, target in G.edges():
        edge_attrs = {
            'source': source,
            'target': target,
            'interaction': 'interacts'
        }
        edge_attrs.update(G.edges[source, target])
        edges_data.append(edge_attrs)
    
    edges_df = pd.DataFrame(edges_data)
    edges_df.to_csv(edge_file, index=False)
    
    print(f"✅ Nodes exported to {node_file}")
    print(f"✅ Edges exported to {edge_file}")
    print(f"📁 Import into Cytoscape:")
    print(f"   1. File → Import → Network from File... → Select {edge_file}")
    print(f"   2. File → Import → Table from File... → Select {node_file}")

# Example usage:
export_network_as_tables(G_integrated)
