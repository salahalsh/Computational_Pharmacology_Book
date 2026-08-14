# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: 10.3 Phase 2: Network Analysis and Visualization > 10.3.3 Step 7: Network Visualization > 7.2 Exporting Network from Python to Cytoscape
# Source file: chapter_10_section_3_phase2_analysis.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

def export_network_for_cytoscape(G, filename='network.graphml'):
    """
    Export NetworkX graph to Cytoscape-compatible GraphML format
    
    Parameters:
    -----------
    G : networkx.Graph
        Network to export
    filename : str
        Output filename (.graphml extension)
    """
    import networkx as nx
    
    # Ensure all node attributes are simple types (no lists, dicts)
    for node in G.nodes():
        for attr, value in G.nodes[node].items():
            if isinstance(value, list):
                # Convert lists to comma-separated strings
                G.nodes[node][attr] = ','.join(map(str, value))
            elif isinstance(value, dict):
                # Convert dicts to JSON strings
                import json
                G.nodes[node][attr] = json.dumps(value)
    
    # Same for edges
    for edge in G.edges():
        for attr, value in G.edges[edge].items():
            if isinstance(value, list):
                G.edges[edge][attr] = ','.join(map(str, value))
            elif isinstance(value, dict):
                import json
                G.edges[edge][attr] = json.dumps(value)
    
    # Write to GraphML
    nx.write_graphml(G, filename)
    
    print(f"✅ Network exported to {filename}")
    print(f"📁 Import into Cytoscape: File → Import → Network from File...")

# Example usage:
export_network_for_cytoscape(G_integrated, 'drug_target_disease_network.graphml')
