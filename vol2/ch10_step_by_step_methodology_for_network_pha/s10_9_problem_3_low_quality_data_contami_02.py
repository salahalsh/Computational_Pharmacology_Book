# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: 10.9.1 Network Construction Errors > Problem 3: Low-Quality Data Contamination
# Source file: chapter_10_section_9_pitfalls_troubleshooting.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import networkx as nx

def clean_network(G, min_confidence=0.7, min_degree=2, remove_isolates=True):
    """
    Clean network by removing low-quality elements
    """
    G_clean = G.copy()
    
    print("NETWORK CLEANING PIPELINE")
    print("="*80)
    print(f"Input network: {G_clean.number_of_nodes()} nodes, {G_clean.number_of_edges()} edges")
    
    # Step 1: Remove low-confidence edges
    confidences = nx.get_edge_attributes(G_clean, 'confidence')
    if confidences:
        edges_to_remove = [(u, v) for (u, v), conf in confidences.items() 
                          if conf < min_confidence]
        G_clean.remove_edges_from(edges_to_remove)
        print(f"  ✓ Removed {len(edges_to_remove)} low-confidence edges (< {min_confidence})")
    
    # Step 2: Remove self-loops
    self_loops = list(nx.selfloop_edges(G_clean))
    G_clean.remove_edges_from(self_loops)
    if self_loops:
        print(f"  ✓ Removed {len(self_loops)} self-loops")
    
    # Step 3: Remove isolated nodes
    if remove_isolates:
        isolated = list(nx.isolates(G_clean))
        G_clean.remove_nodes_from(isolated)
        if isolated:
            print(f"  ✓ Removed {len(isolated)} isolated nodes")
    
    # Step 4: Remove low-degree nodes
    low_degree_nodes = [n for n, d in G_clean.degree() if d < min_degree]
    G_clean.remove_nodes_from(low_degree_nodes)
    if low_degree_nodes:
        print(f"  ✓ Removed {len(low_degree_nodes)} low-degree nodes (< {min_degree})")
    
    # Step 5: Keep only largest connected component
    if nx.number_connected_components(G_clean) > 1:
        largest_cc = max(nx.connected_components(G_clean), key=len)
        nodes_to_remove = set(G_clean.nodes()) - largest_cc
        G_clean.remove_nodes_from(nodes_to_remove)
        print(f"  ✓ Kept largest component, removed {len(nodes_to_remove)} nodes")
    
    print(f"\nOutput network: {G_clean.number_of_nodes()} nodes, {G_clean.number_of_edges()} edges")
    print(f"Reduction: {(1 - G_clean.number_of_nodes()/G.number_of_nodes())*100:.1f}% nodes, "
          f"{(1 - G_clean.number_of_edges()/G.number_of_edges())*100:.1f}% edges")
    print("="*80)
    
    return G_clean

# Use
G_clean = clean_network(G, min_confidence=0.7, min_degree=2)
