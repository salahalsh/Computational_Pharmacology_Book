# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: 10.2 Phase 1: Target Identification and Network Construction > 10.2.4 Step 4: Network Construction > 4.1 Drug-Target Network
# Source file: chapter_10_section_2_phase1_construction.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import pandas as pd
import networkx as nx

def create_drug_target_network(compound_targets):
    """
    Create drug-target bipartite network
    
    Parameters:
    -----------
    compound_targets : dict
        Keys: compound names
        Values: list of dicts with 'target' and 'score' keys
        
    Returns:
    --------
    networkx.Graph : Drug-target network
    """
    G = nx.Graph()
    
    for compound, targets in compound_targets.items():
        # Add compound node
        G.add_node(compound, node_type='compound')
        
        # Add target nodes and edges
        for target_info in targets:
            target = target_info['target']
            score = target_info['score']
            
            # Add target node (if not already present)
            if not G.has_node(target):
                G.add_node(target, node_type='target')
            
            # Add edge with weight = prediction score
            G.add_edge(compound, target, weight=score)
    
    return G

# Example usage:
compound_targets = {
    'Metformin': [
        {'target': 'AMPK', 'score': 0.85},
        {'target': 'Complex I', 'score': 0.72},
        {'target': 'OCT1', 'score': 0.68}
    ],
    'Berberine': [
        {'target': 'AMPK', 'score': 0.79},
        {'target': 'LDLR', 'score': 0.65},
        {'target': 'PCSK9', 'score': 0.61}
    ]
}

G_drug_target = create_drug_target_network(compound_targets)

print(f"Nodes: {G_drug_target.number_of_nodes()}")
print(f"Edges: {G_drug_target.number_of_edges()}")
print(f"Compounds: {len([n for n in G_drug_target.nodes() if G_drug_target.nodes[n]['node_type'] == 'compound'])}")
print(f"Targets: {len([n for n in G_drug_target.nodes() if G_drug_target.nodes[n]['node_type'] == 'target'])}")

# Output:
# Nodes: 7
# Edges: 6
# Compounds: 2
# Targets: 5
