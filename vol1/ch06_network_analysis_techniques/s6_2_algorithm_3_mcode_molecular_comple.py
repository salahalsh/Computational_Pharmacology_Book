# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 6: Network Analysis Techniques
# Section: 6.2 Module Detection and Functional Enrichment > 6.2.1 Community Detection Algorithms > Algorithm 3: MCODE (Molecular Complex Detection)
# Source file: section_6_2_module_detection_enrichment.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import numpy as np
import networkx as nx

def mcode_algorithm(G, vwp=0.2, haircut=True, fluff=False, min_score=2.0):
    """
    MCODE algorithm for molecular complex detection.
    
    Args:
        G: NetworkX graph
        vwp: Vertex weight percentage (clustering threshold)
        haircut: Remove singly-connected nodes
        fluff: Add peripheral nodes
        min_score: Minimum complex score
    
    Returns:
        List of complexes (sets of nodes)
    """
    # Step 1: Vertex weighting
    vertex_weights = {}
    
    for node in G.nodes():
        # Get neighbors
        neighbors = list(G.neighbors(node))
        if len(neighbors) == 0:
            vertex_weights[node] = 0
            continue
        
        # k-core of neighborhood
        neighborhood = G.subgraph([node] + neighbors)
        
        # Calculate highest k-core
        k_core = 0
        for k in range(len(neighbors), 0, -1):
            try:
                core = nx.k_core(neighborhood, k=k)
                if len(core) > 0:
                    k_core = k
                    break
            except:
                continue
        
        # Weight = k-core * density
        if len(neighbors) > 0:
            subgraph_density = nx.density(neighborhood)
            vertex_weights[node] = k_core * subgraph_density
        else:
            vertex_weights[node] = 0
    
    # Step 2: Complex prediction
    complexes = []
    used_nodes = set()
    
    # Sort nodes by weight
    sorted_nodes = sorted(vertex_weights.items(), key=lambda x: x[1], reverse=True)
    
    for seed_node, seed_weight in sorted_nodes:
        if seed_node in used_nodes:
            continue
        
        if seed_weight < min_score:
            break
        
        # Grow complex from seed
        complex_nodes = {seed_node}
        complex_weight = seed_weight
        
        # Get neighbors sorted by weight
        neighbors = [(n, vertex_weights[n]) for n in G.neighbors(seed_node)
                     if n not in used_nodes]
        neighbors.sort(key=lambda x: x[1], reverse=True)
        
        for neighbor, neighbor_weight in neighbors:
            # Add if weight threshold met
            if neighbor_weight >= vwp * complex_weight:
                complex_nodes.add(neighbor)
        
        # Haircut: remove singly-connected nodes
        if haircut and len(complex_nodes) > 2:
            to_remove = set()
            for node in complex_nodes:
                # Count connections within complex
                internal_connections = sum(1 for n in G.neighbors(node) if n in complex_nodes)
                if internal_connections <= 1:
                    to_remove.add(node)
            complex_nodes -= to_remove
        
        # Calculate complex score
        if len(complex_nodes) > 2:
            subgraph = G.subgraph(complex_nodes)
            complex_density = nx.density(subgraph)
            complex_score = complex_density * len(complex_nodes)
            
            if complex_score >= min_score:
                complexes.append(complex_nodes)
                used_nodes.update(complex_nodes)
    
    return complexes

# Run MCODE
mcode_complexes = mcode_algorithm(ppi_network, vwp=0.2, min_score=3.0)

print(f"\n=== MCODE Complex Detection ===")
print(f"Number of complexes found: {len(mcode_complexes)}")
print(f"Complex sizes: {[len(c) for c in sorted(mcode_complexes, key=len, reverse=True)[:10]]}")

for idx, complex_nodes in enumerate(sorted(mcode_complexes, key=len, reverse=True)[:5]):
    subgraph = ppi_network.subgraph(complex_nodes)
    density = nx.density(subgraph)
    print(f"\nComplex {idx+1}:")
    print(f"  Size: {len(complex_nodes)}")
    print(f"  Density: {density:.3f}")
    print(f"  Avg degree: {np.mean([subgraph.degree(n) for n in complex_nodes]):.2f}")
