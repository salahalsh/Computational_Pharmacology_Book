# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 6: Network Analysis Techniques
# Section: 6.2 Module Detection and Functional Enrichment > 6.2.1 Community Detection Algorithms > Complete Python Implementation
# Source file: section_6_2_module_detection_enrichment.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import networkx as nx
from networkx.algorithms import community
import matplotlib.pyplot as plt
import numpy as np
from collections import Counter, defaultdict

def louvain_community_detection(G, resolution=1.0, seed=42):
    """
    Louvain method for community detection.
    
    Args:
        G: NetworkX graph
        resolution: Resolution parameter (higher = more/smaller communities)
        seed: Random seed for reproducibility
    
    Returns:
        dict mapping nodes to community IDs and modularity score
    """
    # Use python-louvain or NetworkX implementation
    communities = community.louvain_communities(G, resolution=resolution, seed=seed)
    
    # Convert to node->community mapping
    node_to_community = {}
    for idx, comm in enumerate(communities):
        for node in comm:
            node_to_community[node] = idx
    
    # Compute modularity
    modularity_score = community.modularity(G, communities)
    
    results = {
        'communities': communities,
        'node_to_community': node_to_community,
        'num_communities': len(communities),
        'modularity': modularity_score,
        'community_sizes': [len(c) for c in communities]
    }
    
    return results

def analyze_community_structure(G, communities_result):
    """
    Detailed analysis of detected communities.
    """
    communities = communities_result['communities']
    node_to_comm = communities_result['node_to_community']
    
    # Compute statistics for each community
    community_stats = []
    
    for idx, comm in enumerate(communities):
        # Subgraph for this community
        subgraph = G.subgraph(comm)
        
        # Internal vs. external edges
        internal_edges = subgraph.number_of_edges()
        
        # External edges (edges from community nodes to outside nodes)
        external_edges = 0
        for node in comm:
            for neighbor in G.neighbors(node):
                if neighbor not in comm:
                    external_edges += 1
        
        # Conductance (lower = better separated community)
        total_edges = internal_edges + external_edges
        conductance = external_edges / total_edges if total_edges > 0 else 0
        
        # Average clustering within community
        try:
            avg_clustering = nx.average_clustering(subgraph)
        except:
            avg_clustering = 0
        
        # Average degree within community
        avg_degree = np.mean([subgraph.degree(n) for n in subgraph.nodes()]) if len(comm) > 0 else 0
        
        stats = {
            'community_id': idx,
            'size': len(comm),
            'internal_edges': internal_edges,
            'external_edges': external_edges,
            'conductance': conductance,
            'avg_clustering': avg_clustering,
            'avg_internal_degree': avg_degree,
            'density': nx.density(subgraph) if len(comm) > 1 else 0
        }
        
        community_stats.append(stats)
    
    return community_stats

# Example: Detect communities in PPI network
def load_example_ppi_with_annotations(seed=42):
    """
    Load example PPI network with protein annotations.
    In practice, load from STRING, BioGRID with GO/pathway annotations.

    Every random draw here uses one seeded generator, so the network, the
    communities and every statistic printed below are identical on every run.
    """
    # Create example network (scale-free)
    G = nx.barabasi_albert_graph(n=300, m=3, seed=seed)

    # Add protein names
    mapping = {i: f"PROTEIN_{i}" for i in G.nodes()}
    G = nx.relabel_nodes(G, mapping)

    # Placeholder pathway labels (in practice, load from GO/KEGG). These are
    # assigned independently of the network topology, so they carry no
    # community signal and must not be used as an enrichment annotation: the
    # enrichment listings (6.2.5, 6.2.6) build their own annotation tables and
    # state what signal, if any, those tables contain.
    rng = np.random.default_rng(seed)
    pathways = ['PI3K-AKT', 'MAPK', 'Apoptosis', 'Cell Cycle', 'Metabolism',
                'Inflammation', 'DNA Repair', 'Autophagy']

    for node in G.nodes():
        # Each protein belongs to 1-3 pathways
        num_pathways = rng.choice([1, 2, 3], p=[0.6, 0.3, 0.1])
        node_pathways = list(rng.choice(pathways, size=num_pathways, replace=False))
        G.nodes[node]['pathways'] = node_pathways

    return G

# Load network
ppi_network = load_example_ppi_with_annotations()
print(f"Network: {ppi_network.number_of_nodes()} nodes, {ppi_network.number_of_edges()} edges")

# Detect communities
louvain_result = louvain_community_detection(ppi_network, resolution=1.0)

print(f"\n=== Louvain Community Detection ===")
print(f"Number of communities: {louvain_result['num_communities']}")
print(f"Modularity: {louvain_result['modularity']:.4f}")
print(f"Community sizes: {sorted(louvain_result['community_sizes'], reverse=True)[:10]}")

# Analyze each community
comm_stats = analyze_community_structure(ppi_network, louvain_result)

print(f"\n=== Top 5 Largest Communities ===")
sorted_communities = sorted(comm_stats, key=lambda x: x['size'], reverse=True)[:5]
for stat in sorted_communities:
    print(f"\nCommunity {stat['community_id']}:")
    print(f"  Size: {stat['size']} proteins")
    print(f"  Internal edges: {stat['internal_edges']}")
    print(f"  External edges: {stat['external_edges']}")
    print(f"  Conductance: {stat['conductance']:.3f} (lower = better separated)")
    print(f"  Avg clustering: {stat['avg_clustering']:.3f}")
    print(f"  Density: {stat['density']:.3f}")
