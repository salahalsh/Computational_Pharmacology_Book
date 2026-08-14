# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 6: Network Analysis Techniques
# Section: 6.3 Network Comparison and Differential Analysis > 6.3.1 Edge-Based Differential Analysis > Complete Python Implementation
# Source file: section_6_3_network_comparison_differential.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import networkx as nx
import numpy as np
import matplotlib.pyplot as plt
from scipy import stats
from collections import defaultdict

def compare_networks_edge_based(G_disease, G_healthy, weight_attr='weight', 
                                 weight_threshold_diff=0.3):
    """
    Compare two networks based on edge differences.
    
    Args:
        G_disease: NetworkX graph for disease condition
        G_healthy: NetworkX graph for healthy/control condition
        weight_attr: Edge attribute name for weights
        weight_threshold_diff: Minimum weight difference to consider as changed
    
    Returns:
        Dictionary with gained, lost, conserved, and rewired edges
    """
    # Get edge sets
    disease_edges = set(G_disease.edges())
    healthy_edges = set(G_healthy.edges())
    
    # For undirected graphs, normalize edge tuples
    if not G_disease.is_directed():
        disease_edges = {tuple(sorted(e)) for e in disease_edges}
        healthy_edges = {tuple(sorted(e)) for e in healthy_edges}
    
    # Identify gained and lost edges
    gained_edges = disease_edges - healthy_edges  # Present in disease, absent in healthy
    lost_edges = healthy_edges - disease_edges    # Present in healthy, absent in disease
    conserved_edges = disease_edges & healthy_edges  # Present in both
    
    # Identify rewired edges (weight changes for conserved edges)
    rewired_edges = []
    for edge in conserved_edges:
        u, v = edge
        
        # Get weights (handle both directed and undirected)
        if G_disease.has_edge(u, v):
            disease_weight = G_disease[u][v].get(weight_attr, 1.0)
        else:
            disease_weight = G_disease[v][u].get(weight_attr, 1.0)
        
        if G_healthy.has_edge(u, v):
            healthy_weight = G_healthy[u][v].get(weight_attr, 1.0)
        else:
            healthy_weight = G_healthy[v][u].get(weight_attr, 1.0)
        
        weight_diff = abs(disease_weight - healthy_weight)
        
        if weight_diff >= weight_threshold_diff:
            rewired_edges.append({
                'edge': edge,
                'disease_weight': disease_weight,
                'healthy_weight': healthy_weight,
                'weight_diff': weight_diff,
                'fold_change': disease_weight / healthy_weight if healthy_weight > 0 else np.inf
            })
    
    results = {
        'gained_edges': list(gained_edges),
        'lost_edges': list(lost_edges),
        'conserved_edges': list(conserved_edges),
        'rewired_edges': rewired_edges,
        'summary': {
            'num_gained': len(gained_edges),
            'num_lost': len(lost_edges),
            'num_conserved': len(conserved_edges),
            'num_rewired': len(rewired_edges),
            'disease_edges': len(disease_edges),
            'healthy_edges': len(healthy_edges)
        }
    }
    
    return results

def identify_hub_rewiring(G_disease, G_healthy, edge_diff_results):
    """
    Identify nodes with most differential connectivity (hub rewiring).
    """
    # Count edge changes per node
    node_changes = defaultdict(lambda: {'gained': 0, 'lost': 0, 'rewired': 0})
    
    for edge in edge_diff_results['gained_edges']:
        for node in edge:
            node_changes[node]['gained'] += 1
    
    for edge in edge_diff_results['lost_edges']:
        for node in edge:
            node_changes[node]['lost'] += 1
    
    for rewired in edge_diff_results['rewired_edges']:
        for node in rewired['edge']:
            node_changes[node]['rewired'] += 1
    
    # Calculate total rewiring score
    rewiring_scores = {}
    for node, changes in node_changes.items():
        rewiring_scores[node] = changes['gained'] + changes['lost'] + changes['rewired']
    
    # Sort by rewiring score
    sorted_nodes = sorted(rewiring_scores.items(), key=lambda x: x[1], reverse=True)
    
    return sorted_nodes, node_changes

# Example: Compare disease vs. healthy networks
def create_example_networks():
    """
    Create example disease and healthy networks for demonstration.
    """
    # Healthy network (scale-free)
    G_healthy = nx.barabasi_albert_graph(n=100, m=3, seed=42)
    
    # Add weights
    for u, v in G_healthy.edges():
        G_healthy[u][v]['weight'] = np.random.uniform(0.5, 1.0)
    
    # Disease network: Start with healthy, then modify
    G_disease = G_healthy.copy()
    
    # Simulate disease-specific changes:
    # 1. Remove some edges (lost connections)
    edges_to_remove = list(np.random.choice(list(G_disease.edges()), size=15, replace=False))
    G_disease.remove_edges_from(edges_to_remove)
    
    # 2. Add new edges (aberrant connections)
    nodes = list(G_disease.nodes())
    for _ in range(20):
        u, v = np.random.choice(nodes, size=2, replace=False)
        if not G_disease.has_edge(u, v):
            G_disease.add_edge(u, v, weight=np.random.uniform(0.3, 0.8))
    
    # 3. Rewire some edges (change weights)
    edges_to_rewire = list(np.random.choice(list(G_disease.edges()), size=25, replace=False))
    for u, v in edges_to_rewire:
        G_disease[u][v]['weight'] = np.random.uniform(0.2, 0.5)  # Reduced weights
    
    # Rename nodes to protein names
    mapping = {i: f"PROTEIN_{i}" for i in G_healthy.nodes()}
    G_healthy = nx.relabel_nodes(G_healthy, mapping)
    G_disease = nx.relabel_nodes(G_disease, mapping)
    
    return G_disease, G_healthy

# Create and compare networks
G_disease, G_healthy = create_example_networks()

edge_comparison = compare_networks_edge_based(G_disease, G_healthy, weight_threshold_diff=0.2)

print("=== Edge-Based Network Comparison ===")
print(f"Disease network: {edge_comparison['summary']['disease_edges']} edges")
print(f"Healthy network: {edge_comparison['summary']['healthy_edges']} edges")
print(f"\nGained edges (disease-specific): {edge_comparison['summary']['num_gained']}")
print(f"Lost edges: {edge_comparison['summary']['num_lost']}")
print(f"Conserved edges: {edge_comparison['summary']['num_conserved']}")
print(f"Rewired edges (weight changes): {edge_comparison['summary']['num_rewired']}")

# Identify most rewired nodes
rewired_nodes, node_changes = identify_hub_rewiring(G_disease, G_healthy, edge_comparison)

print(f"\n=== Top 10 Most Rewired Nodes ===")
for node, score in rewired_nodes[:10]:
    changes = node_changes[node]
    print(f"{node}: Total changes = {score} (Gained: {changes['gained']}, Lost: {changes['lost']}, Rewired: {changes['rewired']})")
