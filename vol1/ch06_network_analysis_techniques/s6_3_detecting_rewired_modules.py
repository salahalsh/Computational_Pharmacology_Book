# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 6: Network Analysis Techniques
# Section: 6.3 Network Comparison and Differential Analysis > 6.3.3 Module Preservation Analysis > Detecting Rewired Modules
# Source file: section_6_3_network_comparison_differential.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import matplotlib.pyplot as plt
import networkx as nx

def module_preservation_analysis(G_disease, G_healthy, healthy_communities):
    """
    Analyze how well modules from healthy network are preserved in disease.
    
    Args:
        G_disease: Disease network
        G_healthy: Healthy network
        healthy_communities: List of sets (modules from healthy network)
    
    Returns:
        Preservation statistics for each module
    """
    preservation_stats = []
    
    for idx, module_nodes in enumerate(healthy_communities):
        # Module nodes that exist in both networks
        module_in_disease = module_nodes & set(G_disease.nodes())
        module_in_healthy = module_nodes & set(G_healthy.nodes())
        
        if len(module_in_healthy) == 0:
            continue
        
        # 1. Size preservation
        size_preservation = len(module_in_disease) / len(module_in_healthy)
        
        # 2. Internal edge preservation
        # Edges within module in healthy
        healthy_internal_edges = []
        for u in module_in_healthy:
            for v in module_in_healthy:
                if u < v and G_healthy.has_edge(u, v):
                    healthy_internal_edges.append((u, v))
        
        # Edges within module in disease
        disease_internal_edges = []
        for u in module_in_disease:
            for v in module_in_disease:
                if u < v and G_disease.has_edge(u, v):
                    disease_internal_edges.append((u, v))
        
        # Preservation = (edges in both) / (edges in healthy)
        if len(healthy_internal_edges) > 0:
            conserved_internal = set(healthy_internal_edges) & set(disease_internal_edges)
            internal_edge_preservation = len(conserved_internal) / len(healthy_internal_edges)
        else:
            internal_edge_preservation = 0
        
        # 3. Module density preservation
        if len(module_in_healthy) > 1:
            healthy_subgraph = G_healthy.subgraph(module_in_healthy)
            healthy_density = nx.density(healthy_subgraph)
        else:
            healthy_density = 0
        
        if len(module_in_disease) > 1:
            disease_subgraph = G_disease.subgraph(module_in_disease)
            disease_density = nx.density(disease_subgraph)
        else:
            disease_density = 0
        
        density_preservation = disease_density / healthy_density if healthy_density > 0 else 0
        
        # 4. Composite preservation score
        preservation_score = (size_preservation + internal_edge_preservation + density_preservation) / 3
        
        preservation_stats.append({
            'module_id': idx,
            'module_size_healthy': len(module_in_healthy),
            'module_size_disease': len(module_in_disease),
            'size_preservation': size_preservation,
            'internal_edge_preservation': internal_edge_preservation,
            'density_healthy': healthy_density,
            'density_disease': disease_density,
            'density_preservation': density_preservation,
            'preservation_score': preservation_score,
            'status': 'Preserved' if preservation_score > 0.7 else 'Disrupted' if preservation_score < 0.3 else 'Partially preserved'
        })
    
    return preservation_stats

# Detect modules in healthy network
from networkx.algorithms import community as comm

healthy_communities = comm.louvain_communities(G_healthy, seed=42)
print(f"\n=== Module Preservation Analysis ===")
print(f"Detected {len(healthy_communities)} modules in healthy network")

# Analyze preservation
preservation = module_preservation_analysis(G_disease, G_healthy, healthy_communities)

print(f"\nModule Preservation Summary:")
for stat in sorted(preservation, key=lambda x: x['preservation_score']):
    print(f"\nModule {stat['module_id']} ({stat['status']}):")
    print(f"  Size: {stat['module_size_healthy']} → {stat['module_size_disease']} (preservation: {stat['size_preservation']:.2f})")
    print(f"  Internal edges: {stat['internal_edge_preservation']:.2%}")
    print(f"  Density: {stat['density_healthy']:.3f} → {stat['density_disease']:.3f} (preservation: {stat['density_preservation']:.2f})")
    print(f"  Overall preservation score: {stat['preservation_score']:.2f}")

def plot_module_preservation(preservation_stats):
    """
    Visualize module preservation.
    """
    # Sort by preservation score
    preservation_stats.sort(key=lambda x: x['preservation_score'], reverse=True)
    
    module_ids = [f"Module {s['module_id']}" for s in preservation_stats]
    scores = [s['preservation_score'] for s in preservation_stats]
    
    # Color by status
    colors = []
    for s in preservation_stats:
        if s['status'] == 'Preserved':
            colors.append('green')
        elif s['status'] == 'Disrupted':
            colors.append('red')
        else:
            colors.append('orange')
    
    plt.figure(figsize=(12, 6))
    bars = plt.bar(range(len(module_ids)), scores, color=colors, alpha=0.7, edgecolor='black')
    plt.xticks(range(len(module_ids)), module_ids, rotation=45, ha='right')
    plt.ylabel('Preservation Score', fontsize=12)
    plt.title('Module Preservation: Healthy → Disease', fontsize=14, fontweight='bold')
    plt.axhline(0.7, color='green', linestyle='--', linewidth=1, label='Preserved threshold')
    plt.axhline(0.3, color='red', linestyle='--', linewidth=1, label='Disrupted threshold')
    plt.legend()
    plt.grid(axis='y', alpha=0.3)
    plt.tight_layout()
    plt.show()

plot_module_preservation(preservation)
