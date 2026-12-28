# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 6: Network Analysis Techniques
# Section: 6.3 Network Comparison and Differential Analysis > 6.3.5 Therapeutic Intervention Analysis > Comparing Treated vs. Untreated Networks
# Source file: section_6_3_network_comparison_differential.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import numpy as np

def analyze_drug_intervention(G_disease, G_treated, G_healthy):
    """
    Analyze drug effects by comparing treated network to disease and healthy.
    
    Returns:
        - Restored edges (disease → healthy)
        - Normalized nodes (connectivity restored)
        - New drug-induced changes
    """
    # Compare disease → treated
    disease_treated = compare_networks_edge_based(G_disease, G_treated)
    
    # Compare treated → healthy
    treated_healthy = compare_networks_edge_based(G_treated, G_healthy)
    
    # Identify restored edges (present in healthy, absent in disease, restored in treated)
    disease_edges = set(G_disease.edges())
    treated_edges = set(G_treated.edges())
    healthy_edges = set(G_healthy.edges())
    
    # Normalize for undirected
    disease_edges = {tuple(sorted(e)) for e in disease_edges}
    treated_edges = {tuple(sorted(e)) for e in treated_edges}
    healthy_edges = {tuple(sorted(e)) for e in healthy_edges}
    
    # Restored edges: absent in disease, present in healthy, present in treated
    restored_edges = (healthy_edges - disease_edges) & treated_edges
    
    # Drug-induced edges: absent in both disease and healthy, present in treated
    drug_induced_edges = treated_edges - (disease_edges | healthy_edges)
    
    # Still-disrupted edges: present in healthy, absent in both disease and treated
    still_disrupted_edges = healthy_edges - (disease_edges | treated_edges)
    
    # Analyze connectivity normalization
    diff_conn_disease = differential_connectivity_analysis(G_disease, G_healthy)
    diff_conn_treated = differential_connectivity_analysis(G_treated, G_healthy)
    
    # Nodes with normalized connectivity
    normalized_nodes = []
    for disease_stat, treated_stat in zip(diff_conn_disease, diff_conn_treated):
        if disease_stat['node'] == treated_stat['node']:
            delta_improvement = abs(disease_stat['delta_degree']) - abs(treated_stat['delta_degree'])
            if delta_improvement > 0:  # Moved closer to healthy
                normalized_nodes.append({
                    'node': disease_stat['node'],
                    'disease_delta': disease_stat['delta_degree'],
                    'treated_delta': treated_stat['delta_degree'],
                    'improvement': delta_improvement
                })
    
    results = {
        'restored_edges': list(restored_edges),
        'drug_induced_edges': list(drug_induced_edges),
        'still_disrupted_edges': list(still_disrupted_edges),
        'normalized_nodes': sorted(normalized_nodes, key=lambda x: x['improvement'], reverse=True),
        'summary': {
            'num_restored': len(restored_edges),
            'num_drug_induced': len(drug_induced_edges),
            'num_still_disrupted': len(still_disrupted_edges),
            'num_normalized_nodes': len(normalized_nodes)
        }
    }
    
    return results

# Simulate treated network (disease network with some restoration)
G_treated = G_disease.copy()

# Restore some lost edges (drug effect)
disease_edges_set = set(G_disease.edges())
healthy_edges_set = set(G_healthy.edges())
lost_edges = list(healthy_edges_set - disease_edges_set)

# Restore 30% of lost edges
edges_to_restore = list(np.random.choice(len(lost_edges), size=int(0.3 * len(lost_edges)), replace=False))
for idx in edges_to_restore:
    u, v = lost_edges[idx]
    if G_healthy.has_edge(u, v):
        G_treated.add_edge(u, v, weight=G_healthy[u][v]['weight'])

# Analyze drug intervention
drug_effects = analyze_drug_intervention(G_disease, G_treated, G_healthy)

print("\n=== Drug Intervention Analysis ===")
print(f"Restored edges (disease-disrupted, now recovered): {drug_effects['summary']['num_restored']}")
print(f"Drug-induced edges (new connections): {drug_effects['summary']['num_drug_induced']}")
print(f"Still-disrupted edges (not restored): {drug_effects['summary']['num_still_disrupted']}")
print(f"Normalized nodes (connectivity restored): {drug_effects['summary']['num_normalized_nodes']}")

print("\nTop 10 Connectivity-Normalized Nodes:")
for node_info in drug_effects['normalized_nodes'][:10]:
    print(f"  {node_info['node']}: Δ improved by {node_info['improvement']:.1f} ({node_info['disease_delta']:.1f} → {node_info['treated_delta']:.1f})")

# Restoration rate
total_disrupted = len(G_healthy.edges()) - len(set(G_disease.edges()) & set(G_healthy.edges()))
restoration_rate = drug_effects['summary']['num_restored'] / total_disrupted if total_disrupted > 0 else 0
print(f"\nEdge restoration rate: {restoration_rate:.1%}")
