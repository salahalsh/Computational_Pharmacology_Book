# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 6: Network Analysis Techniques
# Section: 6.3 Network Comparison and Differential Analysis > 6.3.2 Differential Connectivity Analysis > Node-Level Connectivity Changes
# Source file: section_6_3_network_comparison_differential.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import numpy as np
import matplotlib.pyplot as plt

def differential_connectivity_analysis(G_disease, G_healthy):
    """
    Analyze changes in node connectivity between networks.
    """
    # Get all nodes (union)
    all_nodes = set(G_disease.nodes()) | set(G_healthy.nodes())
    
    # Compute degree for each network
    degree_disease = dict(G_disease.degree())
    degree_healthy = dict(G_healthy.degree())
    
    # Calculate differential degree
    diff_connectivity = []
    
    for node in all_nodes:
        deg_disease = degree_disease.get(node, 0)
        deg_healthy = degree_healthy.get(node, 0)
        
        delta_degree = deg_disease - deg_healthy
        fold_change = (deg_disease / deg_healthy) if deg_healthy > 0 else np.inf
        
        diff_connectivity.append({
            'node': node,
            'degree_disease': deg_disease,
            'degree_healthy': deg_healthy,
            'delta_degree': delta_degree,
            'fold_change': fold_change,
            'percent_change': (delta_degree / deg_healthy * 100) if deg_healthy > 0 else np.inf
        })
    
    # Sort by absolute delta degree
    diff_connectivity.sort(key=lambda x: abs(x['delta_degree']), reverse=True)
    
    return diff_connectivity

def plot_differential_connectivity(diff_connectivity, top_n=20):
    """
    Visualize differential connectivity as waterfall plot.
    """
    # Get top gainers and losers
    top_changes = diff_connectivity[:top_n]
    
    nodes = [d['node'] for d in top_changes]
    delta_degrees = [d['delta_degree'] for d in top_changes]
    
    # Color by gain/loss
    colors = ['red' if d > 0 else 'blue' for d in delta_degrees]
    
    fig, axes = plt.subplots(1, 2, figsize=(16, 6))
    
    # Waterfall plot
    ax1 = axes[0]
    y_pos = np.arange(len(nodes))
    ax1.barh(y_pos, delta_degrees, color=colors, alpha=0.7, edgecolor='black')
    ax1.set_yticks(y_pos)
    ax1.set_yticklabels([n.replace('PROTEIN_', 'P') for n in nodes], fontsize=9)
    ax1.set_xlabel('ΔDegree (Disease - Healthy)', fontsize=12)
    ax1.set_title(f'Top {top_n} Differential Connectivity Changes', fontsize=14, fontweight='bold')
    ax1.axvline(0, color='black', linestyle='--', linewidth=1)
    ax1.grid(axis='x', alpha=0.3)
    
    # Scatter plot: Disease vs. Healthy degree
    ax2 = axes[1]
    disease_degrees = [d['degree_disease'] for d in diff_connectivity]
    healthy_degrees = [d['degree_healthy'] for d in diff_connectivity]
    delta_degrees_all = [d['delta_degree'] for d in diff_connectivity]
    
    # Color by delta degree
    scatter_colors = ['red' if d > 2 else 'blue' if d < -2 else 'gray' 
                      for d in delta_degrees_all]
    
    ax2.scatter(healthy_degrees, disease_degrees, c=scatter_colors, alpha=0.6, s=60,
                edgecolors='black', linewidths=0.5)
    
    # Diagonal line (no change)
    max_degree = max(max(disease_degrees), max(healthy_degrees))
    ax2.plot([0, max_degree], [0, max_degree], 'k--', linewidth=2, label='No change')
    
    ax2.set_xlabel('Healthy Degree', fontsize=12)
    ax2.set_ylabel('Disease Degree', fontsize=12)
    ax2.set_title('Disease vs. Healthy Connectivity', fontsize=14, fontweight='bold')
    ax2.legend()
    ax2.grid(alpha=0.3)
    
    plt.tight_layout()
    plt.show()

# Analyze differential connectivity
diff_conn = differential_connectivity_analysis(G_disease, G_healthy)

print("\n=== Differential Connectivity Analysis ===")
print(f"Total nodes analyzed: {len(diff_conn)}")

print("\nTop 10 Connectivity Gainers (ΔDegree > 0):")
gainers = [d for d in diff_conn if d['delta_degree'] > 0][:10]
for d in gainers:
    print(f"  {d['node']}: Δ = +{d['delta_degree']} ({d['degree_healthy']} → {d['degree_disease']})")

print("\nTop 10 Connectivity Losers (ΔDegree < 0):")
losers = [d for d in diff_conn if d['delta_degree'] < 0][:10]
for d in losers:
    print(f"  {d['node']}: Δ = {d['delta_degree']} ({d['degree_healthy']} → {d['degree_disease']})")

# Visualize
plot_differential_connectivity(diff_conn, top_n=20)
