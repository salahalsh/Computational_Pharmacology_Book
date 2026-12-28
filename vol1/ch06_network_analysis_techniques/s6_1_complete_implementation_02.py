# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 6: Network Analysis Techniques
# Section: 6.1 Topological Analysis > 6.1.4 Betweenness and Closeness Centrality > Complete Implementation
# Source file: section_6_1_topological_analysis.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import numpy as np
import matplotlib.pyplot as plt
import networkx as nx

def compute_centrality_metrics(G):
    """
    Compute all major centrality measures.
    """
    # For large networks, use approximate algorithms
    n = G.number_of_nodes()
    
    if n > 1000:
        print(f"Large network ({n} nodes). Using approximate centrality algorithms.")
        # Use sampling for betweenness
        betweenness = nx.betweenness_centrality(G, k=min(100, n))
    else:
        betweenness = nx.betweenness_centrality(G)
    
    # Closeness centrality (requires connected graph)
    if nx.is_connected(G):
        closeness = nx.closeness_centrality(G)
    else:
        # Compute for largest connected component
        largest_cc = max(nx.connected_components(G), key=len)
        G_cc = G.subgraph(largest_cc)
        closeness_cc = nx.closeness_centrality(G_cc)
        closeness = {n: closeness_cc.get(n, 0) for n in G.nodes()}
    
    # Eigenvector centrality
    try:
        eigenvector = nx.eigenvector_centrality(G, max_iter=1000)
    except:
        eigenvector = nx.eigenvector_centrality_numpy(G)
    
    # Degree centrality (normalized)
    degree_cent = nx.degree_centrality(G)
    
    centrality_metrics = {
        'betweenness': betweenness,
        'closeness': closeness,
        'eigenvector': eigenvector,
        'degree_centrality': degree_cent
    }
    
    return centrality_metrics

def identify_key_proteins(G, centrality_metrics, top_n=20):
    """
    Identify key proteins based on multiple centrality criteria.
    """
    # Normalize all centralities to [0, 1]
    normalized = {}
    for metric_name, values in centrality_metrics.items():
        max_val = max(values.values())
        if max_val > 0:
            normalized[metric_name] = {n: v/max_val for n, v in values.items()}
        else:
            normalized[metric_name] = values
    
    # Composite score (average of all centralities)
    composite_score = {}
    for node in G.nodes():
        composite_score[node] = np.mean([
            normalized['betweenness'][node],
            normalized['closeness'][node],
            normalized['eigenvector'][node],
            normalized['degree_centrality'][node]
        ])
    
    # Rank proteins
    ranked = sorted(composite_score.items(), key=lambda x: x[1], reverse=True)
    
    # Categorize proteins
    high_bc_low_dc = [n for n in G.nodes() 
                      if normalized['betweenness'][n] > 0.5 and normalized['degree_centrality'][n] < 0.3]
    
    high_dc_high_ec = [n for n in G.nodes()
                       if normalized['degree_centrality'][n] > 0.5 and normalized['eigenvector'][n] > 0.5]
    
    results = {
        'top_proteins': ranked[:top_n],
        'bottleneck_proteins': high_bc_low_dc[:10],  # High BC, low degree = bottlenecks
        'super_hubs': high_dc_high_ec[:10],  # High degree + eigenvector = super hubs
        'composite_scores': composite_score
    }
    
    return results

def plot_centrality_comparison(centrality_metrics, network_name="Network"):
    """
    Compare different centrality measures.
    """
    fig, axes = plt.subplots(2, 2, figsize=(14, 12))
    
    metrics = ['betweenness', 'closeness', 'eigenvector', 'degree_centrality']
    titles = ['Betweenness Centrality', 'Closeness Centrality', 
              'Eigenvector Centrality', 'Degree Centrality']
    colors = ['red', 'blue', 'green', 'purple']
    
    for idx, (metric, title, color) in enumerate(zip(metrics, titles, colors)):
        ax = axes[idx // 2, idx % 2]
        values = list(centrality_metrics[metric].values())
        
        ax.hist(values, bins=50, color=color, alpha=0.7, edgecolor='black')
        ax.axvline(np.mean(values), color='black', linestyle='--', linewidth=2,
                   label=f'Mean = {np.mean(values):.4f}')
        ax.set_xlabel(title, fontsize=11)
        ax.set_ylabel('Frequency', fontsize=11)
        ax.set_title(f'{network_name}: {title}', fontsize=12, fontweight='bold')
        ax.legend()
        ax.grid(alpha=0.3)
    
    plt.tight_layout()
    plt.show()

def plot_centrality_correlation(centrality_metrics):
    """
    Plot correlation between different centrality measures.
    """
    import pandas as pd
    import seaborn as sns
    
    # Convert to DataFrame
    df = pd.DataFrame(centrality_metrics)
    
    # Correlation matrix
    corr = df.corr()
    
    plt.figure(figsize=(8, 6))
    sns.heatmap(corr, annot=True, cmap='coolwarm', center=0, 
                square=True, linewidths=1, cbar_kws={"shrink": 0.8})
    plt.title('Centrality Measures Correlation', fontsize=14, fontweight='bold')
    plt.tight_layout()
    plt.show()
    
    return corr

# Compute centralities
centrality_metrics = compute_centrality_metrics(ppi_network)

print("\n=== Centrality Analysis ===")
for metric_name, values in centrality_metrics.items():
    print(f"{metric_name.capitalize()}:")
    print(f"  Mean: {np.mean(list(values.values())):.4f}")
    print(f"  Max: {np.max(list(values.values())):.4f}")
    top_5 = sorted(values.items(), key=lambda x: x[1], reverse=True)[:5]
    print(f"  Top 5: {top_5}\n")

# Identify key proteins
key_proteins = identify_key_proteins(ppi_network, centrality_metrics, top_n=20)

print("=== Key Protein Classification ===")
print(f"\nTop 10 proteins by composite score:")
for protein, score in key_proteins['top_proteins'][:10]:
    print(f"  {protein}: {score:.4f}")

print(f"\nBottleneck proteins (high betweenness, low degree):")
print(f"  {key_proteins['bottleneck_proteins'][:5]}")

print(f"\nSuper hubs (high degree + eigenvector):")
print(f"  {key_proteins['super_hubs'][:5]}")

# Visualize
plot_centrality_comparison(centrality_metrics, "Human PPI Network")
correlation_matrix = plot_centrality_correlation(centrality_metrics)

print("\n=== Centrality Correlation Matrix ===")
print(correlation_matrix)
