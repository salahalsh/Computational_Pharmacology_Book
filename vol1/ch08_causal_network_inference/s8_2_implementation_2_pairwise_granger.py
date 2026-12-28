# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 8: Causal Network Inference
# Section: 8.2 Methods for Causal Discovery > 8.2.2 Python Implementation: Granger Causality > Implementation 2: Pairwise Granger Causality Network
# Source file: section_8_2_methods_causal_discovery.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

from statsmodels.tsa.stattools import grangercausalitytests

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns

def infer_granger_causality_network(gene_expression, gene_names, max_lag=3, alpha=0.05):
    """
    Infer gene regulatory network using pairwise Granger causality tests.
    
    Parameters
    ----------
    gene_expression : ndarray
        Gene expression matrix (time × genes)
    gene_names : list
        List of gene names
    max_lag : int
        Maximum lag to test
    alpha : float
        Significance level
    
    Returns
    -------
    network : DataFrame
        Edge list with causality relationships
    adjacency : ndarray
        Adjacency matrix
    """
    print("\n" + "="*70)
    print("INFERRING GRANGER CAUSALITY NETWORK")
    print("="*70)
    
    n_genes = len(gene_names)
    adjacency = np.zeros((n_genes, n_genes))
    edges = []
    
    # Test all pairwise relationships
    for i, gene_i in enumerate(gene_names):
        for j, gene_j in enumerate(gene_names):
            if i == j:
                continue  # Skip self-loops
            
            X = gene_expression[:, i]
            Y = gene_expression[:, j]
            
            # Prepare data
            data = pd.DataFrame({'Y': Y, 'X': X})
            
            # Test Granger causality
            try:
                gc_results = grangercausalitytests(data[['Y', 'X']], max_lag, verbose=False)
                
                # Find minimum p-value across lags
                min_p_value = 1.0
                best_lag = None
                for lag in range(1, max_lag + 1):
                    test = gc_results[lag][0]
                    f_test = test['ssr_ftest']
                    p_value = f_test[1]
                    
                    if p_value < min_p_value:
                        min_p_value = p_value
                        best_lag = lag
                
                # If significant, add edge
                if min_p_value < alpha:
                    adjacency[i, j] = 1
                    edges.append({
                        'Source': gene_i,
                        'Target': gene_j,
                        'Lag': best_lag,
                        'P-value': f'{min_p_value:.4f}'
                    })
            except:
                pass  # Skip if test fails
    
    network_df = pd.DataFrame(edges)
    
    print(f"\n📊 Network Summary:")
    print(f"  Genes: {n_genes}")
    print(f"  Tested pairs: {n_genes * (n_genes - 1)}")
    print(f"  Causal edges: {len(edges)}")
    print(f"  Network density: {len(edges) / (n_genes * (n_genes - 1)):.3f}")
    
    if len(edges) > 0:
        print(f"\n🔗 Top Causal Edges:")
        print(network_df.head(10).to_string(index=False))
    
    print("\n" + "="*70)
    
    return network_df, adjacency

# Example: 5-gene network
print("\n=== Example: Inferring 5-Gene Regulatory Network ===")

# Simulate time-series gene expression
np.random.seed(123)
n_time = 100
n_genes = 5
gene_names = [f'Gene{i+1}' for i in range(n_genes)]

# Create expression matrix with causal relationships
# Gene1 → Gene2 → Gene3
# Gene1 → Gene4
# Gene3 → Gene5

expr = np.zeros((n_time, n_genes))

# Gene1: independent
expr[:, 0] = np.sin(0.1 * np.arange(n_time)) + np.random.normal(0, 0.2, n_time)

# Gene2: caused by Gene1 (lag 2)
for t in range(2, n_time):
    expr[t, 1] = 0.6 * expr[t-2, 0] + 0.3 * expr[t-1, 1] + np.random.normal(0, 0.15)

# Gene3: caused by Gene2 (lag 1)
for t in range(1, n_time):
    expr[t, 2] = 0.7 * expr[t-1, 1] + 0.2 * expr[t-1, 2] + np.random.normal(0, 0.15)

# Gene4: caused by Gene1 (lag 3)
for t in range(3, n_time):
    expr[t, 3] = 0.5 * expr[t-3, 0] + 0.3 * expr[t-1, 3] + np.random.normal(0, 0.15)

# Gene5: caused by Gene3 (lag 2)
for t in range(2, n_time):
    expr[t, 4] = 0.6 * expr[t-2, 2] + 0.2 * expr[t-1, 4] + np.random.normal(0, 0.15)

# Infer network
network, adjacency = infer_granger_causality_network(expr, gene_names, max_lag=5)

# Visualize network
import networkx as nx

fig, axes = plt.subplots(1, 2, figsize=(16, 6))

# Network graph
ax = axes[0]
G = nx.DiGraph()
for _, row in network.iterrows():
    G.add_edge(row['Source'], row['Target'], 
               label=f"lag {row['Lag']}\np={row['P-value']}")

pos = nx.spring_layout(G, seed=42)
nx.draw_networkx_nodes(G, pos, node_color='lightblue', 
                       node_size=2000, ax=ax)
nx.draw_networkx_labels(G, pos, font_size=12, 
                       font_weight='bold', ax=ax)
nx.draw_networkx_edges(G, pos, edge_color='gray', 
                       arrows=True, arrowsize=20, 
                       arrowstyle='->', width=2, ax=ax)
edge_labels = nx.get_edge_attributes(G, 'label')
nx.draw_networkx_edge_labels(G, pos, edge_labels, 
                            font_size=8, ax=ax)
ax.set_title('Inferred Granger Causality Network', 
            fontweight='bold', fontsize=14)
ax.axis('off')

# Adjacency matrix
ax = axes[1]
sns.heatmap(adjacency, annot=True, fmt='g', cmap='Blues', 
           xticklabels=gene_names, yticklabels=gene_names, 
           cbar_kws={'label': 'Causal Edge'}, ax=ax)
ax.set_xlabel('Target Gene', fontweight='bold')
ax.set_ylabel('Source Gene', fontweight='bold')
ax.set_title('Adjacency Matrix', fontweight='bold', fontsize=14)

plt.tight_layout()
plt.show()
