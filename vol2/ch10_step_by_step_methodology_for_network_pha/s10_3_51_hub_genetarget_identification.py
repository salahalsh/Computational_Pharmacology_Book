# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: 10.3 Phase 2: Network Analysis and Visualization > 10.3.1 Step 5: Topological Analysis > 5.1 Hub Gene/Target Identification
# Source file: chapter_10_section_3_phase2_analysis.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import networkx as nx
import pandas as pd
import numpy as np

def identify_hub_genes(G, method='degree', top_percent=10):
    """
    Identify hub genes/targets in network
    
    Parameters:
    -----------
    G : networkx.Graph
        Input network
    method : str
        'degree' (number of connections)
        'betweenness' (bridge nodes)
        'closeness' (centrally located)
        'eigenvector' (connected to other important nodes)
    top_percent : int
        Top percentage to classify as hubs (default 10%)
        
    Returns:
    --------
    pandas.DataFrame : Hub genes with scores
    """
    if method == 'degree':
        # Degree centrality: fraction of nodes connected to
        centrality = nx.degree_centrality(G)
    elif method == 'betweenness':
        # Betweenness: how often node appears on shortest paths
        centrality = nx.betweenness_centrality(G)
    elif method == 'closeness':
        # Closeness: average distance to all other nodes
        centrality = nx.closeness_centrality(G)
    elif method == 'eigenvector':
        # Eigenvector: connected to other high-scoring nodes
        centrality = nx.eigenvector_centrality(G, max_iter=1000)
    else:
        raise ValueError(f"Unknown method: {method}")
    
    # Convert to DataFrame
    df = pd.DataFrame([
        {'node': node, 'centrality': score}
        for node, score in centrality.items()
    ])
    df = df.sort_values('centrality', ascending=False)
    
    # Calculate threshold for top X%
    threshold = np.percentile(df['centrality'], 100 - top_percent)
    df['is_hub'] = df['centrality'] >= threshold
    
    # Add node attributes if available
    for idx, row in df.iterrows():
        node = row['node']
        if 'node_type' in G.nodes[node]:
            df.loc[idx, 'node_type'] = G.nodes[node]['node_type']
        if 'disease_associated' in G.nodes[node]:
            df.loc[idx, 'disease_associated'] = G.nodes[node]['disease_associated']
    
    return df

# Example usage:
# Assuming G_integrated from Section 10.2.4
hubs_degree = identify_hub_genes(G_integrated, method='degree', top_percent=10)

print("Top 10 Hub Genes (by Degree Centrality):")
print(hubs_degree.head(10))

# Output example:
#      node  centrality  is_hub node_type  disease_associated
# 0   PRKAA1      0.142    True   protein                True
# 1     INS       0.138    True   protein                True
# 2    INSR       0.135    True   protein                True
# 3    IRS1       0.128    True   protein                True
# 4   PPARG       0.121    True   protein                True
