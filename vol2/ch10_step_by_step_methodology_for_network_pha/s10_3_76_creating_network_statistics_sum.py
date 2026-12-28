# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: 10.3 Phase 2: Network Analysis and Visualization > 10.3.3 Step 7: Network Visualization > 7.6 Creating Network Statistics Summary Table
# Source file: chapter_10_section_3_phase2_analysis.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import numpy as np
import pandas as pd
import networkx as nx

def create_network_statistics_table(G, centrality_df, module_stats):
    """
    Create summary table of network statistics for publication
    
    Parameters:
    -----------
    G : networkx.Graph
    centrality_df : pd.DataFrame (from comprehensive_centrality_analysis)
    module_stats : pd.DataFrame (from analyze_modules)
    
    Returns:
    --------
    pd.DataFrame : Publication-ready statistics table
    """
    # Basic network statistics
    stats = {
        'Metric': [],
        'Value': []
    }
    
    stats['Metric'].extend([
        'Total nodes',
        'Total edges',
        'Average degree',
        'Network density',
        'Number of modules',
        'Average clustering coefficient',
        'Average path length'
    ])
    
    avg_degree = np.mean([d for n, d in G.degree()])
    density = nx.density(G)
    n_modules = len(module_stats)
    avg_clustering = nx.average_clustering(G)
    
    # Average path length (only for connected components)
    if nx.is_connected(G):
        avg_path = nx.average_shortest_path_length(G)
    else:
        # Get largest connected component
        largest_cc = max(nx.connected_components(G), key=len)
        subgraph = G.subgraph(largest_cc)
        avg_path = nx.average_shortest_path_length(subgraph)
    
    stats['Value'].extend([
        G.number_of_nodes(),
        G.number_of_edges(),
        f"{avg_degree:.2f}",
        f"{density:.4f}",
        n_modules,
        f"{avg_clustering:.3f}",
        f"{avg_path:.2f}"
    ])
    
    # Hub gene statistics
    hubs = centrality_df[centrality_df['consensus_hub'] == True]
    stats['Metric'].append('Consensus hub genes')
    stats['Value'].append(len(hubs))
    
    # Disease-associated genes
    disease_genes = [n for n in G.nodes() if G.nodes[n].get('disease_associated', False)]
    stats['Metric'].append('Disease-associated genes')
    stats['Value'].append(len(disease_genes))
    
    df = pd.DataFrame(stats)
    
    # Export as CSV
    df.to_csv('network_statistics_table.csv', index=False)
    
    print("✅ Network statistics table saved: network_statistics_table.csv")
    
    return df

# Example usage:
stats_table = create_network_statistics_table(G_integrated, centrality_results, module_stats)
print("\n📊 Network Statistics Summary:")
print(stats_table)
