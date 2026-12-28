# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: 10.3 Phase 2: Network Analysis and Visualization > 10.3.1 Step 5: Topological Analysis > 5.3 Comprehensive Centrality Analysis
# Source file: chapter_10_section_3_phase2_analysis.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import pandas as pd
import networkx as nx

def comprehensive_centrality_analysis(G, top_n=20):
    """
    Calculate all centrality measures and identify consensus hubs
    
    Parameters:
    -----------
    G : networkx.Graph
        Input network
    top_n : int
        Number of top nodes to report per metric
        
    Returns:
    --------
    pandas.DataFrame : Nodes with all centrality scores
    """
    # Calculate all centralities
    degree_cent = nx.degree_centrality(G)
    between_cent = nx.betweenness_centrality(G)
    close_cent = nx.closeness_centrality(G)
    
    # Eigenvector can fail on disconnected graphs
    try:
        eigen_cent = nx.eigenvector_centrality(G, max_iter=1000)
    except:
        print("⚠️ Warning: Eigenvector centrality failed (disconnected graph?)")
        eigen_cent = {node: 0 for node in G.nodes()}
    
    # Combine into DataFrame
    df = pd.DataFrame({
        'node': list(G.nodes()),
        'degree': [degree_cent[n] for n in G.nodes()],
        'betweenness': [between_cent[n] for n in G.nodes()],
        'closeness': [close_cent[n] for n in G.nodes()],
        'eigenvector': [eigen_cent[n] for n in G.nodes()]
    })
    
    # Calculate composite score (average rank across metrics)
    for metric in ['degree', 'betweenness', 'closeness', 'eigenvector']:
        df[f'{metric}_rank'] = df[metric].rank(ascending=False)
    
    df['avg_rank'] = df[['degree_rank', 'betweenness_rank', 
                          'closeness_rank', 'eigenvector_rank']].mean(axis=1)
    
    # Sort by composite rank
    df = df.sort_values('avg_rank')
    
    # Identify consensus hubs (top 10% in ≥2 metrics)
    threshold = len(df) * 0.1
    df['is_hub_degree'] = df['degree_rank'] <= threshold
    df['is_hub_between'] = df['betweenness_rank'] <= threshold
    df['is_hub_close'] = df['closeness_rank'] <= threshold
    df['is_hub_eigen'] = df['eigenvector_rank'] <= threshold
    
    df['hub_count'] = (df['is_hub_degree'].astype(int) + 
                       df['is_hub_between'].astype(int) + 
                       df['is_hub_close'].astype(int) + 
                       df['is_hub_eigen'].astype(int))
    
    df['consensus_hub'] = df['hub_count'] >= 2
    
    # Add node annotations
    df['node_type'] = [G.nodes[n].get('node_type', 'unknown') for n in df['node']]
    df['disease_associated'] = [G.nodes[n].get('disease_associated', False) for n in df['node']]
    
    return df

# Example usage:
centrality_results = comprehensive_centrality_analysis(G_integrated, top_n=20)

print("\n🎯 Consensus Hub Genes (high in ≥2 centrality metrics):")
consensus_hubs = centrality_results[centrality_results['consensus_hub'] == True]
print(consensus_hubs[['node', 'degree', 'betweenness', 'closeness', 
                      'hub_count', 'node_type', 'disease_associated']].head(10))

# Output interpretation:
# node      degree  betweenness  closeness  hub_count  node_type  disease_associated
# AMPK      0.145      0.082       0.420          4      protein              True
# INSR      0.138      0.075       0.415          4      protein              True
# IRS1      0.132      0.091       0.408          4      protein              True
# PI3K      0.128      0.068       0.425          3      protein              True
# AKT1      0.125      0.072       0.418          3      protein              True
#
# These are HIGH-CONFIDENCE hub genes (validated by multiple metrics)
# → Priority targets for experimental validation
