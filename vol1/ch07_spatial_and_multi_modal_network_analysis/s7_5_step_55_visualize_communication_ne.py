# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 7: Spatial and Multi-Modal Network Analysis
# Section: 7.5 Practical Tutorial: Building Spatial Networks from Visium Data > Part 5: Infer Cell-Cell Communication Networks (45 minutes) > Step 5.5: Visualize Communication Networks
# Source file: section_7_5_practical_tutorial.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import squidpy as sq

import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns

def visualize_ccc_network(domain_ccc, adata, ccc_results):
    """
    Visualize cell-cell communication network.
    """
    print("\n📊 Visualizing CCC network...")
    
    if domain_ccc is None or len(domain_ccc) == 0:
        print("  ⚠️  No CCC data to visualize")
        return
    
    fig, axes = plt.subplots(1, 3, figsize=(18, 5))
    
    # 1. Network diagram (chord-style)
    ax = axes[0]
    
    # Get top interactions
    top_ccc = domain_ccc.nlargest(20, 'strength')
    
    # Create adjacency matrix
    domains = sorted(adata.obs['spatial_domain'].unique())
    n_domains = len(domains)
    
    adj_matrix = np.zeros((n_domains, n_domains))
    
    for _, row in top_ccc.iterrows():
        sender_idx = domains.index(row['sender_domain'])
        receiver_idx = domains.index(row['receiver_domain'])
        adj_matrix[sender_idx, receiver_idx] += row['strength']
    
    # Plot heatmap
    sns.heatmap(adj_matrix, xticklabels=domains, yticklabels=domains, 
                cmap='Reds', ax=ax, cbar_kws={'label': 'Communication Strength'})
    ax.set_xlabel('Receiver Domain', fontweight='bold')
    ax.set_ylabel('Sender Domain', fontweight='bold')
    ax.set_title('Domain-to-Domain Communication', fontweight='bold', fontsize=14)
    
    # 2. Top pathways
    ax = axes[1]
    
    pathway_strength = domain_ccc.groupby('pathway')['strength'].sum().sort_values(ascending=False)
    
    ax.barh(range(len(pathway_strength)), pathway_strength.values, color='steelblue', edgecolor='black')
    ax.set_yticks(range(len(pathway_strength)))
    ax.set_yticklabels(pathway_strength.index)
    ax.set_xlabel('Total Communication Strength', fontweight='bold')
    ax.set_title('Communication by Pathway', fontweight='bold', fontsize=14)
    ax.invert_yaxis()
    ax.grid(axis='x', alpha=0.3)
    
    # 3. Spatial localization of top pathway
    ax = axes[2]
    
    top_pathway = pathway_strength.index[0]
    
    # Calculate pathway activity per spot
    pathway_interactions = ccc_results[ccc_results['pathway'] == top_pathway]
    
    spot_activity = np.zeros(adata.n_obs)
    for _, row in pathway_interactions.iterrows():
        spot_activity[row['sender_spot']] += row['strength']
        spot_activity[row['receiver_spot']] += row['strength']
    
    adata.obs['pathway_activity'] = spot_activity
    
    sq.pl.spatial_scatter(
        adata, 
        color='pathway_activity', 
        size=1.5, 
        ax=ax, 
        show=False,
        cmap='hot'
    )
    ax.set_title(f'{top_pathway} Pathway Activity', fontweight='bold', fontsize=14)
    
    plt.tight_layout()
    plt.show()
    
    print("✓ Visualization complete!")

# Visualize network
visualize_ccc_network(domain_ccc, adata, ccc_results)
