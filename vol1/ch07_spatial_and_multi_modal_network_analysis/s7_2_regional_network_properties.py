# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 7: Spatial and Multi-Modal Network Analysis
# Section: 7.2 Spatial Network Reconstruction > 7.2.4 Niche-Specific Network Construction > Regional Network Properties
# Source file: section_7_2_spatial_network_reconstruction.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import pandas as pd
import matplotlib.pyplot as plt

def analyze_regional_networks(adata, comm_network, domain_col='spatial_domain'):
    """
    Analyze network properties separately for each spatial domain.
    
    Parameters
    ----------
    adata : AnnData
        Spatial data with domain annotations
    comm_network : DataFrame
        Communication network
    domain_col : str
        Spatial domain column
    
    Returns
    -------
    regional_stats : DataFrame
        Network statistics per domain
    """
    # Map cell types to spatial domains
    # (Simplified: assumes one-to-one mapping for demonstration)
    
    domains = adata.obs[domain_col].unique()
    regional_stats_list = []
    
    for domain in domains:
        # Spots in this domain
        domain_mask = adata.obs[domain_col] == domain
        domain_spots = adata.obs_names[domain_mask]
        
        # Get cell types in this domain
        domain_cell_types = adata.obs.loc[domain_mask, 'cell_type'].unique()
        
        # Filter communication network to this domain
        domain_comm = comm_network[
            comm_network['sender_type'].isin(domain_cell_types) & 
            comm_network['receiver_type'].isin(domain_cell_types)
        ]
        
        # Network statistics
        n_interactions = len(domain_comm)
        total_strength = domain_comm['strength'].sum()
        avg_strength = domain_comm['strength'].mean() if n_interactions > 0 else 0
        n_pathways = domain_comm['pathway'].nunique()
        
        regional_stats_list.append({
            'domain': domain,
            'n_spots': domain_mask.sum(),
            'n_cell_types': len(domain_cell_types),
            'n_interactions': n_interactions,
            'total_strength': total_strength,
            'avg_strength': avg_strength,
            'n_pathways': n_pathways
        })
    
    regional_stats = pd.DataFrame(regional_stats_list)
    
    print("\n=== Regional Network Properties ===")
    print(regional_stats.to_string(index=False))
    
    # Visualize
    fig, axes = plt.subplots(1, 3, figsize=(15, 4))
    
    # 1. Number of interactions per domain
    ax = axes[0]
    ax.bar(regional_stats['domain'], regional_stats['n_interactions'], color='steelblue')
    ax.set_title('Interactions per Domain', fontweight='bold')
    ax.set_xlabel('Spatial Domain', fontweight='bold')
    ax.set_ylabel('Number of L-R Interactions', fontweight='bold')
    ax.tick_params(axis='x', rotation=45)
    
    # 2. Average communication strength
    ax = axes[1]
    ax.bar(regional_stats['domain'], regional_stats['avg_strength'], color='coral')
    ax.set_title('Average Communication Strength', fontweight='bold')
    ax.set_xlabel('Spatial Domain', fontweight='bold')
    ax.set_ylabel('Avg Strength', fontweight='bold')
    ax.tick_params(axis='x', rotation=45)
    
    # 3. Pathway diversity
    ax = axes[2]
    ax.bar(regional_stats['domain'], regional_stats['n_pathways'], color='mediumseagreen')
    ax.set_title('Pathway Diversity', fontweight='bold')
    ax.set_xlabel('Spatial Domain', fontweight='bold')
    ax.set_ylabel('Number of Pathways', fontweight='bold')
    ax.tick_params(axis='x', rotation=45)
    
    plt.tight_layout()
    plt.show()
    
    return regional_stats

print("\n=== Regional Network Analysis ===")
print("Usage: regional_stats = analyze_regional_networks(adata, comm_network)")
