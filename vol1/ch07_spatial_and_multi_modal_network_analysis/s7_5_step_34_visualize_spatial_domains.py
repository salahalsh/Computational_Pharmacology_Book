# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 7: Spatial and Multi-Modal Network Analysis
# Section: 7.5 Practical Tutorial: Building Spatial Networks from Visium Data > Part 3: Identify Spatial Domains (30 minutes) > Step 3.4: Visualize Spatial Domains
# Source file: section_7_5_practical_tutorial.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import squidpy as sq
import scanpy as sc

import matplotlib.pyplot as plt

def visualize_spatial_domains(adata):
    """
    Visualize identified spatial domains.
    """
    print("\n📊 Visualizing spatial domains...")
    
    fig, axes = plt.subplots(1, 3, figsize=(18, 5))
    
    # 1. Spatial domains on tissue
    ax = axes[0]
    sq.pl.spatial_scatter(
        adata, 
        color='spatial_domain', 
        size=1.5, 
        ax=ax, 
        show=False,
        legend_loc='right margin'
    )
    ax.set_title('Spatial Domains', fontweight='bold', fontsize=14)
    
    # 2. Domain sizes
    ax = axes[1]
    domain_counts = adata.obs['spatial_domain'].value_counts().sort_index()
    ax.bar(range(len(domain_counts)), domain_counts.values, 
           color='steelblue', edgecolor='black')
    ax.set_xlabel('Domain', fontweight='bold')
    ax.set_ylabel('Number of Spots', fontweight='bold')
    ax.set_title('Domain Sizes', fontweight='bold', fontsize=14)
    ax.set_xticks(range(len(domain_counts)))
    ax.set_xticklabels(domain_counts.index)
    ax.grid(axis='y', alpha=0.3)
    
    # 3. UMAP colored by domain (if desired)
    ax = axes[2]
    # Compute UMAP for visualization
    sc.pp.neighbors(adata, n_neighbors=15, use_rep='X_pca' if 'X_pca' in adata.obsm else None)
    sc.tl.umap(adata)
    sc.pl.umap(adata, color='spatial_domain', ax=ax, show=False, 
               legend_loc='right margin')
    ax.set_title('UMAP (colored by domain)', fontweight='bold', fontsize=14)
    
    plt.tight_layout()
    plt.show()
    
    print("✓ Visualization complete!")

# Visualize domains
visualize_spatial_domains(adata)
