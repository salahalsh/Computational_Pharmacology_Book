# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 7: Spatial and Multi-Modal Network Analysis
# Section: 7.5 Practical Tutorial: Building Spatial Networks from Visium Data > Part 2: Quality Control & Preprocessing (20 minutes) > Step 2.2: Visualize QC Metrics Spatially
# Source file: section_7_5_practical_tutorial.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import squidpy as sq

import matplotlib.pyplot as plt

def visualize_qc(adata):
    """
    Visualize QC metrics in spatial context.
    
    Why spatial visualization?
    - Technical artifacts often have spatial patterns
    - Can identify tissue regions with poor quality
    - Helps decide filtering thresholds
    """
    fig, axes = plt.subplots(2, 3, figsize=(18, 10))
    
    # Row 1: Spatial QC metrics
    metrics = ['total_counts', 'n_genes_by_counts', 'pct_counts_mt']
    titles = ['Total UMI Counts', 'Genes Detected', 'Mitochondrial %']
    
    for idx, (metric, title) in enumerate(zip(metrics, titles)):
        ax = axes[0, idx]
        sq.pl.spatial_scatter(
            adata, 
            color=metric, 
            size=1.5, 
            ax=ax, 
            show=False,
            colorbar_loc='right'
        )
        ax.set_title(title, fontweight='bold', fontsize=12)
    
    # Row 2: Distributions
    for idx, (metric, title) in enumerate(zip(metrics, titles)):
        ax = axes[1, idx]
        adata.obs[metric].hist(bins=50, ax=ax, edgecolor='black', alpha=0.7)
        ax.set_xlabel(title, fontweight='bold')
        ax.set_ylabel('Number of Spots', fontweight='bold')
        ax.axvline(adata.obs[metric].median(), color='red', linestyle='--', 
                  linewidth=2, label=f'Median = {adata.obs[metric].median():.1f}')
        ax.legend()
        ax.grid(alpha=0.3)
    
    plt.tight_layout()
    plt.show()

# Visualize QC
visualize_qc(adata)
