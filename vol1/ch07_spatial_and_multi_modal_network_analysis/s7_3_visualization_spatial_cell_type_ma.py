# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 7: Spatial and Multi-Modal Network Analysis
# Section: 7.3 Integrating Spatial with Bulk and Single-Cell Data > 7.3.1 Cell Type Deconvolution Methods > Visualization: Spatial Cell Type Maps
# Source file: section_7_3_integrating_spatial_singlecell.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import scanpy as sc
from scipy.stats import pearsonr

import numpy as np
import matplotlib.pyplot as plt

def visualize_cell_type_proportions(adata_spatial, proportions, figsize=(18, 12)):
    """
    Visualize deconvolved cell type proportions spatially.
    
    Parameters
    ----------
    adata_spatial : AnnData
        Spatial data with spatial coordinates
    proportions : DataFrame
        Cell type proportions (spots × cell_types) from deconvolve_spots_nnls()
    """
    # Add proportions to adata.obs
    for cell_type in proportions.columns:
        adata_spatial.obs[f'prop_{cell_type}'] = proportions[cell_type].values
    
    n_cell_types = len(proportions.columns)
    n_cols = 3
    n_rows = int(np.ceil(n_cell_types / n_cols))
    
    fig, axes = plt.subplots(n_rows, n_cols, figsize=figsize)
    axes = axes.flatten()
    
    for idx, cell_type in enumerate(proportions.columns):
        ax = axes[idx]
        
        # Spatial map colored by proportion
        sc.pl.spatial(
            adata_spatial,
            color=f'prop_{cell_type}',
            cmap='viridis',
            spot_size=50,
            ax=ax,
            show=False,
            frameon=False,
            title=f'{cell_type}',
            vmin=0,
            vmax=proportions[cell_type].max()
        )
    
    # Hide unused subplots
    for idx in range(n_cell_types, len(axes)):
        axes[idx].axis('off')
    
    plt.tight_layout()
    plt.show()
    
    # Summary statistics
    print("\n=== Cell Type Distribution Summary ===")
    print("\nMean proportions per cell type:")
    print(proportions.mean().sort_values(ascending=False).round(3))
    
    print("\nMedian proportions per cell type:")
    print(proportions.median().sort_values(ascending=False).round(3))
    
    # Dominant cell type per spot
    dominant_type = proportions.idxmax(axis=1)
    print("\nDominant cell type per spot:")
    print(dominant_type.value_counts())

def visualize_colocalization(adata_spatial, proportions, cell_type1, cell_type2):
    """
    Visualize co-localization of two cell types.
    """
    fig, axes = plt.subplots(1, 3, figsize=(18, 5))
    
    # 1. Cell type 1
    sc.pl.spatial(adata_spatial, color=f'prop_{cell_type1}', cmap='Reds',
                 spot_size=50, ax=axes[0], show=False, title=cell_type1)
    
    # 2. Cell type 2
    sc.pl.spatial(adata_spatial, color=f'prop_{cell_type2}', cmap='Blues',
                 spot_size=50, ax=axes[1], show=False, title=cell_type2)
    
    # 3. Scatter plot: correlation
    ax = axes[2]
    ax.scatter(proportions[cell_type1], proportions[cell_type2], alpha=0.5, s=10)
    
    # Calculate correlation
    r, p = pearsonr(proportions[cell_type1], proportions[cell_type2])
    ax.set_xlabel(f'{cell_type1} proportion', fontweight='bold')
    ax.set_ylabel(f'{cell_type2} proportion', fontweight='bold')
    ax.set_title(f'Co-localization\nPearson r = {r:.3f}, p = {p:.2e}', fontweight='bold')
    ax.grid(alpha=0.3)
    
    plt.tight_layout()
    plt.show()
    
    print(f"\nCo-localization analysis: {cell_type1} vs {cell_type2}")
    print(f"Pearson correlation: r = {r:.3f}, p = {p:.2e}")
    if r > 0.3:
        print("→ Strong positive co-localization (tend to be in same spots)")
    elif r < -0.3:
        print("→ Strong negative co-localization (tend to be in different spots)")
    else:
        print("→ Weak/no co-localization")

print("\n=== Visualization ===")
print("Usage:")
print("visualize_cell_type_proportions(adata_spatial, proportions)")
print("visualize_colocalization(adata_spatial, proportions, 'Tumor', 'T_cell')")
