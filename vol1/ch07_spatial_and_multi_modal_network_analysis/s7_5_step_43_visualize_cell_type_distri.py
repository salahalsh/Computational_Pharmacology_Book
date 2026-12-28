# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 7: Spatial and Multi-Modal Network Analysis
# Section: 7.5 Practical Tutorial: Building Spatial Networks from Visium Data > Part 4: Cell Type Deconvolution (30 minutes) > Step 4.3: Visualize Cell Type Distributions
# Source file: section_7_5_practical_tutorial.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import squidpy as sq

import numpy as np
import matplotlib.pyplot as plt

def visualize_cell_types(adata, cell_type_markers):
    """
    Visualize cell type distributions spatially.
    """
    print("\n📊 Visualizing cell type distributions...")
    
    n_cell_types = len(cell_type_markers)
    n_cols = 3
    n_rows = int(np.ceil(n_cell_types / n_cols))
    
    fig, axes = plt.subplots(n_rows, n_cols, figsize=(18, 5*n_rows))
    axes = axes.flatten() if n_rows > 1 else [axes] if n_cols == 1 else axes
    
    for idx, cell_type in enumerate(cell_type_markers.keys()):
        ax = axes[idx]
        
        score_col = f'{cell_type}_score'
        
        if score_col in adata.obs:
            sq.pl.spatial_scatter(
                adata, 
                color=score_col, 
                size=1.5, 
                ax=ax, 
                show=False,
                cmap='viridis'
            )
            ax.set_title(f'{cell_type} Score', fontweight='bold', fontsize=12)
        else:
            ax.axis('off')
    
    # Hide unused subplots
    for idx in range(len(cell_type_markers), len(axes)):
        axes[idx].axis('off')
    
    plt.tight_layout()
    plt.show()
    
    print("✓ Visualization complete!")

# Visualize cell types
visualize_cell_types(adata, cell_type_markers)
