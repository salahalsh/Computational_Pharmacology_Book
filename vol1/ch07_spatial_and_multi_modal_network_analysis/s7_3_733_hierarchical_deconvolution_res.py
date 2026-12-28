# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 7: Spatial and Multi-Modal Network Analysis
# Section: 7.3 Integrating Spatial with Bulk and Single-Cell Data > 7.3.3 Hierarchical Deconvolution: Resolving Subtypes
# Source file: section_7_3_integrating_spatial_singlecell.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import scanpy as sc

import matplotlib.pyplot as plt

def hierarchical_deconvolution(adata_spatial, adata_sc, hierarchy_col='cell_type_hierarchy',
                              levels=['level1', 'level2', 'level3']):
    """
    Perform hierarchical deconvolution across multiple levels of cell type granularity.
    
    Parameters
    ----------
    adata_spatial : AnnData
        Spatial data
    adata_sc : AnnData
        Single-cell reference with hierarchical annotations
        adata_sc.obs must have columns: 'level1', 'level2', 'level3'
    hierarchy_col : str
        Base name for hierarchy columns
    levels : list
        List of hierarchy levels to deconvolve
    
    Returns
    -------
    hierarchical_proportions : dict
        Dict of {level: proportions_df} for each hierarchy level
    """
    hierarchical_proportions = {}
    
    for level in levels:
        print(f"\n{'='*60}")
        print(f"Deconvolving at {level}")
        print('='*60)
        
        # Build reference for this level
        reference = build_reference_profiles(adata_sc, cell_type_col=level, min_cells=10)
        
        # Deconvolve
        proportions = deconvolve_spots_nnls(adata_spatial, reference, use_hvg=True, n_hvg=2000)
        
        hierarchical_proportions[level] = proportions
        
        # Add to adata
        for cell_type in proportions.columns:
            adata_spatial.obs[f'{level}_{cell_type}'] = proportions[cell_type].values
    
    print("\n" + "="*60)
    print("HIERARCHICAL DECONVOLUTION COMPLETE")
    print("="*60)
    
    return hierarchical_proportions

def visualize_hierarchy(adata_spatial, hierarchical_proportions, 
                       parent_type='Immune', child_level='level2'):
    """
    Visualize refinement from parent cell type to child subtypes.
    
    Example: Immune (level1) → T_cell, B_cell, Macrophage (level2)
    """
    # Get child types belonging to parent
    # (Requires mapping stored in adata_sc metadata)
    
    print("\n=== Hierarchical Visualization ===")
    print(f"Showing refinement of '{parent_type}' into subtypes at {child_level}")
    
    # Example implementation (simplified)
    # In practice, need parent-child mapping from scRNA-seq hierarchy
    child_proportions = hierarchical_proportions[child_level]
    
    fig, axes = plt.subplots(1, len(child_proportions.columns)+1, figsize=(20, 4))
    
    # Parent spatial map
    ax = axes[0]
    sc.pl.spatial(adata_spatial, color=f'level1_{parent_type}', cmap='Reds',
                 spot_size=50, ax=ax, show=False, title=f'{parent_type} (Parent)')
    
    # Child spatial maps
    for idx, child_type in enumerate(child_proportions.columns):
        ax = axes[idx+1]
        sc.pl.spatial(adata_spatial, color=f'{child_level}_{child_type}', cmap='viridis',
                     spot_size=50, ax=ax, show=False, title=child_type)
    
    plt.tight_layout()
    plt.show()

print("\n=== Hierarchical Deconvolution ===")
print("Requires scRNA-seq with hierarchical annotations:")
print("  adata_sc.obs['level1'] = ['Immune', 'Tumor', 'Stromal', ...]")
print("  adata_sc.obs['level2'] = ['T_cell', 'B_cell', 'Macrophage', 'Tumor_A', ...]")
print("  adata_sc.obs['level3'] = ['CD4_T', 'CD8_T', 'Regulatory_T', ...]")
print("\nUsage:")
print("hier_props = hierarchical_deconvolution(adata_spatial, adata_sc, levels=['level1', 'level2', 'level3'])")
