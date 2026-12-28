# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 7: Spatial and Multi-Modal Network Analysis
# Section: 7.2 Spatial Network Reconstruction > 7.2.2 Tissue Microenvironment Mapping > Spatial Domain Identification
# Source file: section_7_2_spatial_network_reconstruction.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import squidpy as sq
import scanpy as sc

import pandas as pd
import matplotlib.pyplot as plt

def identify_spatial_domains(adata, n_domains=5, method='leiden', resolution=0.5):
    """
    Identify spatial domains (tissue regions with distinct molecular profiles).
    
    Parameters
    ----------
    adata : AnnData
        Preprocessed spatial data (normalized, highly variable genes selected)
    n_domains : int
        Expected number of domains
    method : str
        'leiden', 'louvain', or 'kmeans'
    resolution : float
        Resolution parameter for graph-based methods
    
    Returns
    -------
    adata : AnnData
        With adata.obs['spatial_domain'] added
    """
    # Build spatial neighbor graph
    sq.gr.spatial_neighbors(adata, coord_type='generic', n_neighs=6)
    
    # PCA for dimensionality reduction
    sc.tl.pca(adata, n_comps=50)
    
    # Clustering
    if method == 'leiden':
        sc.tl.leiden(adata, resolution=resolution, key_added='spatial_domain')
    elif method == 'louvain':
        sc.tl.louvain(adata, resolution=resolution, key_added='spatial_domain')
    elif method == 'kmeans':
        from sklearn.cluster import KMeans
        kmeans = KMeans(n_clusters=n_domains, random_state=42)
        adata.obs['spatial_domain'] = kmeans.fit_predict(adata.obsm['X_pca'][:, :20])
        adata.obs['spatial_domain'] = adata.obs['spatial_domain'].astype('category')
    else:
        raise ValueError(f"Unknown method: {method}")
    
    n_detected = adata.obs['spatial_domain'].nunique()
    print(f"Detected {n_detected} spatial domains using {method}")
    print("\nDomain sizes:")
    print(adata.obs['spatial_domain'].value_counts().sort_index())
    
    return adata

def visualize_spatial_domains(adata, figsize=(15, 5)):
    """
    Visualize spatial domains overlaid on tissue.
    """
    fig, axes = plt.subplots(1, 3, figsize=figsize)
    
    # 1. Spatial map of domains
    sc.pl.spatial(adata, color='spatial_domain', spot_size=50,
                 title='Spatial Domains', ax=axes[0], show=False,
                 frameon=False, legend_loc='right margin')
    
    # 2. UMAP colored by domain
    sc.pl.umap(adata, color='spatial_domain', title='UMAP: Spatial Domains',
              ax=axes[1], show=False, frameon=False)
    
    # 3. Domain composition (if cell types available)
    if 'cell_type' in adata.obs.columns:
        domain_composition = pd.crosstab(adata.obs['spatial_domain'], 
                                        adata.obs['cell_type'], 
                                        normalize='index') * 100
        
        domain_composition.plot(kind='bar', stacked=True, ax=axes[2], 
                              colormap='tab20', legend=True)
        axes[2].set_title('Domain Composition (%)', fontweight='bold')
        axes[2].set_xlabel('Spatial Domain', fontweight='bold')
        axes[2].set_ylabel('Cell Type Percentage', fontweight='bold')
        axes[2].legend(bbox_to_anchor=(1.05, 1), loc='upper left', fontsize=8)
    else:
        axes[2].axis('off')
    
    plt.tight_layout()
    plt.show()

print("\n=== Spatial Domain Identification ===")
print("Workflow:")
print("1. identify_spatial_domains(adata, n_domains=5)")
print("2. visualize_spatial_domains(adata)")
