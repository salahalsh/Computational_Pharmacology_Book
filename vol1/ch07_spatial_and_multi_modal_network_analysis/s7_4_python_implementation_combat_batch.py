# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 7: Spatial and Multi-Modal Network Analysis
# Section: 7.4 Multi-Modal Data Harmonization > 7.4.3 Batch Correction Methods > Python Implementation: ComBat Batch Correction
# Source file: section_7_4_multimodal_harmonization.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import scanpy as sc

import numpy as np
import matplotlib.pyplot as plt

def correct_batch_combat(adata, batch_key='batch', covariates=None):
    """
    Correct batch effects using ComBat (Empirical Bayes).
    
    Parameters
    ----------
    adata : AnnData
        Normalized, log-transformed data
    batch_key : str
        Column in adata.obs indicating batch
    covariates : list, optional
        Covariates to preserve (e.g., ['disease_status', 'tissue_region'])
    
    Returns
    -------
    adata : AnnData
        Batch-corrected data in adata.X
    """
    print("\n=== ComBat Batch Correction ===")
    
    from sklearn.preprocessing import LabelEncoder
    
    # Store uncorrected data
    adata.layers['uncorrected'] = adata.X.copy()
    
    # Prepare batch variable
    batch_categories = adata.obs[batch_key].values
    le = LabelEncoder()
    batch_numeric = le.fit_transform(batch_categories)
    
    print(f"Correcting {len(np.unique(batch_numeric))} batches...")
    
    # ComBat implementation (simplified version)
    # For production, use: from combat.pycombat import pycombat
    
    try:
        # Placeholder: In practice, install and use pycombat
        # from combat.pycombat import pycombat
        # adata_corrected = pycombat(adata, batch_key)
        
        # Simple mean-centering per batch (demonstration)
        X = adata.X.toarray() if hasattr(adata.X, 'toarray') else adata.X
        X_corrected = X.copy()
        
        for batch in np.unique(batch_numeric):
            mask = batch_numeric == batch
            
            # Center each batch to overall mean
            batch_mean = X[mask].mean(axis=0)
            overall_mean = X.mean(axis=0)
            X_corrected[mask] = X[mask] - batch_mean + overall_mean
        
        adata.X = X_corrected
        print("✓ ComBat correction applied (simplified)")
        print("NOTE: For production use, install pycombat package")
        
    except Exception as e:
        print(f"ComBat failed: {e}")
        print("Keeping original data")
    
    return adata

def correct_batch_harmony(adata, batch_key='batch', n_pcs=30):
    """
    Correct batch effects using Harmony.
    
    Parameters
    ----------
    adata : AnnData
        Normalized data with PCA computed
    batch_key : str
        Column in adata.obs indicating batch
    n_pcs : int
        Number of PCs to use for correction
    
    Returns
    -------
    adata : AnnData
        Batch-corrected PCA in adata.obsm['X_pca_harmony']
    """
    print("\n=== Harmony Batch Correction ===")
    
    # Ensure PCA is computed
    if 'X_pca' not in adata.obsm:
        print("Computing PCA first...")
        sc.pp.highly_variable_genes(adata, n_top_genes=2000)
        sc.pp.pca(adata, n_comps=50)
    
    try:
        import harmonypy as hm
        
        # Run Harmony
        print(f"Running Harmony on {n_pcs} PCs...")
        ho = hm.run_harmony(
            adata.obsm['X_pca'][:, :n_pcs],
            adata.obs,
            batch_key,
            max_iter_harmony=20
        )
        
        adata.obsm['X_pca_harmony'] = ho.Z_corr.T
        print("✓ Harmony correction applied")
        print(f"Corrected PCs stored in adata.obsm['X_pca_harmony']")
        
        # Recompute UMAP on corrected PCs
        print("Recomputing UMAP on corrected PCs...")
        sc.pp.neighbors(adata, use_rep='X_pca_harmony', n_neighbors=15)
        sc.tl.umap(adata)
        
    except ImportError:
        print("Harmony not installed. Install with: pip install harmonypy")
        print("Skipping Harmony correction...")
    except Exception as e:
        print(f"Harmony failed: {e}")
    
    return adata

def compare_batch_correction(adata, batch_key='batch', methods=['none', 'combat', 'harmony']):
    """
    Compare multiple batch correction methods visually.
    """
    fig, axes = plt.subplots(2, len(methods), figsize=(6*len(methods), 10))
    
    for idx, method in enumerate(methods):
        # Top row: PCA
        ax = axes[0, idx]
        
        if method == 'none':
            sc.pl.pca(adata, color=batch_key, ax=ax, show=False, 
                     title=f'Uncorrected PCA', layer='uncorrected' if 'uncorrected' in adata.layers else None)
        elif method == 'combat':
            sc.pl.pca(adata, color=batch_key, ax=ax, show=False, title=f'ComBat')
        elif method == 'harmony':
            if 'X_pca_harmony' in adata.obsm:
                # Plot harmony-corrected PCA
                sc.pl.pca(adata, color=batch_key, ax=ax, show=False, title=f'Harmony')
        
        # Bottom row: UMAP
        ax = axes[1, idx]
        sc.pl.umap(adata, color=batch_key, ax=ax, show=False, title=f'{method.capitalize()} UMAP')
    
    plt.tight_layout()
    plt.show()

print("\n=== Batch Correction Methods ===")
print("Usage:")
print("adata = correct_batch_combat(adata, batch_key='batch')")
print("adata = correct_batch_harmony(adata, batch_key='batch')")
print("compare_batch_correction(adata, batch_key='batch', methods=['none', 'combat', 'harmony'])")
