# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 7: Spatial and Multi-Modal Network Analysis
# Section: 7.3 Integrating Spatial with Bulk and Single-Cell Data > 7.3.2 Annotation Transfer from Single-Cell to Spatial > Label Transfer Strategies
# Source file: section_7_3_integrating_spatial_singlecell.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import scanpy as sc

import pandas as pd
import matplotlib.pyplot as plt

from sklearn.neighbors import KNeighborsClassifier
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler

def transfer_labels_knn(adata_spatial, adata_sc, cell_type_col='cell_type',
                       n_neighbors=15, use_hvg=True, n_pcs=30):
    """
    Transfer cell type labels from scRNA-seq to spatial data using k-NN classifier.
    
    Parameters
    ----------
    adata_spatial : AnnData
        Spatial data (target for annotation)
    adata_sc : AnnData
        Single-cell data (source with annotations)
    cell_type_col : str
        Column in adata_sc.obs with cell type labels
    n_neighbors : int
        Number of neighbors for k-NN classification
    use_hvg : bool
        Use highly variable genes for transfer
    n_pcs : int
        Number of principal components for dimensionality reduction
    
    Returns
    -------
    adata_spatial : AnnData
        With transferred labels in adata_spatial.obs['transferred_labels']
    """
    # Find shared genes
    spatial_genes = set(adata_spatial.var_names)
    sc_genes = set(adata_sc.var_names)
    shared_genes = list(spatial_genes & sc_genes)
    
    print(f"\n=== Label Transfer Setup ===")
    print(f"Shared genes: {len(shared_genes)}")
    
    if len(shared_genes) < 100:
        raise ValueError("Too few shared genes for reliable transfer!")
    
    # Use highly variable genes
    if use_hvg:
        if 'highly_variable' not in adata_sc.var.columns:
            sc.pp.highly_variable_genes(adata_sc, n_top_genes=2000)
        hvg = adata_sc.var['highly_variable'].values
        hvg_genes = adata_sc.var_names[hvg]
        shared_genes = list(set(shared_genes) & set(hvg_genes))
        print(f"Using {len(shared_genes)} highly variable shared genes")
    
    # Extract expression matrices (shared genes)
    X_sc = adata_sc[:, shared_genes].X.toarray() if hasattr(adata_sc[:, shared_genes].X, 'toarray') else adata_sc[:, shared_genes].X
    X_spatial = adata_spatial[:, shared_genes].X.toarray() if hasattr(adata_spatial[:, shared_genes].X, 'toarray') else adata_spatial[:, shared_genes].X
    
    # Standardize
    scaler = StandardScaler()
    X_sc_scaled = scaler.fit_transform(X_sc)
    X_spatial_scaled = scaler.transform(X_spatial)
    
    # PCA for dimensionality reduction
    print(f"\nReducing to {n_pcs} principal components...")
    pca = PCA(n_components=n_pcs, random_state=42)
    X_sc_pca = pca.fit_transform(X_sc_scaled)
    X_spatial_pca = pca.transform(X_spatial_scaled)
    
    explained_var = pca.explained_variance_ratio_.sum()
    print(f"PCs explain {explained_var*100:.1f}% of variance")
    
    # Train k-NN classifier on scRNA-seq
    print(f"\nTraining k-NN classifier (k={n_neighbors})...")
    y_sc = adata_sc.obs[cell_type_col].values
    
    knn = KNeighborsClassifier(n_neighbors=n_neighbors, weights='distance')
    knn.fit(X_sc_pca, y_sc)
    
    # Predict labels for spatial data
    print("Predicting labels for spatial spots...")
    y_spatial_pred = knn.predict(X_spatial_pca)
    y_spatial_proba = knn.predict_proba(X_spatial_pca)
    
    # Add to spatial adata
    adata_spatial.obs['transferred_labels'] = y_spatial_pred
    adata_spatial.obs['transfer_confidence'] = y_spatial_proba.max(axis=1)
    
    # Summary
    print("\n=== Transfer Complete ===")
    print(f"Transferred {len(set(y_spatial_pred))} cell types to spatial data")
    print("\nLabel distribution:")
    print(pd.Series(y_spatial_pred).value_counts())
    print(f"\nMean confidence: {y_spatial_proba.max(axis=1).mean():.3f}")
    print(f"Min confidence: {y_spatial_proba.max(axis=1).min():.3f}")
    
    return adata_spatial

def visualize_transferred_labels(adata_spatial, figsize=(15, 5)):
    """
    Visualize transferred cell type labels and confidence scores.
    """
    fig, axes = plt.subplots(1, 3, figsize=figsize)
    
    # 1. Spatial map of transferred labels
    sc.pl.spatial(adata_spatial, color='transferred_labels', spot_size=50,
                 title='Transferred Cell Types', ax=axes[0], show=False,
                 frameon=False, legend_loc='right margin')
    
    # 2. Transfer confidence spatial map
    sc.pl.spatial(adata_spatial, color='transfer_confidence', cmap='RdYlGn',
                 spot_size=50, title='Transfer Confidence', ax=axes[1],
                 show=False, frameon=False, vmin=0.3, vmax=1.0)
    
    # 3. Confidence distribution
    ax = axes[2]
    adata_spatial.obs['transfer_confidence'].hist(bins=30, ax=ax, edgecolor='black')
    ax.set_xlabel('Transfer Confidence', fontweight='bold')
    ax.set_ylabel('Number of Spots', fontweight='bold')
    ax.set_title('Confidence Distribution', fontweight='bold')
    ax.axvline(0.5, color='red', linestyle='--', label='Threshold=0.5')
    ax.legend()
    
    plt.tight_layout()
    plt.show()
    
    # Confidence statistics
    print("\n=== Transfer Confidence ===")
    print(f"High confidence (>0.7): {(adata_spatial.obs['transfer_confidence'] > 0.7).sum()} spots")
    print(f"Medium confidence (0.5-0.7): {((adata_spatial.obs['transfer_confidence'] > 0.5) & (adata_spatial.obs['transfer_confidence'] <= 0.7)).sum()} spots")
    print(f"Low confidence (<0.5): {(adata_spatial.obs['transfer_confidence'] < 0.5).sum()} spots")

print("\n=== Annotation Transfer Workflow ===")
print("Usage:")
print("adata_spatial = transfer_labels_knn(adata_spatial, adata_sc, cell_type_col='cell_type')")
print("visualize_transferred_labels(adata_spatial)")
