# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 7: Spatial and Multi-Modal Network Analysis
# Section: 7.4 Multi-Modal Data Harmonization > 7.4.1 Understanding Batch Effects in Spatial Data > Python Implementation: Detecting Batch Effects
# Source file: section_7_4_multimodal_harmonization.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import pandas as pd
import numpy as np
import scanpy as sc
import matplotlib.pyplot as plt
import seaborn as sns
from scipy.stats import f_oneway, kruskal
import warnings
warnings.filterwarnings('ignore')

def detect_batch_effects(adata, batch_key='batch', n_genes=50):
    """
    Detect and visualize batch effects in spatial transcriptomics data.
    
    Parameters
    ----------
    adata : AnnData
        Spatial data with batch annotations in adata.obs[batch_key]
    batch_key : str
        Column in adata.obs indicating batch
    n_genes : int
        Number of most variable genes to test
    
    Returns
    -------
    batch_report : dict
        Statistics on batch effects
    """
    print("\n=== Batch Effect Detection ===")
    
    batches = adata.obs[batch_key].unique()
    print(f"Number of batches: {len(batches)}")
    for batch in batches:
        n_spots = (adata.obs[batch_key] == batch).sum()
        print(f"  {batch}: {n_spots} spots")
    
    # 1. PCA visualization - spots should cluster by biology, not batch
    print("\n[1] PCA Analysis...")
    if 'X_pca' not in adata.obsm:
        sc.pp.highly_variable_genes(adata, n_top_genes=2000)
        sc.pp.pca(adata, n_comps=50)
    
    # Calculate batch separation in PCA space
    from sklearn.metrics import silhouette_score
    batch_labels = adata.obs[batch_key].values
    batch_silhouette = silhouette_score(adata.obsm['X_pca'][:, :10], batch_labels)
    
    print(f"Batch silhouette score: {batch_silhouette:.3f}")
    print("  Interpretation:")
    print("    > 0.5: Strong batch separation (BAD - remove batch effects)")
    print("    0.2-0.5: Moderate batch separation (CAUTION)")
    print("    < 0.2: Weak batch separation (GOOD)")
    
    # 2. Highly variable genes - check if batches have different HVGs
    print("\n[2] Highly Variable Genes Per Batch...")
    hvg_per_batch = {}
    for batch in batches:
        adata_batch = adata[adata.obs[batch_key] == batch].copy()
        sc.pp.highly_variable_genes(adata_batch, n_top_genes=n_genes)
        hvg_per_batch[batch] = set(adata_batch.var_names[adata_batch.var['highly_variable']])
    
    # Jaccard similarity between HVG sets
    batch_list = list(batches)
    if len(batch_list) >= 2:
        hvg1 = hvg_per_batch[batch_list[0]]
        hvg2 = hvg_per_batch[batch_list[1]]
        jaccard = len(hvg1 & hvg2) / len(hvg1 | hvg2)
        print(f"HVG Jaccard similarity ({batch_list[0]} vs {batch_list[1]}): {jaccard:.3f}")
        print("  Interpretation:")
        print("    > 0.7: Good agreement (similar biology)")
        print("    < 0.5: Poor agreement (batch effect or different biology)")
    
    # 3. Gene-level batch effects (ANOVA/Kruskal-Wallis)
    print("\n[3] Testing Top Genes for Batch Effects...")
    
    if 'highly_variable' not in adata.var.columns:
        sc.pp.highly_variable_genes(adata, n_top_genes=2000)
    
    hvg = adata.var['highly_variable'].values
    test_genes = adata.var_names[hvg][:n_genes]
    
    p_values = []
    for gene in test_genes:
        gene_expr = adata[:, gene].X.toarray().flatten() if hasattr(adata[:, gene].X, 'toarray') else adata[:, gene].X.flatten()
        
        # Group by batch
        groups = [gene_expr[adata.obs[batch_key] == batch] for batch in batches]
        
        # Kruskal-Wallis test (non-parametric)
        stat, p = kruskal(*groups)
        p_values.append(p)
    
    # False Discovery Rate correction
    from statsmodels.stats.multitest import multipletests
    rejected, p_adjusted, _, _ = multipletests(p_values, alpha=0.05, method='fdr_bh')
    
    n_significant = rejected.sum()
    print(f"Genes with significant batch effects: {n_significant}/{n_genes} ({n_significant/n_genes*100:.1f}%)")
    print("  Interpretation:")
    print("    > 50%: Strong batch effects (MUST correct)")
    print("    20-50%: Moderate batch effects (SHOULD correct)")
    print("    < 20%: Weak batch effects (OPTIONAL correction)")
    
    # 4. Library size distribution
    print("\n[4] Library Size Distribution...")
    adata.obs['n_counts'] = adata.X.sum(axis=1).A1 if hasattr(adata.X, 'A1') else adata.X.sum(axis=1)
    
    for batch in batches:
        counts = adata.obs.loc[adata.obs[batch_key] == batch, 'n_counts']
        print(f"  {batch}: median={counts.median():.0f}, mean={counts.mean():.0f}")
    
    # Batch report
    batch_report = {
        'n_batches': len(batches),
        'batch_silhouette': batch_silhouette,
        'hvg_jaccard': jaccard if len(batch_list) >= 2 else None,
        'pct_genes_batch_affected': n_significant / n_genes * 100,
        'recommendation': 'MUST correct' if n_significant/n_genes > 0.5 else 
                         'SHOULD correct' if n_significant/n_genes > 0.2 else 
                         'OPTIONAL'
    }
    
    print(f"\n=== Overall Recommendation: {batch_report['recommendation']} ===")
    
    return batch_report

def visualize_batch_effects(adata, batch_key='batch'):
    """
    Visualize batch effects with multiple diagnostic plots.
    """
    fig, axes = plt.subplots(2, 3, figsize=(18, 10))
    
    # 1. PCA colored by batch
    ax = axes[0, 0]
    sc.pl.pca(adata, color=batch_key, ax=ax, show=False, title='PCA: Colored by Batch')
    
    # 2. UMAP colored by batch
    ax = axes[0, 1]
    if 'X_umap' not in adata.obsm:
        sc.pp.neighbors(adata, n_neighbors=15)
        sc.tl.umap(adata)
    sc.pl.umap(adata, color=batch_key, ax=ax, show=False, title='UMAP: Colored by Batch')
    
    # 3. Library size distribution
    ax = axes[0, 2]
    batches = adata.obs[batch_key].unique()
    for batch in batches:
        counts = adata.obs.loc[adata.obs[batch_key] == batch, 'n_counts']
        ax.hist(np.log10(counts + 1), bins=30, alpha=0.5, label=batch)
    ax.set_xlabel('log10(Total Counts + 1)', fontweight='bold')
    ax.set_ylabel('Frequency', fontweight='bold')
    ax.set_title('Library Size Distribution', fontweight='bold')
    ax.legend()
    
    # 4. Gene detection rate
    ax = axes[1, 0]
    adata.obs['n_genes'] = (adata.X > 0).sum(axis=1).A1 if hasattr(adata.X, 'A1') else (adata.X > 0).sum(axis=1)
    for batch in batches:
        genes = adata.obs.loc[adata.obs[batch_key] == batch, 'n_genes']
        ax.hist(genes, bins=30, alpha=0.5, label=batch)
    ax.set_xlabel('Number of Genes Detected', fontweight='bold')
    ax.set_ylabel('Frequency', fontweight='bold')
    ax.set_title('Gene Detection Rate', fontweight='bold')
    ax.legend()
    
    # 5. Mean expression per batch
    ax = axes[1, 1]
    mean_expr_per_batch = []
    for batch in batches:
        batch_data = adata[adata.obs[batch_key] == batch]
        mean_expr = batch_data.X.mean(axis=0).A1 if hasattr(batch_data.X, 'A1') else batch_data.X.mean(axis=0)
        mean_expr_per_batch.append(mean_expr)
    
    # Correlation heatmap
    from scipy.stats import pearsonr
    corr_matrix = np.zeros((len(batches), len(batches)))
    for i, batch_i in enumerate(batches):
        for j, batch_j in enumerate(batches):
            r, _ = pearsonr(mean_expr_per_batch[i], mean_expr_per_batch[j])
            corr_matrix[i, j] = r
    
    sns.heatmap(corr_matrix, annot=True, fmt='.3f', cmap='RdYlGn', 
                xticklabels=batches, yticklabels=batches, ax=ax, vmin=0.7, vmax=1.0)
    ax.set_title('Mean Expression Correlation', fontweight='bold')
    
    # 6. Variance explained by batch (PCA)
    ax = axes[1, 2]
    if 'X_pca' in adata.obsm:
        # Calculate R² for each PC
        from sklearn.linear_model import LinearRegression
        batch_numeric = pd.factorize(adata.obs[batch_key])[0].reshape(-1, 1)
        r2_scores = []
        for pc in range(min(10, adata.obsm['X_pca'].shape[1])):
            lr = LinearRegression()
            lr.fit(batch_numeric, adata.obsm['X_pca'][:, pc])
            r2 = lr.score(batch_numeric, adata.obsm['X_pca'][:, pc])
            r2_scores.append(r2)
        
        ax.bar(range(1, len(r2_scores)+1), r2_scores, color='steelblue', edgecolor='black')
        ax.set_xlabel('Principal Component', fontweight='bold')
        ax.set_ylabel('R² (Variance Explained by Batch)', fontweight='bold')
        ax.set_title('Batch Effect Strength per PC', fontweight='bold')
        ax.axhline(0.1, color='red', linestyle='--', label='Threshold=0.1')
        ax.legend()
    
    plt.tight_layout()
    plt.show()

print("\n=== Batch Effect Detection ===")
print("Usage:")
print("batch_report = detect_batch_effects(adata, batch_key='batch')")
print("visualize_batch_effects(adata, batch_key='batch')")
