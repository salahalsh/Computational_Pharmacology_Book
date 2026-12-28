# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 7: Spatial and Multi-Modal Network Analysis
# Section: 7.3 Integrating Spatial with Bulk and Single-Cell Data > 7.3.4 Integration with Bulk RNA-Seq
# Source file: section_7_3_integrating_spatial_singlecell.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

from scipy.stats import pearsonr

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

def create_pseudobulk(adata_spatial, group_col=None):
    """
    Aggregate spatial spots to create pseudo-bulk expression profile.
    
    Parameters
    ----------
    adata_spatial : AnnData
        Spatial data
    group_col : str, optional
        Column for grouping (e.g., 'tissue_region'). If None, aggregate all spots.
    
    Returns
    -------
    pseudobulk : DataFrame
        Pseudo-bulk expression (genes × samples)
    """
    if group_col is None:
        # Aggregate all spots into single pseudo-bulk
        pseudobulk = adata_spatial.to_df().sum(axis=0).to_frame('pseudobulk')
    else:
        # Aggregate by groups
        groups = adata_spatial.obs[group_col].unique()
        pseudobulk_list = []
        
        for group in groups:
            mask = adata_spatial.obs[group_col] == group
            group_expr = adata_spatial[mask].to_df().sum(axis=0)
            pseudobulk_list.append(group_expr)
        
        pseudobulk = pd.DataFrame(pseudobulk_list, index=groups).T
    
    print(f"Pseudo-bulk profile: {pseudobulk.shape[0]} genes × {pseudobulk.shape[1]} samples")
    
    return pseudobulk

def compare_with_bulk(pseudobulk, bulk_expr, top_n_genes=50):
    """
    Compare pseudo-bulk from spatial with actual bulk RNA-seq.
    
    Parameters
    ----------
    pseudobulk : DataFrame
        Pseudo-bulk from spatial (genes × samples)
    bulk_expr : DataFrame
        Actual bulk RNA-seq (genes × samples)
    top_n_genes : int
        Number of top genes to show in comparison
    
    Returns
    -------
    correlation : float
        Pearson correlation between pseudo-bulk and bulk
    """
    # Find shared genes
    shared_genes = list(set(pseudobulk.index) & set(bulk_expr.index))
    print(f"Shared genes: {len(shared_genes)}")
    
    if len(shared_genes) < 100:
        print("Warning: Few shared genes. Check gene nomenclature.")
        return None
    
    # Subset to shared genes
    pb = pseudobulk.loc[shared_genes, :]
    bulk = bulk_expr.loc[shared_genes, :]
    
    # Correlation
    # If multiple samples, use first columns
    if pb.shape[1] > 1:
        pb_vec = pb.iloc[:, 0]
    else:
        pb_vec = pb.iloc[:, 0] if pb.ndim > 1 else pb
    
    if bulk.shape[1] > 1:
        bulk_vec = bulk.iloc[:, 0]
    else:
        bulk_vec = bulk.iloc[:, 0] if bulk.ndim > 1 else bulk
    
    r, p = pearsonr(pb_vec, bulk_vec)
    
    print(f"\n=== Pseudo-Bulk vs Bulk Comparison ===")
    print(f"Pearson correlation: r = {r:.3f}, p = {p:.2e}")
    
    # Scatter plot
    fig, axes = plt.subplots(1, 2, figsize=(12, 5))
    
    # 1. Scatter plot
    ax = axes[0]
    ax.scatter(np.log1p(pb_vec), np.log1p(bulk_vec), alpha=0.3, s=5)
    ax.set_xlabel('Pseudo-Bulk (log1p)', fontweight='bold')
    ax.set_ylabel('Actual Bulk (log1p)', fontweight='bold')
    ax.set_title(f'Correlation: r = {r:.3f}', fontweight='bold')
    
    # Add diagonal line
    min_val = min(np.log1p(pb_vec).min(), np.log1p(bulk_vec).min())
    max_val = max(np.log1p(pb_vec).max(), np.log1p(bulk_vec).max())
    ax.plot([min_val, max_val], [min_val, max_val], 'r--', alpha=0.5)
    ax.grid(alpha=0.3)
    
    # 2. Top concordant genes: per-gene contribution to the overall Pearson r.
    # A single gene has one value in each vector, so a per-gene correlation is
    # undefined. Instead we use the fact that r = mean over genes of z_pb * z_bulk
    # (standardised expression), so each gene's z-score product is its signed
    # contribution to the global r shown in the left panel. std(ddof=0) matches
    # the population form used by scipy.stats.pearsonr, so the bars and the
    # printed r stay numerically consistent.
    ax = axes[1]
    z_pb = (pb_vec - pb_vec.mean()) / pb_vec.std(ddof=0)
    z_bulk = (bulk_vec - bulk_vec.mean()) / bulk_vec.std(ddof=0)
    gene_contrib = (z_pb * z_bulk).sort_values(ascending=False).head(top_n_genes)
    genes, corrs = gene_contrib.index.tolist(), gene_contrib.values
    
    ax.barh(range(len(genes)), corrs, color='steelblue')
    ax.set_yticks(range(len(genes)))
    ax.set_yticklabels(genes, fontsize=6)
    ax.set_xlabel('Contribution to Pearson r (z·z)', fontweight='bold')
    ax.set_title(f'Top {top_n_genes} Concordant Genes', fontweight='bold')
    ax.axvline(0, color='black', linestyle='-', linewidth=0.5)
    
    plt.tight_layout()
    plt.show()
    
    return r

print("\n=== Bulk Integration ===")
print("Usage:")
print("pseudobulk = create_pseudobulk(adata_spatial, group_col='tissue_region')")
print("correlation = compare_with_bulk(pseudobulk, bulk_expr)")
