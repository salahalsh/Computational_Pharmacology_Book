# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 7: Spatial and Multi-Modal Network Analysis
# Section: 7.4 Multi-Modal Data Harmonization > 7.4.5 Quality Assessment Post-Harmonization
# Source file: section_7_4_multimodal_harmonization.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import scanpy as sc

import matplotlib.pyplot as plt

def assess_harmonization_quality(adata, batch_key='batch', cell_type_key='cell_type'):
    """
    Assess quality of batch correction comprehensively.
    
    Parameters
    ----------
    adata : AnnData
        Harmonized data with batch and cell type annotations
    batch_key : str
        Batch variable
    cell_type_key : str
        Cell type variable
    
    Returns
    -------
    quality_report : dict
        QC metrics for harmonization
    """
    print("\n=== Harmonization Quality Assessment ===")
    
    quality_report = {}
    
    # 1. Batch Mixing Score (Silhouette)
    print("\n[1] Batch Mixing Score...")
    from sklearn.metrics import silhouette_score
    
    use_rep = 'X_pca_harmony' if 'X_pca_harmony' in adata.obsm else 'X_pca'
    batch_sil = silhouette_score(adata.obsm[use_rep][:, :10], adata.obs[batch_key].values)
    
    print(f"Batch silhouette score: {batch_sil:.3f}")
    print("  Interpretation:")
    print("    < 0.2: Good batch mixing")
    print("    0.2-0.4: Moderate mixing")
    print("    > 0.4: Poor mixing (batch effects remain)")
    
    quality_report['batch_silhouette'] = batch_sil
    quality_report['batch_mixing_quality'] = 'Good' if batch_sil < 0.2 else 'Moderate' if batch_sil < 0.4 else 'Poor'
    
    # 2. Biology Preservation Score (Cell Type Separation)
    if cell_type_key in adata.obs:
        print("\n[2] Biology Preservation (Cell Type Separation)...")
        
        cell_type_sil = silhouette_score(adata.obsm[use_rep][:, :10], adata.obs[cell_type_key].values)
        
        print(f"Cell type silhouette score: {cell_type_sil:.3f}")
        print("  Interpretation:")
        print("    > 0.4: Good cell type separation (biology preserved)")
        print("    0.2-0.4: Moderate separation")
        print("    < 0.2: Poor separation (over-correction)")
        
        quality_report['cell_type_silhouette'] = cell_type_sil
        quality_report['biology_preservation'] = 'Good' if cell_type_sil > 0.4 else 'Moderate' if cell_type_sil > 0.2 else 'Poor'
        
        # Balance between batch mixing and biology preservation
        balance_score = cell_type_sil - batch_sil
        print(f"\nBalance Score: {balance_score:.3f}")
        print("  (Cell Type Sil - Batch Sil)")
        print("  > 0.3: Excellent (biology > batch)")
        print("  0.1-0.3: Good")
        print("  < 0.1: Poor (over-correction or under-correction)")
        
        quality_report['balance_score'] = balance_score
    
    # 3. Marker Gene Expression Preservation
    print("\n[3] Marker Gene Expression Preservation...")
    
    # Example: Check if known marker genes still highly expressed in expected cell types
    # (Requires prior knowledge of markers)
    print("  → Check that marker genes are still enriched in correct cell types")
    print("  → Use sc.tl.rank_genes_groups() to identify top genes per cell type")
    
    # 4. PCA Variance Explained
    print("\n[4] PCA Variance Explained...")
    if 'X_pca' in adata.obsm:
        variance_ratio = adata.uns['pca']['variance_ratio'][:10]
        print(f"Top 10 PCs explain {variance_ratio.sum()*100:.1f}% variance")
        quality_report['pca_variance_explained'] = variance_ratio.sum()
    
    # Overall Assessment
    print("\n=== Overall Assessment ===")
    
    if quality_report.get('batch_mixing_quality') == 'Good' and quality_report.get('biology_preservation') == 'Good':
        overall = "EXCELLENT - Batch effects removed, biology preserved"
    elif quality_report.get('batch_mixing_quality') in ['Good', 'Moderate'] and quality_report.get('biology_preservation') in ['Good', 'Moderate']:
        overall = "GOOD - Acceptable harmonization"
    else:
        overall = "POOR - Re-tune batch correction parameters"
    
    print(overall)
    quality_report['overall_assessment'] = overall
    
    return quality_report

def visualize_harmonization(adata_before, adata_after, batch_key='batch', cell_type_key='cell_type'):
    """
    Visualize before/after harmonization.
    """
    fig, axes = plt.subplots(2, 3, figsize=(18, 10))
    
    # Row 1: Before correction
    # PCA by batch
    ax = axes[0, 0]
    sc.pl.pca(adata_before, color=batch_key, ax=ax, show=False, title='Before: PCA (Batch)')
    
    # PCA by cell type
    ax = axes[0, 1]
    if cell_type_key in adata_before.obs:
        sc.pl.pca(adata_before, color=cell_type_key, ax=ax, show=False, title='Before: PCA (Cell Type)')
    
    # UMAP by batch
    ax = axes[0, 2]
    sc.pl.umap(adata_before, color=batch_key, ax=ax, show=False, title='Before: UMAP (Batch)')
    
    # Row 2: After correction
    # PCA by batch
    ax = axes[1, 0]
    sc.pl.pca(adata_after, color=batch_key, ax=ax, show=False, title='After: PCA (Batch)')
    
    # PCA by cell type
    ax = axes[1, 1]
    if cell_type_key in adata_after.obs:
        sc.pl.pca(adata_after, color=cell_type_key, ax=ax, show=False, title='After: PCA (Cell Type)')
    
    # UMAP by batch
    ax = axes[1, 2]
    sc.pl.umap(adata_after, color=batch_key, ax=ax, show=False, title='After: UMAP (Batch)')
    
    plt.tight_layout()
    plt.show()

print("\n=== Quality Assessment ===")
print("Usage:")
print("quality = assess_harmonization_quality(adata, batch_key='batch', cell_type_key='cell_type')")
print("visualize_harmonization(adata_before, adata_after, batch_key='batch', cell_type_key='cell_type')")
