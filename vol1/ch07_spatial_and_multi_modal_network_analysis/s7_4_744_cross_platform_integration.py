# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 7: Spatial and Multi-Modal Network Analysis
# Section: 7.4 Multi-Modal Data Harmonization > 7.4.4 Cross-Platform Integration
# Source file: section_7_4_multimodal_harmonization.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import scanpy as sc

def integrate_cross_platform(adata_visium, adata_merfish, shared_genes=None):
    """
    Integrate spatial data from different platforms (e.g., Visium + MERFISH).
    
    Parameters
    ----------
    adata_visium : AnnData
        10x Visium data (genome-wide, ~20,000 genes)
    adata_merfish : AnnData
        MERFISH data (targeted, ~500 genes)
    shared_genes : list, optional
        List of genes shared between platforms. If None, auto-detect.
    
    Returns
    -------
    adata_integrated : AnnData
        Integrated dataset with batch labels
    """
    print("\n=== Cross-Platform Integration ===")
    print(f"Visium: {adata_visium.n_obs} spots × {adata_visium.n_vars} genes")
    print(f"MERFISH: {adata_merfish.n_obs} cells × {adata_merfish.n_vars} genes")
    
    # Find shared genes
    if shared_genes is None:
        visium_genes = set(adata_visium.var_names)
        merfish_genes = set(adata_merfish.var_names)
        shared_genes = list(visium_genes & merfish_genes)
    
    print(f"\nShared genes: {len(shared_genes)}")
    
    if len(shared_genes) < 50:
        print("WARNING: Too few shared genes! Check gene nomenclature.")
        return None
    
    # Subset to shared genes
    adata_visium_subset = adata_visium[:, shared_genes].copy()
    adata_merfish_subset = adata_merfish[:, shared_genes].copy()
    
    # Add batch labels
    adata_visium_subset.obs['platform'] = 'Visium'
    adata_merfish_subset.obs['platform'] = 'MERFISH'
    
    # Concatenate
    import anndata
    adata_combined = anndata.concat(
        [adata_visium_subset, adata_merfish_subset],
        join='inner',  # Keep only shared features
        label='batch',
        keys=['Visium', 'MERFISH']
    )
    
    print(f"\nCombined: {adata_combined.n_obs} observations × {adata_combined.n_vars} genes")
    
    # Normalize combined dataset
    print("Normalizing combined dataset...")
    sc.pp.normalize_total(adata_combined, target_sum=1e4)
    sc.pp.log1p(adata_combined)
    
    # PCA
    print("Computing PCA...")
    sc.pp.highly_variable_genes(adata_combined, n_top_genes=len(shared_genes))
    sc.pp.pca(adata_combined, n_comps=30)
    
    # Check batch mixing before correction
    from sklearn.metrics import silhouette_score
    batch_sil_before = silhouette_score(
        adata_combined.obsm['X_pca'][:, :10],
        adata_combined.obs['batch'].values
    )
    print(f"\nBatch silhouette (before correction): {batch_sil_before:.3f}")
    
    # Apply batch correction (Harmony)
    print("\nApplying Harmony batch correction...")
    adata_combined = correct_batch_harmony(adata_combined, batch_key='batch', n_pcs=20)
    
    # Check batch mixing after correction
    if 'X_pca_harmony' in adata_combined.obsm:
        batch_sil_after = silhouette_score(
            adata_combined.obsm['X_pca_harmony'][:, :10],
            adata_combined.obs['batch'].values
        )
        print(f"Batch silhouette (after correction): {batch_sil_after:.3f}")
        
        improvement = batch_sil_before - batch_sil_after
        print(f"Improvement: {improvement:.3f} (lower is better)")
    
    return adata_combined

print("\n=== Cross-Platform Integration ===")
print("Usage:")
print("adata_integrated = integrate_cross_platform(adata_visium, adata_merfish)")
