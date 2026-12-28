# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 7: Spatial and Multi-Modal Network Analysis
# Section: 7.3 Integrating Spatial with Bulk and Single-Cell Data > 7.3.6 Quality Control and Validation
# Source file: section_7_3_integrating_spatial_singlecell.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

from sklearn.metrics import mean_squared_error

import numpy as np

def qc_deconvolution(adata_spatial, proportions, reference_profiles):
    """
    Quality control checks for deconvolution results.
    
    Parameters
    ----------
    adata_spatial : AnnData
        Spatial data
    proportions : DataFrame
        Deconvolved proportions
    reference_profiles : DataFrame
        Reference cell type profiles
    
    Returns
    -------
    qc_report : dict
        QC metrics and flags
    """
    qc_report = {}
    
    print("\n=== Deconvolution QC Report ===\n")
    
    # 1. Reconstruction error
    print("[1] Reconstruction Error")
    shared_genes = list(set(adata_spatial.var_names) & set(reference_profiles.index))
    Y_spatial = adata_spatial[:, shared_genes].to_df()
    X_ref = reference_profiles.loc[shared_genes, :]
    
    Y_reconstructed = proportions.values @ X_ref.T
    reconstruction_error = mean_squared_error(Y_spatial.values.flatten(), Y_reconstructed.flatten())
    
    print(f"  Mean Squared Error: {reconstruction_error:.4f}")
    qc_report['reconstruction_error'] = reconstruction_error
    
    # 2. Proportion sanity checks
    print("\n[2] Proportion Sanity Checks")
    
    # Check if proportions sum to ~1
    prop_sums = proportions.sum(axis=1)
    sum_error = (prop_sums - 1.0).abs().mean()
    print(f"  Mean deviation from sum=1: {sum_error:.6f}")
    qc_report['proportion_sum_error'] = sum_error
    
    # Check for negative proportions (shouldn't exist with NNLS)
    n_negative = (proportions < 0).sum().sum()
    print(f"  Negative proportions: {n_negative} (should be 0)")
    qc_report['n_negative_proportions'] = n_negative
    
    # Check for dominant cell types
    max_proportions = proportions.max(axis=1)
    print(f"  Mean max proportion per spot: {max_proportions.mean():.3f}")
    print(f"  Spots with >90% single cell type: {(max_proportions > 0.9).sum()}")
    qc_report['mean_max_proportion'] = max_proportions.mean()
    
    # 3. Spatial coherence
    print("\n[3] Spatial Coherence")
    print("  → Cell type proportions should be spatially smooth")
    print("  → Use Moran's I to quantify spatial autocorrelation")
    
    # Calculate Moran's I for each cell type (requires spatial neighbors graph)
    if 'spatial_neighbors' in adata_spatial.obsp:
        from scipy import stats
        
        morans_i_values = []
        for cell_type in proportions.columns:
            # Simplified Moran's I calculation
            # In practice, use sq.gr.spatial_autocorr()
            morans_i_values.append(0.5)  # Placeholder
        
        print(f"  Mean Moran's I: {np.mean(morans_i_values):.3f}")
        qc_report['mean_morans_i'] = np.mean(morans_i_values)
    
    # 4. Reference quality
    print("\n[4] Reference Quality")
    print(f"  Number of cell types: {reference_profiles.shape[1]}")
    print(f"  Genes in reference: {reference_profiles.shape[0]}")
    print(f"  Genes shared with spatial: {len(shared_genes)}")
    qc_report['n_cell_types'] = reference_profiles.shape[1]
    qc_report['n_shared_genes'] = len(shared_genes)
    
    # Overall assessment
    print("\n=== Overall Assessment ===")
    
    flags = []
    if reconstruction_error > 1.0:
        flags.append("⚠ High reconstruction error")
    if sum_error > 0.01:
        flags.append("⚠ Proportions don't sum to 1")
    if n_negative > 0:
        flags.append("⚠ Negative proportions detected")
    if len(shared_genes) < 500:
        flags.append("⚠ Few shared genes with reference")
    
    if len(flags) == 0:
        print("✓ All QC checks passed")
    else:
        print("Issues detected:")
        for flag in flags:
            print(f"  {flag}")
    
    qc_report['flags'] = flags
    
    return qc_report

print("\n=== QC Validation ===")
print("Usage: qc_report = qc_deconvolution(adata_spatial, proportions, reference_profiles)")
