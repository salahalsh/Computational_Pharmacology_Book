# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 7: Spatial and Multi-Modal Network Analysis
# Section: 7.4 Multi-Modal Data Harmonization > 7.4.2 Normalization Strategies > Library Size Normalization
# Source file: section_7_4_multimodal_harmonization.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import scanpy as sc

import numpy as np

def normalize_spatial_data(adata, method='total_counts', target_sum=1e4):
    """
    Normalize spatial transcriptomics data.
    
    Parameters
    ----------
    adata : AnnData
        Spatial data (raw counts)
    method : str
        'total_counts': CPM-style normalization
        'median_ratios': DESeq2-style size factors
        'sctransform': Variance stabilizing transformation
    target_sum : float
        Target library size for 'total_counts' method
    
    Returns
    -------
    adata : AnnData
        Normalized data in adata.X, raw counts in adata.raw
    """
    # Store raw counts
    adata.raw = adata.copy()
    
    print(f"\n=== Normalization: {method} ===")
    
    if method == 'total_counts':
        print(f"Normalizing to {target_sum} total counts per spot...")
        sc.pp.normalize_total(adata, target_sum=target_sum)
        sc.pp.log1p(adata)
        print("✓ Applied log(CPM + 1) transformation")
        
    elif method == 'median_ratios':
        print("Calculating median of ratios (DESeq2-style)...")
        
        # Calculate geometric mean per gene
        X = adata.X.toarray() if hasattr(adata.X, 'toarray') else adata.X
        pseudo_ref = np.exp(np.mean(np.log(X + 1), axis=0))
        
        # Calculate size factors
        ratios = X / (pseudo_ref + 1e-10)
        size_factors = np.median(ratios, axis=1)
        
        # Normalize
        adata.obs['size_factor'] = size_factors
        X_norm = X / size_factors[:, np.newaxis]
        
        adata.X = X_norm
        sc.pp.log1p(adata)
        print("✓ Applied median of ratios + log transformation")
        
    elif method == 'sctransform':
        print("Applying SCTransform (this may take a few minutes)...")
        # SCTransform implementation (simplified)
        # In practice, use Seurat's SCTransform or scvi-tools
        
        try:
            from sklearn.linear_model import PoissonRegressor
            
            X = adata.X.toarray() if hasattr(adata.X, 'toarray') else adata.X
            
            # Model each gene with Poisson regression
            # Y ~ Poisson(mu), log(mu) = intercept + log(library_size)
            
            library_sizes = X.sum(axis=1)
            log_library = np.log10(library_sizes + 1).reshape(-1, 1)
            
            X_residuals = np.zeros_like(X)
            
            for gene_idx in range(min(500, X.shape[1])):  # Limit for speed
                y = X[:, gene_idx]
                
                if y.sum() > 0:  # Skip zero genes
                    model = PoissonRegressor(alpha=0.01, max_iter=100)
                    model.fit(log_library, y)
                    
                    # Pearson residuals
                    mu = model.predict(log_library)
                    residuals = (y - mu) / np.sqrt(mu + 0.01)
                    X_residuals[:, gene_idx] = residuals
            
            # Keep the full gene axis so adata.X and adata.var stay aligned;
            # only the first 500 genes are modeled, the rest remain zero.
            adata.X = X_residuals
            print("✓ Applied SCTransform (first 500 genes modeled)")
            
        except Exception as e:
            print(f"SCTransform failed: {e}")
            print("Falling back to total_counts normalization...")
            sc.pp.normalize_total(adata, target_sum=target_sum)
            sc.pp.log1p(adata)
    
    else:
        raise ValueError(f"Unknown method: {method}")
    
    # Calculate quality metrics
    print("\n=== Normalization Statistics ===")
    total_counts = adata.obs['n_counts'] if 'n_counts' in adata.obs else adata.X.sum(axis=1).A1
    print(f"Mean total counts: {total_counts.mean():.1f}")
    print(f"Median total counts: {np.median(total_counts):.1f}")
    print(f"CV (coefficient of variation): {total_counts.std() / total_counts.mean():.3f}")
    
    return adata

print("\n=== Normalization Methods ===")
print("Usage:")
print("adata = normalize_spatial_data(adata, method='total_counts', target_sum=1e4)")
print("adata = normalize_spatial_data(adata, method='median_ratios')")
print("adata = normalize_spatial_data(adata, method='sctransform')")
