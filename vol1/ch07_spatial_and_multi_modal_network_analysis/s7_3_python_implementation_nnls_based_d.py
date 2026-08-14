# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 7: Spatial and Multi-Modal Network Analysis
# Section: 7.3 Integrating Spatial with Bulk and Single-Cell Data > 7.3.1 Cell Type Deconvolution Methods > Python Implementation: NNLS-Based Deconvolution
# Source file: section_7_3_integrating_spatial_singlecell.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import pandas as pd
import numpy as np
import scanpy as sc
import squidpy as sq
import matplotlib.pyplot as plt
import seaborn as sns
from scipy.optimize import nnls
from sklearn.metrics import mean_squared_error
from scipy.stats import pearsonr
import warnings
warnings.filterwarnings('ignore')

def build_reference_profiles(adata_sc, cell_type_col='cell_type', min_cells=10):
    """
    Build cell type reference profiles from single-cell data.
    
    Parameters
    ----------
    adata_sc : AnnData
        Single-cell RNA-seq data (normalized, log-transformed)
    cell_type_col : str
        Column with cell type annotations
    min_cells : int
        Minimum cells per cell type to include
    
    Returns
    -------
    reference_profiles : DataFrame
        Reference matrix (genes × cell_types) with mean expression per cell type
    """
    # Filter cell types with sufficient cells
    cell_type_counts = adata_sc.obs[cell_type_col].value_counts()
    valid_types = cell_type_counts[cell_type_counts >= min_cells].index
    
    adata_filtered = adata_sc[adata_sc.obs[cell_type_col].isin(valid_types)].copy()
    
    print(f"Building reference from {len(valid_types)} cell types:")
    for ct in valid_types:
        n_cells = (adata_filtered.obs[cell_type_col] == ct).sum()
        print(f"  {ct}: {n_cells} cells")
    
    # Calculate mean expression per cell type
    reference_profiles = {}
    for cell_type in valid_types:
        mask = adata_filtered.obs[cell_type_col] == cell_type
        mean_expr = adata_filtered[mask].to_df().mean(axis=0)
        reference_profiles[cell_type] = mean_expr
    
    reference_df = pd.DataFrame(reference_profiles)
    
    print(f"\nReference profiles shape: {reference_df.shape}")
    print(f"Genes: {reference_df.shape[0]}, Cell types: {reference_df.shape[1]}")
    
    return reference_df

def deconvolve_spots_nnls(adata_spatial, reference_profiles, use_hvg=True, n_hvg=2000):
    """
    Deconvolve spatial spots using Non-Negative Least Squares (NNLS).
    
    Parameters
    ----------
    adata_spatial : AnnData
        Spatial transcriptomics data (normalized, log-transformed)
    reference_profiles : DataFrame
        Reference matrix (genes × cell_types) from build_reference_profiles()
    use_hvg : bool
        Use highly variable genes only (recommended for speed + robustness)
    n_hvg : int
        Number of highly variable genes to use
    
    Returns
    -------
    proportions : DataFrame
        Cell type proportions (spots × cell_types)
    """
    # Find shared genes
    spatial_genes = set(adata_spatial.var_names)
    reference_genes = set(reference_profiles.index)
    shared_genes = list(spatial_genes & reference_genes)
    
    print(f"\n=== Deconvolution Setup ===")
    print(f"Spatial genes: {len(spatial_genes)}")
    print(f"Reference genes: {len(reference_genes)}")
    print(f"Shared genes: {len(shared_genes)}")
    
    if len(shared_genes) < 100:
        raise ValueError("Too few shared genes! Check gene nomenclature (ENSEMBL vs. Symbol).")
    
    # Select highly variable genes for deconvolution (optional but recommended)
    if use_hvg:
        if 'highly_variable' not in adata_spatial.var.columns:
            sc.pp.highly_variable_genes(adata_spatial, n_top_genes=n_hvg, flavor='seurat_v3')
        
        hvg = adata_spatial.var['highly_variable'].values
        hvg_genes = adata_spatial.var_names[hvg]
        shared_genes = list(set(shared_genes) & set(hvg_genes))
        print(f"Using {len(shared_genes)} highly variable shared genes")
    
    # Subset to shared genes
    Y_spatial = adata_spatial[:, shared_genes].to_df()  # Spots × Genes
    X_ref = reference_profiles.loc[shared_genes, :]     # Genes × Cell Types
    
    # NNLS deconvolution for each spot
    proportions_list = []
    residuals = []
    
    for spot_idx, spot_name in enumerate(Y_spatial.index):
        y_spot = Y_spatial.loc[spot_name].values  # Gene expression vector for this spot
        
        # Solve: min ||y - X @ beta||^2 subject to beta >= 0
        beta, residual = nnls(X_ref.values, y_spot)
        
        # Normalize to proportions (sum to 1)
        beta_normalized = beta / beta.sum() if beta.sum() > 0 else beta
        
        proportions_list.append(beta_normalized)
        residuals.append(residual)
        
        if (spot_idx + 1) % 500 == 0:
            print(f"Deconvolved {spot_idx + 1}/{len(Y_spatial)} spots...")
    
    # Create proportions DataFrame
    proportions = pd.DataFrame(
        proportions_list,
        index=Y_spatial.index,
        columns=X_ref.columns
    )
    
    # Quality metrics
    mean_residual = np.mean(residuals)
    print(f"\n=== Deconvolution Complete ===")
    print(f"Mean reconstruction error: {mean_residual:.4f}")
    print(f"\nMean proportions per cell type:")
    print(proportions.mean().sort_values(ascending=False))
    
    return proportions

# Example workflow
print("\n=== Cell Type Deconvolution Workflow ===")
print("1. Load single-cell reference:")
print("   adata_sc = sc.read_h5ad('scRNA_reference.h5ad')")
print("   reference_profiles = build_reference_profiles(adata_sc, cell_type_col='cell_type')")
print("\n2. Load spatial data:")
print("   adata_spatial = sc.read_visium('spatial_data/')")
print("   sc.pp.normalize_total(adata_spatial, target_sum=1e4)")
print("   sc.pp.log1p(adata_spatial)")
print("\n3. Deconvolve:")
print("   proportions = deconvolve_spots_nnls(adata_spatial, reference_profiles)")
