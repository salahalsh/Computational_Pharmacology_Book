# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 7: Spatial and Multi-Modal Network Analysis
# Section: 7.1 Spatial Transcriptomics and Proteomics > 7.1.1 10x Genomics Visium and High-Resolution Platforms > Normalization and Preprocessing
# Source file: section_7_1_spatial_transcriptomics_proteomics.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import scanpy as sc
import squidpy as sq

import numpy as np

def preprocess_visium(adata, n_top_genes=3000, inplace=True):
    """
    Normalize and preprocess Visium data.
    
    Parameters
    ----------
    adata : AnnData
        QC-filtered data
    n_top_genes : int
        Number of highly variable genes to select
    inplace : bool
        Modify adata in place
    
    Returns
    -------
    adata : AnnData
        Preprocessed data
    """
    if not inplace:
        adata = adata.copy()
    
    # Store raw counts
    adata.raw = adata.copy()
    
    # Normalize total counts per spot
    sc.pp.normalize_total(adata, target_sum=1e4)
    
    # Log-transform
    sc.pp.log1p(adata)
    
    # Identify highly variable genes
    sc.pp.highly_variable_genes(adata, n_top_genes=n_top_genes, flavor='seurat_v3')
    
    print(f"Identified {np.sum(adata.var['highly_variable'])} highly variable genes")
    
    # Scale data (for PCA/clustering)
    sc.pp.scale(adata, max_value=10)
    
    if not inplace:
        return adata

def compute_spatial_statistics(adata):
    """
    Compute spatial statistics including Moran's I for spatial autocorrelation.
    """
    # Build spatial graph (neighbors based on physical distance)
    sq.gr.spatial_neighbors(adata, coord_type='generic', delaunay=True)
    
    # Compute spatial autocorrelation for highly variable genes
    hvg = adata.var_names[adata.var['highly_variable']][:100]  # Top 100 HVGs
    
    sq.gr.spatial_autocorr(adata, mode='moran', genes=hvg, n_perms=100, n_jobs=1)
    
    # Get top spatially variable genes
    spatial_genes = adata.uns['moranI'].sort_values('I', ascending=False).head(20)
    
    print("\n=== Top 20 Spatially Variable Genes (Moran's I) ===")
    print(spatial_genes[['I', 'pval_norm']])
    
    return spatial_genes

# Example workflow
print("\n=== Preprocessing Workflow ===")
print("(1) preprocess_visium(adata)")
print("(2) compute_spatial_statistics(adata)")
print("\nSpatially variable genes have high Moran's I (spatial autocorrelation)")
