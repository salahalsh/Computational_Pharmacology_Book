# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: Tutorial 4: Integrating Spatial Omics with Network Analysis > Step 1: Spatial Transcriptomics Data Processing
# Source file: chapter_10_section_8_tutorials.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import scanpy as sc
import squidpy as sq
import numpy as np

def process_spatial_transcriptomics(h5_file, image_file):
    """
    Process 10x Visium spatial transcriptomics data
    """
    # Load data
    adata = sc.read_visium(h5_file, count_file=None)
    
    # Load histology image
    adata.uns['spatial']['image'] = image_file
    
    # Quality control
    sc.pp.calculate_qc_metrics(adata, inplace=True)
    
    # Filter low-quality spots
    sc.pp.filter_cells(adata, min_genes=200)
    sc.pp.filter_genes(adata, min_cells=3)
    
    # Normalize
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    
    # Identify highly variable genes
    sc.pp.highly_variable_genes(adata, n_top_genes=2000)
    
    # Dimensionality reduction
    sc.pp.pca(adata)
    sc.pp.neighbors(adata)
    sc.tl.umap(adata)
    
    # Spatial clustering
    sq.gr.spatial_neighbors(adata)
    sc.tl.leiden(adata, resolution=0.5, key_added='spatial_clusters')
    
    print("✅ Spatial Transcriptomics Data Processed")
    print(f"   - Spots: {adata.n_obs}")
    print(f"   - Genes: {adata.n_vars}")
    print(f"   - Spatial clusters: {len(adata.obs['spatial_clusters'].unique())}")
    
    return adata

# Example usage (with actual Visium data)
# adata = process_spatial_transcriptomics('liver_nafld.h5ad', 'tissue_image.png')
