# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 7: Spatial and Multi-Modal Network Analysis
# Section: 7.1 Spatial Transcriptomics and Proteomics > 7.1.1 10x Genomics Visium and High-Resolution Platforms > Data Structure and Quality Control
# Source file: section_7_1_spatial_transcriptomics_proteomics.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import scanpy as sc
import squidpy as sq
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from pathlib import Path
import warnings
warnings.filterwarnings('ignore')

def load_visium_data(data_dir):
    """
    Load Visium spatial transcriptomics data using Scanpy.
    
    Parameters
    ----------
    data_dir : str or Path
        Directory containing Space Ranger output (filtered_feature_bc_matrix, spatial/)
    
    Returns
    -------
    adata : AnnData
        Annotated data object with spatial coordinates
    """
    # Load data
    adata = sc.read_visium(data_dir)
    
    # Add spatial metadata
    adata.var_names_make_unique()
    
    # Extract spatial coordinates explicitly
    adata.obsm['spatial'] = adata.obsm['spatial'].astype(np.float64)
    
    print(f"Loaded Visium data: {adata.n_obs} spots, {adata.n_vars} genes")
    print(f"Spatial coordinates shape: {adata.obsm['spatial'].shape}")
    print(f"Library ID: {list(adata.uns['spatial'].keys())}")
    
    return adata

def quality_control_visium(adata, min_genes=200, min_counts=500, 
                           max_mito_pct=20, inplace=True):
    """
    Perform quality control on Visium data.
    
    Parameters
    ----------
    adata : AnnData
        Annotated data object
    min_genes : int
        Minimum genes detected per spot
    min_counts : int
        Minimum UMI counts per spot
    max_mito_pct : float
        Maximum mitochondrial gene percentage
    inplace : bool
        Modify adata in place
    
    Returns
    -------
    adata : AnnData
        Filtered data (if inplace=False)
    """
    if not inplace:
        adata = adata.copy()
    
    # Calculate QC metrics
    adata.var['mt'] = adata.var_names.str.startswith('MT-') | adata.var_names.str.startswith('Mt-')
    sc.pp.calculate_qc_metrics(adata, qc_vars=['mt'], percent_top=None, log1p=False, inplace=True)
    
    # Store pre-filter counts
    n_spots_before = adata.n_obs
    n_genes_before = adata.n_vars
    
    # Filter spots
    sc.pp.filter_cells(adata, min_genes=min_genes)
    sc.pp.filter_cells(adata, min_counts=min_counts)
    
    # Filter by mitochondrial content
    adata = adata[adata.obs['pct_counts_mt'] < max_mito_pct, :]
    
    # Filter genes (present in at least 3 spots)
    sc.pp.filter_genes(adata, min_cells=3)
    
    # Report filtering
    print("\n=== Quality Control Summary ===")
    print(f"Spots: {n_spots_before} → {adata.n_obs} ({100*adata.n_obs/n_spots_before:.1f}% retained)")
    print(f"Genes: {n_genes_before} → {adata.n_vars} ({100*adata.n_vars/n_genes_before:.1f}% retained)")
    print(f"\nMedian genes per spot: {np.median(adata.obs['n_genes_by_counts']):.0f}")
    print(f"Median UMI per spot: {np.median(adata.obs['total_counts']):.0f}")
    print(f"Median % MT genes: {np.median(adata.obs['pct_counts_mt']):.1f}%")
    
    if not inplace:
        return adata

def visualize_qc_metrics(adata, figsize=(16, 4)):
    """
    Visualize spatial QC metrics.
    """
    fig, axes = plt.subplots(1, 4, figsize=figsize)
    
    # 1. Genes per spot
    sc.pl.spatial(adata, color='n_genes_by_counts', spot_size=50,
                 title='Genes per Spot', ax=axes[0], show=False, 
                 color_map='viridis', frameon=False)
    
    # 2. UMI counts per spot
    sc.pl.spatial(adata, color='total_counts', spot_size=50,
                 title='Total UMI Counts', ax=axes[1], show=False,
                 color_map='viridis', frameon=False)
    
    # 3. Mitochondrial percentage
    sc.pl.spatial(adata, color='pct_counts_mt', spot_size=50,
                 title='% Mitochondrial Genes', ax=axes[2], show=False,
                 color_map='Reds', frameon=False)
    
    # 4. Spatial coverage
    coords = adata.obsm['spatial']
    axes[3].scatter(coords[:, 0], coords[:, 1], c='steelblue', s=10, alpha=0.6)
    axes[3].set_title('Spatial Coverage', fontweight='bold')
    axes[3].set_xlabel('X coordinate')
    axes[3].set_ylabel('Y coordinate')
    axes[3].set_aspect('equal')
    axes[3].invert_yaxis()
    
    plt.tight_layout()
    plt.show()

# Example Usage (simulate)
print("=== Visium Data Loading and QC ===")
print("(Code ready for actual Visium data from 10x Space Ranger output)")
print("\nTypical workflow:")
print("1. adata = load_visium_data('/path/to/spaceranger/output/')")
print("2. quality_control_visium(adata)")
print("3. visualize_qc_metrics(adata)")
