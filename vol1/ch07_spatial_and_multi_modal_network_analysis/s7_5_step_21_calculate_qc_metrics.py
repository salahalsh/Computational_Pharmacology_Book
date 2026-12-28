# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 7: Spatial and Multi-Modal Network Analysis
# Section: 7.5 Practical Tutorial: Building Spatial Networks from Visium Data > Part 2: Quality Control & Preprocessing (20 minutes) > Step 2.1: Calculate QC Metrics
# Source file: section_7_5_practical_tutorial.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import scanpy as sc

def calculate_qc_metrics(adata):
    """
    Calculate quality control metrics for each spot.
    
    QC Metrics:
    - n_genes_by_counts: Number of genes detected per spot
    - total_counts: Total UMI counts per spot
    - pct_counts_mt: Percentage of mitochondrial genes (often indicates dead/dying cells)
    """
    print("\n" + "="*60)
    print("QUALITY CONTROL METRICS")
    print("="*60)
    
    # Identify mitochondrial genes (start with 'MT-' in humans)
    adata.var['mt'] = adata.var_names.str.startswith('MT-')
    
    # Calculate QC metrics
    sc.pp.calculate_qc_metrics(
        adata, 
        qc_vars=['mt'], 
        percent_top=None, 
        log1p=False, 
        inplace=True
    )
    
    # Summary statistics
    print("\n📊 QC Metrics Summary:")
    print(f"  Total counts per spot:")
    print(f"    Mean: {adata.obs['total_counts'].mean():.0f}")
    print(f"    Median: {adata.obs['total_counts'].median():.0f}")
    print(f"    Min: {adata.obs['total_counts'].min():.0f}")
    print(f"    Max: {adata.obs['total_counts'].max():.0f}")
    
    print(f"\n  Genes detected per spot:")
    print(f"    Mean: {adata.obs['n_genes_by_counts'].mean():.0f}")
    print(f"    Median: {adata.obs['n_genes_by_counts'].median():.0f}")
    
    print(f"\n  Mitochondrial percentage:")
    print(f"    Mean: {adata.obs['pct_counts_mt'].mean():.2f}%")
    print(f"    Median: {adata.obs['pct_counts_mt'].median():.2f}%")
    
    # Flag low-quality spots
    n_low_counts = (adata.obs['total_counts'] < 500).sum()
    n_few_genes = (adata.obs['n_genes_by_counts'] < 200).sum()
    n_high_mt = (adata.obs['pct_counts_mt'] > 20).sum()
    
    print(f"\n⚠️  Potential Low-Quality Spots:")
    print(f"  < 500 total counts: {n_low_counts} spots ({n_low_counts/adata.n_obs*100:.1f}%)")
    print(f"  < 200 genes detected: {n_few_genes} spots ({n_few_genes/adata.n_obs*100:.1f}%)")
    print(f"  > 20% mitochondrial: {n_high_mt} spots ({n_high_mt/adata.n_obs*100:.1f}%)")
    
    print("\n" + "="*60)
    
    return adata

# Calculate QC metrics
adata = calculate_qc_metrics(adata)
