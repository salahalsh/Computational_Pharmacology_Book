# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 7: Spatial and Multi-Modal Network Analysis
# Section: 7.5 Practical Tutorial: Building Spatial Networks from Visium Data > Part 2: Quality Control & Preprocessing (20 minutes) > Step 2.4: Normalize and Log-Transform
# Source file: section_7_5_practical_tutorial.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import scanpy as sc

import numpy as np

def normalize_data(adata, target_sum=1e4):
    """
    Normalize and log-transform the data.
    
    What does this do?
    1. Normalize: Make all spots have the same total counts (e.g., 10,000)
       Why? Different spots have different sequencing depth (technical variation)
    
    2. Log-transform: log(counts + 1)
       Why? Makes data more normally distributed, reduces effect of outliers
    
    This is the STANDARD preprocessing for spatial/single-cell data!
    """
    print("\n" + "="*60)
    print("NORMALIZATION & LOG-TRANSFORMATION")
    print("="*60)
    
    print(f"\n📌 Normalizing to {target_sum:.0f} total counts per spot...")
    
    # Store raw counts
    adata.raw = adata.copy()
    adata.layers['counts'] = adata.X.copy()  # keep raw counts for seurat_v3 HVGs (Step 3.1)
    print(f"  ✓ Raw counts saved in adata.raw and adata.layers['counts'] (for later use)")
    
    # Normalize total counts per spot
    sc.pp.normalize_total(adata, target_sum=target_sum)
    print(f"  ✓ Normalized to {target_sum:.0f} counts per spot")
    
    # Log-transform
    sc.pp.log1p(adata)
    print(f"  ✓ Log-transformed: log(counts + 1)")
    
    print("\n📊 After Normalization:")
    # Invert log1p (expm1) per gene BEFORE summing to recover raw normalized counts
    total_after = np.asarray(np.expm1(adata.X).sum(axis=1)).mean()
    print(f"  Mean total counts per spot: {total_after:.1f}")
    print(f"  (Should be close to {target_sum:.0f})")
    
    print("\n" + "="*60)
    
    return adata

# Normalize data
adata = normalize_data(adata, target_sum=1e4)
