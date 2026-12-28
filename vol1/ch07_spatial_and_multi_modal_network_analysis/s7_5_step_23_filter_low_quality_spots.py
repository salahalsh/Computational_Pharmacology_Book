# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 7: Spatial and Multi-Modal Network Analysis
# Section: 7.5 Practical Tutorial: Building Spatial Networks from Visium Data > Part 2: Quality Control & Preprocessing (20 minutes) > Step 2.3: Filter Low-Quality Spots
# Source file: section_7_5_practical_tutorial.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import scanpy as sc

def filter_spots(adata, min_counts=500, min_genes=200, max_mt=20):
    """
    Filter out low-quality spots.
    
    Parameters (for beginners):
    - min_counts: Keep spots with at least this many UMI counts
    - min_genes: Keep spots with at least this many detected genes
    - max_mt: Keep spots with less than this % mitochondrial genes
    
    Typical thresholds:
    - Visium: min_counts=500, min_genes=200, max_mt=20
    - Adjust based on your QC visualizations!
    """
    print("\n" + "="*60)
    print("FILTERING LOW-QUALITY SPOTS")
    print("="*60)
    
    print(f"\n📌 Filtering Criteria:")
    print(f"  Minimum total counts: {min_counts}")
    print(f"  Minimum genes detected: {min_genes}")
    print(f"  Maximum mitochondrial %: {max_mt}")
    
    # Store original number of spots
    n_spots_before = adata.n_obs
    
    # Apply filters
    sc.pp.filter_cells(adata, min_counts=min_counts)
    sc.pp.filter_cells(adata, min_genes=min_genes)
    adata = adata[adata.obs['pct_counts_mt'] < max_mt, :].copy()
    
    n_spots_after = adata.n_obs
    n_removed = n_spots_before - n_spots_after
    
    print(f"\n📊 Filtering Results:")
    print(f"  Spots before filtering: {n_spots_before}")
    print(f"  Spots after filtering: {n_spots_after}")
    print(f"  Spots removed: {n_removed} ({n_removed/n_spots_before*100:.1f}%)")
    
    if n_removed/n_spots_before > 0.3:
        print(f"\n⚠️  WARNING: Removed >30% of spots!")
        print(f"  Consider relaxing filtering criteria or checking data quality")
    else:
        print(f"\n✓ Filtering completed successfully")
    
    print("\n" + "="*60)
    
    return adata

# Filter spots
adata = filter_spots(adata, min_counts=500, min_genes=200, max_mt=20)
