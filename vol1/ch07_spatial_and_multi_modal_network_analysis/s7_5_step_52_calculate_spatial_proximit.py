# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 7: Spatial and Multi-Modal Network Analysis
# Section: 7.5 Practical Tutorial: Building Spatial Networks from Visium Data > Part 5: Infer Cell-Cell Communication Networks (45 minutes) > Step 5.2: Calculate Spatial Proximity
# Source file: section_7_5_practical_tutorial.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import numpy as np

def calculate_proximity_weights(adata, distance_threshold=100):
    """
    Calculate proximity weights between spots.
    
    Why proximity?
    - Cells communicate with neighbors, not distant cells
    - Secreted signals diffuse locally (~50-200 μm)
    - Cell-cell contact requires physical touching
    
    Method: Gaussian kernel
    - Close spots: weight = 1.0
    - Far spots: weight → 0
    """
    print("\n" + "="*60)
    print("SPATIAL PROXIMITY WEIGHTS")
    print("="*60)
    
    print(f"\n📌 Calculating proximity weights...")
    print(f"  Distance threshold: {distance_threshold} px")
    print(f"  Method: Gaussian kernel")
    
    from scipy.spatial.distance import pdist, squareform
    
    # NOTE: adata.obsm['spatial'] holds full-resolution IMAGE PIXEL coordinates, not µm.
    # distance_threshold is therefore in pixels. To set it in physical units, scale by the
    # spot diameter: 1 spot ≈ 100 µm ≈ adata.uns['spatial'][library_id]['scalefactors']
    # ['spot_diameter_fullres'] pixels. Tune distance_threshold to that pixel scale.
    coords = adata.obsm['spatial']
    
    # Calculate pairwise distances
    dist_matrix = squareform(pdist(coords, metric='euclidean'))
    
    # Gaussian kernel: weight = exp(-distance² / (2 * sigma²))
    sigma = distance_threshold / 2
    proximity_weights = np.exp(-(dist_matrix ** 2) / (2 * sigma ** 2))
    
    # Store in adata
    adata.obsp['proximity_weights'] = proximity_weights
    
    print(f"  ✓ Proximity weights calculated")
    print(f"  ✓ Stored in adata.obsp['proximity_weights']")
    
    # Summary statistics
    mean_neighbors = (proximity_weights > 0.1).sum(axis=1).mean()
    print(f"\n📊 Proximity Statistics:")
    print(f"  Mean neighbors per spot (weight > 0.1): {mean_neighbors:.1f}")
    d = sigma * np.sqrt(-2 * np.log(0.1))  # solve exp(-d^2 / 2σ^2) = 0.1 for d
    print(f"  Max distance with weight > 0.1: {d:.1f} px")
    
    print("\n" + "="*60)
    
    return adata

# Calculate proximity
adata = calculate_proximity_weights(adata, distance_threshold=100)
