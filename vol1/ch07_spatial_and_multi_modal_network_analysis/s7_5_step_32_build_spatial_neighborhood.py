# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 7: Spatial and Multi-Modal Network Analysis
# Section: 7.5 Practical Tutorial: Building Spatial Networks from Visium Data > Part 3: Identify Spatial Domains (30 minutes) > Step 3.2: Build Spatial Neighborhood Graph
# Source file: section_7_5_practical_tutorial.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import squidpy as sq

import matplotlib.pyplot as plt

def build_spatial_graph(adata, n_neighbors=6, coord_type='grid'):
    """
    Build spatial neighborhood graph.
    
    What is this?
    - Connects each spot to its K nearest neighbors in space
    - Unlike scRNA-seq, we use SPATIAL distance (not gene expression)
    - This graph captures tissue structure
    
    Parameters:
    - n_neighbors: How many neighbors per spot (typical: 6 for Visium hexagonal grid)
    - coord_type: 'grid' (Visium) or 'generic' (other platforms)
    """
    print("\n" + "="*60)
    print("SPATIAL NEIGHBORHOOD GRAPH")
    print("="*60)
    
    print(f"\n📌 Building spatial graph...")
    print(f"  Coordinate type: {coord_type}")
    print(f"  Neighbors per spot: {n_neighbors}")
    
    # Build spatial neighbors graph
    sq.gr.spatial_neighbors(
        adata, 
        coord_type=coord_type, 
        n_neighs=n_neighbors
    )
    
    print(f"  ✓ Graph built!")
    print(f"  ✓ Stored in adata.obsp['spatial_connectivities']")
    
    # Visualize graph
    fig, axes = plt.subplots(1, 2, figsize=(12, 5))
    
    # Left: Spatial coordinates
    ax = axes[0]
    sq.pl.spatial_scatter(adata, size=1.5, ax=ax, show=False)
    ax.set_title('Spatial Spots', fontweight='bold')
    
    # Right: Neighborhood connections (sample)
    ax = axes[1]
    coords = adata.obsm['spatial']
    ax.scatter(coords[:, 0], coords[:, 1], s=20, c='steelblue', alpha=0.6, zorder=2)
    
    # Draw connections for first 100 spots (to avoid clutter)
    from scipy.sparse import find
    conn_matrix = adata.obsp['spatial_connectivities'][:100, :100]
    rows, cols, _ = find(conn_matrix)
    
    for i, j in zip(rows, cols):
        if i < j:  # Draw each edge once
            ax.plot([coords[i, 0], coords[j, 0]], 
                   [coords[i, 1], coords[j, 1]], 
                   'k-', alpha=0.2, linewidth=0.5, zorder=1)
    
    ax.set_title('Neighborhood Connections (first 100 spots)', fontweight='bold')
    ax.set_aspect('equal')
    
    plt.tight_layout()
    plt.show()
    
    print("\n" + "="*60)
    
    return adata

# Build spatial graph
adata = build_spatial_graph(adata, n_neighbors=6, coord_type='grid')
