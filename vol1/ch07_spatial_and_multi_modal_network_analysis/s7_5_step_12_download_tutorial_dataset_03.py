# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 7: Spatial and Multi-Modal Network Analysis
# Section: 7.5 Practical Tutorial: Building Spatial Networks from Visium Data > Part 1: Environment Setup (15 minutes) > Step 1.2: Download Tutorial Dataset
# Source file: section_7_5_practical_tutorial.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

def explore_visium_data(adata):
    """
    Understand the AnnData object structure (for beginners).
    
    AnnData is the standard format for single-cell and spatial data.
    Think of it as a multi-layered data container:
    
    adata.X            → Gene expression matrix (spots × genes)
    adata.obs          → Spot metadata (rows in Excel)
    adata.var          → Gene metadata (columns in Excel)
    adata.obsm         → Multi-dimensional annotations (e.g., spatial coordinates)
    adata.uns          → Unstructured data (e.g., images, colors)
    """
    print("\n" + "="*60)
    print("VISIUM DATA STRUCTURE EXPLAINED")
    print("="*60)
    
    print("\n[1] Expression Matrix (adata.X)")
    print(f"    Shape: {adata.X.shape}")
    print(f"    Type: {type(adata.X)}")
    print(f"    Contains: Gene expression counts")
    print(f"    Example: Spot 0, Gene 0 has {adata.X[0, 0]:.2f} counts")
    
    print("\n[2] Spot Metadata (adata.obs)")
    print(f"    Number of spots: {adata.n_obs}")
    print(f"    Columns available:")
    for col in adata.obs.columns[:5]:
        print(f"      • {col}")
    if len(adata.obs.columns) > 5:
        print(f"      ... and {len(adata.obs.columns) - 5} more")
    
    print("\n[3] Gene Metadata (adata.var)")
    print(f"    Number of genes: {adata.n_vars}")
    print(f"    Gene names: {', '.join(adata.var_names[:5])}...")
    
    print("\n[4] Spatial Coordinates (adata.obsm['spatial'])")
    print(f"    Shape: {adata.obsm['spatial'].shape}")
    print(f"    Example: Spot 0 is at coordinates {adata.obsm['spatial'][0]}")
    
    print("\n[5] Images (adata.uns['spatial'])")
    if 'spatial' in adata.uns:
        print(f"    Available: ✓")
        library_id = list(adata.uns['spatial'].keys())[0]
        print(f"    Library ID: {library_id}")
        print(f"    Has histology image: {('images' in adata.uns['spatial'][library_id])}")
    else:
        print(f"    Available: ✗")
    
    print("\n" + "="*60)

# Explore the dataset structure
explore_visium_data(adata)
