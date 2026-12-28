# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 7: Spatial and Multi-Modal Network Analysis
# Section: 7.5 Practical Tutorial: Building Spatial Networks from Visium Data > Part 3: Identify Spatial Domains (30 minutes) > Step 3.3: Cluster Spatial Domains
# Source file: section_7_5_practical_tutorial.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import scanpy as sc

def cluster_spatial_domains(adata, resolution=0.5):
    """
    Identify spatial domains using clustering.
    
    What are spatial domains?
    - Regions of tissue with similar gene expression
    - Examples: tumor core, invasive front, stroma, immune infiltrate
    
    Method: Leiden clustering on the expression neighborhood graph
    - resolution: Controls number of clusters (higher = more clusters)
    - Typical: 0.3-1.0 for Visium
    """
    print("\n" + "="*60)
    print("SPATIAL DOMAIN CLUSTERING")
    print("="*60)
    
    print(f"\n📌 Running Leiden clustering...")
    print(f"  Resolution: {resolution}")
    
    # Leiden needs an expression neighborhood graph; build PCA + neighbors first.
    # (sc.pp.pca also creates adata.obsm['X_pca'], used for the UMAP in Step 3.4.)
    sc.pp.pca(adata, n_comps=50)
    sc.pp.neighbors(adata, n_neighbors=15)
    
    # Run Leiden clustering
    sc.tl.leiden(
        adata, 
        resolution=resolution,
        key_added='spatial_domain'
    )
    
    n_domains = len(adata.obs['spatial_domain'].unique())
    print(f"  ✓ Identified {n_domains} spatial domains")
    
    # Domain sizes
    print(f"\n📊 Domain Sizes:")
    domain_counts = adata.obs['spatial_domain'].value_counts().sort_index()
    for domain, count in domain_counts.items():
        print(f"  Domain {domain}: {count} spots ({count/adata.n_obs*100:.1f}%)")
    
    print("\n" + "="*60)
    
    return adata

# Cluster domains
adata = cluster_spatial_domains(adata, resolution=0.5)
