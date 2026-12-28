# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 7: Spatial and Multi-Modal Network Analysis
# Section: 7.5 Practical Tutorial: Building Spatial Networks from Visium Data > Part 3: Identify Spatial Domains (30 minutes) > Step 3.1: Select Highly Variable Genes
# Source file: section_7_5_practical_tutorial.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import scanpy as sc

def find_variable_genes(adata, n_top_genes=2000):
    """
    Identify highly variable genes (HVGs).
    
    Why?
    - Most genes don't vary much between spots (not informative)
    - HVGs capture most biological variation
    - Using HVGs speeds up analysis and reduces noise
    
    Typical: Use top 2,000-4,000 HVGs
    """
    print("\n" + "="*60)
    print("HIGHLY VARIABLE GENES (HVGs)")
    print("="*60)
    
    print(f"\n📌 Selecting top {n_top_genes} most variable genes...")
    
    # Calculate gene variability
    # seurat_v3 expects raw counts, so point it at the counts layer (adata.X is log-normalized)
    sc.pp.highly_variable_genes(
        adata, 
        n_top_genes=n_top_genes, 
        flavor='seurat_v3',
        layer='counts'
    )
    
    n_hvg = adata.var['highly_variable'].sum()
    print(f"  ✓ Identified {n_hvg} highly variable genes")
    
    # Show example HVGs
    hvg_names = adata.var_names[adata.var['highly_variable']][:10]
    print(f"\n📊 Example HVGs:")
    for gene in hvg_names:
        print(f"  • {gene}")
    
    print("\n" + "="*60)
    
    return adata

# Find variable genes
adata = find_variable_genes(adata, n_top_genes=2000)
