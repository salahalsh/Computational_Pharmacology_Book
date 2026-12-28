# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: Tutorial 4: Integrating Spatial Omics with Network Analysis > Step 3: Treatment Effect Analysis
# Source file: chapter_10_section_8_tutorials.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import scanpy as sc

def analyze_treatment_effects_spatial(adata_control, adata_treated):
    """
    Compare control vs. treatment spatial transcriptomics
    """
    # Combine datasets
    adata_control.obs['condition'] = 'Control'
    adata_treated.obs['condition'] = 'Treated'
    
    adata_combined = adata_control.concatenate(adata_treated, batch_key='condition')
    
    # Differential expression per cell type
    de_results = {}
    
    for cell_type in adata_combined.obs['cell_type'].unique():
        # Subset to cell type
        adata_subset = adata_combined[adata_combined.obs['cell_type'] == cell_type]
        
        # Differential expression
        sc.tl.rank_genes_groups(adata_subset, groupby='condition', 
                               reference='Control', method='wilcoxon')
        
        # Extract results
        de_genes = sc.get.rank_genes_groups_df(adata_subset, group='Treated')
        de_genes = de_genes[de_genes['pvals_adj'] < 0.05]
        
        de_results[cell_type] = de_genes
        
        print(f"✅ {cell_type}: {len(de_genes)} DEGs (FDR < 0.05)")
    
    return de_results

# de_results = analyze_treatment_effects_spatial(adata_control, adata_treated)
