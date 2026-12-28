# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: 10.6 Data Analysis and Interpretation > 10.6.1 Step 14: Statistical Analysis of Network Results > 14.2 Pathway Enrichment Significance
# Source file: chapter_10_section_6_data_interpretation.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import pandas as pd

def calculate_enrichment_statistics(gene_set, pathway_genes, background_genes):
    """
    Calculate pathway enrichment with statistical significance
    
    Parameters:
    -----------
    gene_set : set
        Query gene set (e.g., hub genes)
    pathway_genes : set
        Genes in pathway
    background_genes : set
        All genes in network/database
        
    Returns:
    --------
    dict : Enrichment statistics
    """
    from scipy.stats import fisher_exact
    
    # Build contingency table
    # |           | In Pathway | Not in Pathway |
    # |-----------|------------|----------------|
    # | In Query  |     a      |       b        |
    # | Not Query |     c      |       d        |
    
    a = len(gene_set & pathway_genes)  # In both
    b = len(gene_set - pathway_genes)  # In query, not pathway
    c = len(pathway_genes - gene_set)  # In pathway, not query
    d = len(background_genes - gene_set - pathway_genes)  # In neither
    
    # Fisher's exact test
    odds_ratio, p_value = fisher_exact([[a, b], [c, d]], alternative='greater')
    
    # Enrichment fold
    expected = (len(gene_set) * len(pathway_genes)) / len(background_genes)
    fold_enrichment = a / expected if expected > 0 else 0
    
    results = {
        'overlap_genes': a,
        'query_size': len(gene_set),
        'pathway_size': len(pathway_genes),
        'background_size': len(background_genes),
        'expected_overlap': expected,
        'fold_enrichment': fold_enrichment,
        'odds_ratio': odds_ratio,
        'p_value': p_value
    }
    
    return results

def batch_pathway_enrichment(gene_set, pathway_dict, background_genes, alpha=0.05):
    """
    Test enrichment for multiple pathways with correction
    """
    results = []
    
    for pathway_name, pathway_genes in pathway_dict.items():
        stats = calculate_enrichment_statistics(gene_set, pathway_genes, background_genes)
        stats['pathway'] = pathway_name
        results.append(stats)
    
    results_df = pd.DataFrame(results)
    
    # Multiple testing correction
    corrected = correct_multiple_testing(
        results_df['p_value'].values, 
        method='fdr_bh', 
        alpha=alpha
    )
    
    results_df['p_adjusted'] = corrected['p_adjusted'].values
    results_df['significant'] = corrected['significant'].values
    
    results_df = results_df.sort_values('p_adjusted')
    
    print(f"✅ Pathway Enrichment Analysis:")
    print(f"   - Total pathways tested: {len(results_df)}")
    print(f"   - Significant pathways (FDR<{alpha}): {results_df['significant'].sum()}")
    
    return results_df

# Example:
# hub_genes = {'AMPK', 'INSR', 'IRS1', 'PI3K', 'AKT1', 'mTOR'}
# pathway_dict = {
#     'Insulin signaling': {'INSR', 'IRS1', 'PI3K', 'AKT1', 'mTOR', 'GSK3B'},
#     'AMPK signaling': {'AMPK', 'mTOR', 'ACC', 'SREBF1'},
#     'Unrelated pathway': {'GENE1', 'GENE2', 'GENE3'}
# }
# all_genes = set.union(*pathway_dict.values()) | hub_genes
# enrichment_results = batch_pathway_enrichment(hub_genes, pathway_dict, all_genes)
