# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 6: Network Analysis Techniques
# Section: 6.2 Module Detection and Functional Enrichment > 6.2.3 Disease Module Identification > Integration of Disease Genes with Network Communities
# Source file: section_6_2_module_detection_enrichment.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.
#
# Requires: numpy, scipy, matplotlib, and `ppi_network` and `louvain_result`
# from s6_2_complete_python_implementation.py. Run that listing first in the
# same session; on its own this file raises NameError on `np`, because the
# imports live there. The disease gene draw is seeded, so the counts are
# stable between runs.

import numpy as np
import matplotlib.pyplot as plt

def identify_disease_modules(G, disease_genes, communities_result, enrichment_method='fisher'):
    """
    Identify network communities enriched for disease genes.
    
    Args:
        G: NetworkX graph
        disease_genes: Set of disease-associated genes
        communities_result: Output from community detection
        enrichment_method: 'fisher' or 'hypergeometric'
    
    Returns:
        Disease modules with enrichment statistics
    """
    from scipy.stats import fisher_exact, hypergeom
    
    communities = communities_result['communities']
    total_genes = G.number_of_nodes()
    total_disease_genes = len(disease_genes)
    
    disease_modules = []
    
    for idx, community in enumerate(communities):
        # Count disease genes in this community
        disease_in_community = len(community & disease_genes)
        community_size = len(community)
        
        if disease_in_community == 0:
            continue
        
        # Fisher's exact test
        # Contingency table:
        #                    Disease genes    Non-disease
        # In community            a                b
        # Not in community        c                d
        
        a = disease_in_community
        b = community_size - a
        c = total_disease_genes - a
        d = total_genes - community_size - c
        
        odds_ratio, p_value = fisher_exact([[a, b], [c, d]], alternative='greater')
        
        # Enrichment fold change
        expected = (community_size / total_genes) * total_disease_genes
        fold_enrichment = a / expected if expected > 0 else 0
        
        disease_modules.append({
            'community_id': idx,
            'community_size': community_size,
            'disease_genes_in_module': disease_in_community,
            'total_disease_genes': total_disease_genes,
            'p_value': p_value,
            'odds_ratio': odds_ratio,
            'fold_enrichment': fold_enrichment,
            'disease_genes': community & disease_genes
        })
    
    # Sort by p-value
    disease_modules.sort(key=lambda x: x['p_value'])
    
    # FDR correction
    from statsmodels.stats.multitest import multipletests
    p_values = [m['p_value'] for m in disease_modules]
    _, p_adjusted, _, _ = multipletests(p_values, method='fdr_bh')
    
    for i, module in enumerate(disease_modules):
        module['p_adjusted'] = p_adjusted[i]
    
    return disease_modules

# Example: Identify modules associated with cancer genes.
# Placeholder disease gene list (in practice, load from COSMIC, OncoKB, etc.).
# The 50 genes are drawn uniformly from the network and so are, by
# construction, spread across the communities at random. This is the null case
# on purpose: the disease module hypothesis predicts clustering, and the point
# of the test below is that it reports no clustering when there is none. Feed
# it a real disease gene list and the same code will find real modules.
# The draw is seeded, so the counts printed below do not change between runs.
disease_rng = np.random.default_rng(7)
cancer_genes = set(disease_rng.choice(sorted(ppi_network.nodes()),
                                      size=50, replace=False))

disease_modules = identify_disease_modules(ppi_network, cancer_genes, louvain_result)

print(f"\n=== Disease Module Identification ===")
print(f"Total disease genes: {len(cancer_genes)}")
# Only communities carrying >=1 disease gene enter Fisher testing + FDR correction;
# report that count (not the full community total) so the printed figure matches
# what was actually tested.
print(f"Communities with >=1 disease gene (tested + FDR-corrected): "
      f"{len(disease_modules)} of {louvain_result['num_communities']} total")

significant_modules = [m for m in disease_modules if m['p_adjusted'] < 0.05]
print(f"Significant disease modules (FDR < 0.05): {len(significant_modules)}")
if not significant_modules:
    print("  None. That is the correct answer for a gene list scattered at "
          "random across the communities, and it is what tells you the test "
          "is capable of returning a negative.")

print(f"\nTop 5 Modules by Overlap Significance:")
for module in disease_modules[:5]:
    verdict = "significant" if module['p_adjusted'] < 0.05 else "NOT significant"
    print(f"\nModule {module['community_id']}:")
    print(f"  Size: {module['community_size']} proteins")
    print(f"  Disease genes: {module['disease_genes_in_module']} ({100*module['disease_genes_in_module']/module['community_size']:.1f}%)")
    print(f"  Fold enrichment: {module['fold_enrichment']:.2f}x")
    print(f"  P-value (raw): {module['p_value']:.2e}")
    print(f"  P-value (adjusted): {module['p_adjusted']:.2e} -> {verdict}")
    print(f"  Odds ratio: {module['odds_ratio']:.2f}")

def plot_disease_module_enrichment(disease_modules, significance_threshold=0.05):
    """
    Volcano plot of disease module enrichment.
    """
    fold_enrichments = [m['fold_enrichment'] for m in disease_modules]
    p_values = [m['p_adjusted'] for m in disease_modules]
    
    plt.figure(figsize=(10, 7))
    
    # Color by significance
    colors = ['red' if p < significance_threshold else 'gray' for p in p_values]
    sizes = [m['disease_genes_in_module'] * 10 for m in disease_modules]
    
    plt.scatter(fold_enrichments, [-np.log10(p) for p in p_values],
               c=colors, s=sizes, alpha=0.6, edgecolors='black', linewidths=0.5)
    
    plt.axhline(-np.log10(significance_threshold), color='blue', linestyle='--',
               linewidth=2, label=f'FDR = {significance_threshold}')
    plt.axvline(1, color='gray', linestyle=':', linewidth=1)
    
    plt.xlabel('Fold Enrichment', fontsize=12)
    plt.ylabel('-log10(FDR)', fontsize=12)
    plt.title('Disease Module Enrichment', fontsize=14, fontweight='bold')
    plt.legend()
    plt.grid(alpha=0.3)
    plt.tight_layout()
    plt.show()

plot_disease_module_enrichment(disease_modules)
