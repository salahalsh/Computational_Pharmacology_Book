# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 6: Network Analysis Techniques
# Section: 6.2 Module Detection and Functional Enrichment > 6.2.2 GO and KEGG Pathway Enrichment > KEGG Pathway Enrichment
# Source file: section_6_2_module_detection_enrichment.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

def kegg_enrichment_analysis(gene_list, organism='hsa', pvalue_threshold=0.05):
    """
    KEGG pathway enrichment using REST API.
    
    Args:
        gene_list: List of gene symbols or Entrez IDs
        organism: KEGG organism code ('hsa' for human)
        pvalue_threshold: Significance threshold
    
    Returns:
        Enriched KEGG pathways
    """
    # This requires bioservices or direct REST API calls
    # For demonstration, simulate results
    
    return simulate_kegg_enrichment(gene_list, pvalue_threshold=pvalue_threshold)

def simulate_kegg_enrichment(gene_list, num_pathways=15, pvalue_threshold=0.05, seed=42):
    """
    Simulate KEGG enrichment for demonstration.

    Uses a seeded local RNG so the demo is reproducible, and returns only
    pathways that pass pvalue_threshold (FDR), so printed hits are significant.
    """
    rng = np.random.default_rng(seed)
    # Common KEGG pathways
    pathways = [
        ('hsa04010', 'MAPK signaling pathway', 'Signal Transduction'),
        ('hsa04151', 'PI3K-Akt signaling pathway', 'Signal Transduction'),
        ('hsa04064', 'NF-kappa B signaling pathway', 'Signal Transduction'),
        ('hsa04068', 'FoxO signaling pathway', 'Signal Transduction'),
        ('hsa04210', 'Apoptosis', 'Cell Growth and Death'),
        ('hsa04110', 'Cell cycle', 'Cell Growth and Death'),
        ('hsa04115', 'p53 signaling pathway', 'Cell Growth and Death'),
        ('hsa05200', 'Pathways in cancer', 'Human Diseases'),
        ('hsa05418', 'Fluid shear stress and atherosclerosis', 'Human Diseases'),
        ('hsa04668', 'TNF signaling pathway', 'Signal Transduction'),
        ('hsa04066', 'HIF-1 signaling pathway', 'Signal Transduction'),
        ('hsa04015', 'Rap1 signaling pathway', 'Signal Transduction'),
        ('hsa04014', 'Ras signaling pathway', 'Signal Transduction'),
        ('hsa04071', 'Sphingolipid signaling pathway', 'Signal Transduction'),
        ('hsa04520', 'Adherens junction', 'Cellular Community')
    ]
    
    # Select random pathways
    selected_indices = rng.choice(len(pathways), size=min(num_pathways, len(pathways)), replace=False)
    
    results = []
    for idx in selected_indices:
        pathway_id, pathway_name, category = pathways[idx]
        
        results.append({
            'pathway_id': pathway_id,
            'pathway_name': pathway_name,
            'category': category,
            'p_value': rng.exponential(0.01),
            'p_adjusted': rng.exponential(0.02),
            'gene_count': rng.integers(3, min(15, len(gene_list))),
            'total_genes': len(gene_list),
            'enrichment_score': rng.uniform(2.0, 6.0)
        })
    
    # Keep only pathways passing the FDR threshold, then sort by adjusted p-value
    results = [r for r in results if r['p_adjusted'] < pvalue_threshold]
    results.sort(key=lambda x: x['p_adjusted'])
    return results

# KEGG enrichment for largest community
kegg_enrichment = kegg_enrichment_analysis(community_genes)

print(f"\n=== KEGG Pathway Enrichment ===")
print(f"Top 10 Enriched Pathways:")

for idx, result in enumerate(kegg_enrichment[:10], 1):
    print(f"\n{idx}. {result['pathway_name']}")
    print(f"   Pathway ID: {result['pathway_id']}")
    print(f"   Category: {result['category']}")
    print(f"   P-value (adjusted): {result['p_adjusted']:.2e}")
    print(f"   Enrichment score: {result['enrichment_score']:.2f}×")
    print(f"   Genes: {result['gene_count']}/{result['total_genes']}")
