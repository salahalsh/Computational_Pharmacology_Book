# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 6: Network Analysis Techniques
# Section: 6.2 Module Detection and Functional Enrichment > 6.2.2 GO and KEGG Pathway Enrichment > Complete Implementation with GOATools
# Source file: section_6_2_module_detection_enrichment.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

# GO enrichment requires goatools: pip install goatools
# And GO annotation file: gene_association.goa_human

def go_enrichment_analysis(gene_list, background_genes, go_annotations, 
                           pvalue_threshold=0.05, method='fdr_bh'):
    """
    Perform GO enrichment analysis.
    
    Args:
        gene_list: List of genes/proteins of interest
        background_genes: List of all genes in network
        go_annotations: Dict mapping genes to GO terms
        pvalue_threshold: Significance threshold
        method: Multiple testing correction method
    
    Returns:
        Enriched GO terms with statistics
    """
    try:
        from goatools.go_enrichment import GOEnrichmentStudy
        from goatools.obo_parser import GODag
        
        # Load GO database (download once: wget http://geneontology.org/ontology/go-basic.obo)
        obodag = GODag("go-basic.obo")
        
        # Create enrichment object
        goeaobj = GOEnrichmentStudy(
            background_genes,
            go_annotations,
            obodag,
            propagate_counts=True,
            alpha=pvalue_threshold,
            methods=[method]
        )
        
        # Run enrichment
        goea_results = goeaobj.run_study(gene_list)
        
        # Filter significant results
        significant_results = [r for r in goea_results if r.p_fdr_bh < pvalue_threshold]
        
        # Format results
        enrichment_results = []
        for result in significant_results:
            enrichment_results.append({
                'GO_ID': result.GO,
                'GO_term': result.name,
                'namespace': result.NS,  # BP, MF, or CC
                'p_value': result.p_uncorrected,
                'p_adjusted': result.p_fdr_bh,
                'study_count': result.study_count,  # Genes in our set with this GO term
                'study_n': len(gene_list),  # Total genes in our set
                'enrichment_factor': result.ratio_in_study[0] / result.ratio_in_pop[0] if result.ratio_in_pop[0] > 0 else 0
            })
        
        return enrichment_results
        
    except ImportError:
        print("GO enrichment requires goatools package")
        print("Returning simulated results for demonstration...")
        return simulate_go_enrichment(gene_list, pvalue_threshold=pvalue_threshold)

def simulate_go_enrichment(gene_list, num_terms=20, pvalue_threshold=0.05, seed=42):
    """
    Simulate GO enrichment for demonstration (when goatools not available).

    Uses a seeded local RNG so the demo is reproducible, and returns only terms
    that pass pvalue_threshold (FDR), so printed hits are actually significant.
    """
    rng = np.random.default_rng(seed)
    # Common biological processes
    bp_terms = [
        ('GO:0006955', 'immune response'),
        ('GO:0006915', 'apoptotic process'),
        ('GO:0007049', 'cell cycle'),
        ('GO:0006119', 'oxidative phosphorylation'),
        ('GO:0051301', 'cell division'),
        ('GO:0006468', 'protein phosphorylation'),
        ('GO:0045944', 'positive regulation of transcription'),
        ('GO:0007165', 'signal transduction'),
        ('GO:0006508', 'proteolysis'),
        ('GO:0006096', 'glycolytic process')
    ]
    
    mf_terms = [
        ('GO:0005524', 'ATP binding'),
        ('GO:0004672', 'protein kinase activity'),
        ('GO:0003677', 'DNA binding'),
        ('GO:0005515', 'protein binding'),
        ('GO:0016787', 'hydrolase activity')
    ]
    
    cc_terms = [
        ('GO:0005634', 'nucleus'),
        ('GO:0005737', 'cytoplasm'),
        ('GO:0005739', 'mitochondrion'),
        ('GO:0005886', 'plasma membrane'),
        ('GO:0005829', 'cytosol')
    ]
    
    # Randomly select and assign p-values
    all_terms = bp_terms + mf_terms + cc_terms
    selected = rng.choice(len(all_terms), size=min(num_terms, len(all_terms)), replace=False)
    
    results = []
    for idx in selected:
        go_id, go_name = all_terms[idx]
        
        # Determine namespace
        if go_id in [t[0] for t in bp_terms]:
            namespace = 'BP'
        elif go_id in [t[0] for t in mf_terms]:
            namespace = 'MF'
        else:
            namespace = 'CC'
        
        results.append({
            'GO_ID': go_id,
            'GO_term': go_name,
            'namespace': namespace,
            'p_value': rng.exponential(0.01),
            'p_adjusted': rng.exponential(0.02),
            'study_count': rng.integers(5, min(20, len(gene_list))),
            'study_n': len(gene_list),
            'enrichment_factor': rng.uniform(2.0, 8.0)
        })
    
    # Keep only terms passing the FDR threshold, then sort by adjusted p-value
    results = [r for r in results if r['p_adjusted'] < pvalue_threshold]
    results.sort(key=lambda x: x['p_adjusted'])
    return results[:num_terms]

# Example: Enrichment analysis for largest community
largest_community = louvain_result['communities'][0]
community_genes = list(largest_community)

print(f"\n=== GO Enrichment Analysis ===")
print(f"Analyzing community with {len(community_genes)} proteins")

go_enrichment = simulate_go_enrichment(community_genes, num_terms=15)

print(f"\nTop 10 Enriched GO Terms:")
for idx, result in enumerate(go_enrichment[:10], 1):
    print(f"\n{idx}. {result['GO_term']} ({result['namespace']})")
    print(f"   GO ID: {result['GO_ID']}")
    print(f"   P-value (adjusted): {result['p_adjusted']:.2e}")
    print(f"   Enrichment factor: {result['enrichment_factor']:.2f}×")
    print(f"   Genes: {result['study_count']}/{result['study_n']}")
