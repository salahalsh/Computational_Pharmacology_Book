# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 6: Network Analysis Techniques
# Section: 6.2 Module Detection and Functional Enrichment > 6.2.3 Disease Module Identification > Combined Analysis: Modules + Enrichment + Disease Genes
# Source file: section_6_2_module_detection_enrichment.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

def comprehensive_module_analysis(G, disease_genes=None, resolution=1.0):
    """
    Complete module detection and functional characterization pipeline.
    
    Returns integrated results with:
    - Community detection
    - GO/KEGG enrichment per module
    - Disease gene enrichment (if provided)
    - Drug target recommendations
    """
    print("=" * 60)
    print("COMPREHENSIVE MODULE ANALYSIS PIPELINE")
    print("=" * 60)
    
    # Step 1: Community detection
    print("\n[1/4] Detecting communities...")
    communities = louvain_community_detection(G, resolution=resolution)
    print(f"  ✓ Found {communities['num_communities']} communities (Q = {communities['modularity']:.3f})")
    
    # Step 2: Analyze each community
    print("\n[2/4] Analyzing community structure...")
    comm_stats = analyze_community_structure(G, communities)
    print(f"  ✓ Computed statistics for {len(comm_stats)} communities")
    
    # Step 3: Functional enrichment
    print("\n[3/4] Performing functional enrichment...")
    enrichment_per_module = {}
    
    for idx, community in enumerate(communities['communities'][:5]):  # Top 5 largest
        community_genes = list(community)
        
        # GO enrichment
        go_results = simulate_go_enrichment(community_genes, num_terms=10)
        
        # KEGG enrichment
        kegg_results = simulate_kegg_enrichment(community_genes, num_pathways=10)
        
        enrichment_per_module[idx] = {
            'go': go_results,
            'kegg': kegg_results
        }
    
    print(f"  ✓ Enrichment analysis complete for {len(enrichment_per_module)} modules")
    
    # Step 4: Disease module identification (if disease genes provided)
    disease_results = None
    if disease_genes:
        print("\n[4/4] Identifying disease modules...")
        disease_results = identify_disease_modules(G, disease_genes, communities)
        sig_modules = sum(1 for m in disease_results if m['p_adjusted'] < 0.05)
        print(f"  ✓ Found {sig_modules} significant disease modules")
    
    # Compile results
    results = {
        'communities': communities,
        'community_stats': comm_stats,
        'enrichment': enrichment_per_module,
        'disease_modules': disease_results
    }
    
    print("\n" + "=" * 60)
    print("ANALYSIS COMPLETE")
    print("=" * 60)
    
    return results

# Run comprehensive analysis
comprehensive_results = comprehensive_module_analysis(
    ppi_network,
    disease_genes=cancer_genes,
    resolution=1.0
)

# Generate report
print("\n\n=== FINAL REPORT ===\n")
print(f"Network: {ppi_network.number_of_nodes()} nodes, {ppi_network.number_of_edges()} edges")
print(f"Modularity: {comprehensive_results['communities']['modularity']:.3f}")
print(f"Number of communities: {comprehensive_results['communities']['num_communities']}")

print(f"\nTop Disease Module:")
if comprehensive_results['disease_modules']:
    top_module = comprehensive_results['disease_modules'][0]
    module_id = top_module['community_id']
    
    print(f"  Module {module_id} ({top_module['community_size']} proteins)")
    print(f"  Disease genes: {top_module['disease_genes_in_module']}")
    print(f"  Enrichment: {top_module['fold_enrichment']:.2f}× (p = {top_module['p_adjusted']:.2e})")
    
    print(f"\n  Top enriched pathways:")
    if module_id in comprehensive_results['enrichment']:
        for pathway in comprehensive_results['enrichment'][module_id]['kegg'][:3]:
            print(f"    - {pathway['pathway_name']} (p = {pathway['p_adjusted']:.2e})")
