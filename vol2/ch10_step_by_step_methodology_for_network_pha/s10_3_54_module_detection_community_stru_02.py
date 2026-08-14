# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: 10.3 Phase 2: Network Analysis and Visualization > 10.3.1 Step 5: Topological Analysis > 5.4 Module Detection (Community Structure)
# Source file: chapter_10_section_3_phase2_analysis.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

def annotate_modules_with_pathways(G, partition, pathways_dict):
    """
    Annotate modules with enriched biological pathways
    
    Parameters:
    -----------
    G : networkx.Graph
        Network with pathway annotations in nodes
    partition : dict
        Module assignments
    pathways_dict : dict
        {gene: [pathway1, pathway2, ...]}
        
    Returns:
    --------
    dict : {module_id: enriched_pathways}
    """
    from collections import Counter
    
    module_pathways = {}
    
    for module_id in set(partition.values()):
        module_nodes = [n for n, m in partition.items() if m == module_id]
        
        # Collect all pathways for genes in this module
        all_pathways = []
        for node in module_nodes:
            if node in pathways_dict:
                all_pathways.extend(pathways_dict[node])
        
        # Count pathway frequencies
        pathway_counts = Counter(all_pathways)
        
        # Get top pathways
        top_pathways = pathway_counts.most_common(5)
        
        module_pathways[module_id] = {
            'size': len(module_nodes),
            'top_pathways': top_pathways,
            'example_genes': module_nodes[:5]
        }
    
    return module_pathways

# Example usage:
pathways_annotation = {
    'PRKAA1': ['AMPK signaling pathway', 'Insulin signaling pathway', 'Autophagy'],
    'INSR': ['Insulin signaling pathway', 'PI3K-Akt signaling pathway'],
    'IRS1': ['Insulin signaling pathway', 'PI3K-Akt signaling pathway'],
    'TNF': ['TNF signaling pathway', 'NF-kappa B signaling pathway', 'Apoptosis'],
    'IL6': ['Cytokine-cytokine receptor interaction', 'JAK-STAT signaling pathway'],
    # ... more annotations
}

module_annotations = annotate_modules_with_pathways(G_integrated, partition, pathways_annotation)

print("\n🔬 Module Functional Annotations:")
for module_id, info in module_annotations.items():
    print(f"\nModule {module_id} (n={info['size']} genes):")
    print(f"  Example genes: {', '.join(info['example_genes'])}")
    print(f"  Top pathways:")
    for pathway, count in info['top_pathways']:
        print(f"    - {pathway} ({count} genes)")

# Output:
# Module 0 (n=45 genes):
#   Example genes: PRKAA1, INSR, IRS1, PI3K, AKT1
#   Top pathways:
#     - Insulin signaling pathway (15 genes)
#     - PI3K-Akt signaling pathway (12 genes)
#     - AMPK signaling pathway (8 genes)
#     - mTOR signaling pathway (7 genes)
#     - Autophagy (5 genes)
#
# → Module 0 enriched in METABOLIC SIGNALING pathways
# → Likely represents insulin/glucose metabolism module
