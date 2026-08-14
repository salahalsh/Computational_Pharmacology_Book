# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: Tutorial 4: Integrating Spatial Omics with Network Analysis > Step 4: Cell-Type Specific Networks
# Source file: chapter_10_section_8_tutorials.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

def build_celltype_networks(de_results, cell_type='Hepatocytes'):
    """
    Build network for specific cell type
    """
    import networkx as nx
    
    # Get DEGs for this cell type
    deg_df = de_results[cell_type]
    
    # Top upregulated and downregulated
    up_genes = deg_df[deg_df['logfoldchanges'] > 0].head(50)['names'].tolist()
    down_genes = deg_df[deg_df['logfoldchanges'] < 0].head(50)['names'].tolist()
    
    all_degs = up_genes + down_genes
    
    # Build PPI network for these genes (from STRING)
    G = nx.Graph()
    
    # Simulate STRING interactions
    # In practice: query STRING API
    ppi_interactions = [
        ('FASN', 'ACC1', 0.95),  # Lipogenesis
        ('SREBF1', 'FASN', 0.90),
        ('PPARA', 'CPT1A', 0.92),  # FAO
        ('CPT1A', 'ACADM', 0.88),
        ('PRKAA1', 'SREBF1', 0.85),  # AMPK regulation
        ('PRKAA1', 'ACC1', 0.90)
    ]
    
    for gene1, gene2, score in ppi_interactions:
        if gene1 in all_degs and gene2 in all_degs:
            G.add_edge(gene1, gene2, weight=score)
    
    # Add expression fold-change as node attribute
    for gene in G.nodes():
        if gene in up_genes:
            fc = deg_df[deg_df['names'] == gene]['logfoldchanges'].values[0]
            G.nodes[gene]['log2FC'] = fc
            G.nodes[gene]['regulation'] = 'up'
        elif gene in down_genes:
            fc = deg_df[deg_df['names'] == gene]['logfoldchanges'].values[0]
            G.nodes[gene]['log2FC'] = fc
            G.nodes[gene]['regulation'] = 'down'
    
    print(f"✅ {cell_type} Network Built")
    print(f"   - Nodes: {G.number_of_nodes()}")
    print(f"   - Edges: {G.number_of_edges()}")
    
    return G

# G_hepatocytes = build_celltype_networks(de_results, 'Hepatocytes')
