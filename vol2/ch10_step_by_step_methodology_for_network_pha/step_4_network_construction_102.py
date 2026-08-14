# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: Tutorial 1: Traditional Chinese Medicine Formula > Step 4: Network Construction (10.2)
# Source file: chapter_10_section_8_tutorials.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import networkx as nx

def build_tcm_network(compounds_df, predictions_df):
    """
    Build integrated TCM network
    """
    G = nx.Graph()
    
    # Add compound nodes
    for _, row in compounds_df.iterrows():
        G.add_node(row['Compound'], 
                   node_type='compound',
                   MW=row['MW'],
                   LogP=row['LogP'],
                   Content=row['Content'])
    
    # Add target nodes and edges
    for _, row in predictions_df.iterrows():
        # Add target if not exists
        if row['Target'] not in G:
            G.add_node(row['Target'], node_type='target')
        
        # Add compound-target edge
        G.add_edge(row['Compound'], row['Target'],
                   interaction='binding',
                   probability=row['Probability'],
                   known_activity=row['Known_Activity'])
    
    # Add T2DM disease genes (from DisGeNET)
    t2dm_genes = ['INSR', 'IRS1', 'PIK3CA', 'AKT1', 'PRKAA1', 'PPARG', 
                  'GCK', 'SLC2A4', 'PTPN1', 'DPP4', 'GLP1R']
    
    for gene in t2dm_genes:
        if gene not in G:
            G.add_node(gene, node_type='disease_gene')
        else:
            G.nodes[gene]['node_type'] = 'target_disease_overlap'
    
    # Add protein-protein interactions (from STRING)
    ppi_edges = [
        ('INSR', 'IRS1', 0.999),
        ('IRS1', 'PIK3CA', 0.950),
        ('PIK3CA', 'AKT1', 0.999),
        ('AKT1', 'PRKAA1', 0.800),
        ('PRKAA1', 'PPARG', 0.750),
        ('INSR', 'PTPN1', 0.900),
        ('GCK', 'SLC2A4', 0.600),
        ('DPP4', 'GLP1R', 0.850)
    ]
    
    for source, target, score in ppi_edges:
        if source in G and target in G:
            G.add_edge(source, target, 
                       interaction='PPI',
                       confidence=score)
    
    # Calculate network statistics
    stats = {
        'nodes': G.number_of_nodes(),
        'edges': G.number_of_edges(),
        'compounds': sum(1 for n in G.nodes() if G.nodes[n].get('node_type') == 'compound'),
        'targets': sum(1 for n in G.nodes() if G.nodes[n].get('node_type') in ['target', 'target_disease_overlap']),
        'disease_genes': sum(1 for n in G.nodes() if 'disease' in G.nodes[n].get('node_type', '')),
        'density': nx.density(G),
        'avg_degree': sum(dict(G.degree()).values()) / G.number_of_nodes()
    }
    
    print("✅ TCM Network Constructed")
    print(f"   - Nodes: {stats['nodes']} (Compounds: {stats['compounds']}, Targets: {stats['targets']}, Disease: {stats['disease_genes']})")
    print(f"   - Edges: {stats['edges']}")
    print(f"   - Network density: {stats['density']:.3f}")
    print(f"   - Average degree: {stats['avg_degree']:.2f}")
    
    # Save network
    nx.write_graphml(G, 'coptis_t2dm_network.graphml')
    print("   - Saved: coptis_t2dm_network.graphml")
    
    return G, stats

G_tcm, stats = build_tcm_network(compounds_df, predictions_df)
