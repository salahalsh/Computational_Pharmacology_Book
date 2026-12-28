# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: 10.2 Phase 1: Target Identification and Network Construction > 10.2.4 Step 4: Network Construction > 4.3 Integrated Multi-Layer Network
# Source file: chapter_10_section_2_phase1_construction.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import pandas as pd
import networkx as nx

def create_integrated_network(compound_targets, ppi_data, disease_genes, pathways):
    """
    Create comprehensive multi-layer network for network pharmacology
    
    Parameters:
    -----------
    compound_targets : dict
        Compound-target predictions
    ppi_data : pd.DataFrame
        Protein-protein interactions from STRING
    disease_genes : list
        Disease-associated genes
    pathways : dict
        Pathway annotations {gene: [pathway1, pathway2, ...]}
        
    Returns:
    --------
    networkx.Graph : Multi-layer integrated network
    """
    G = nx.Graph()
    
    # Layer 1: Add compound-target edges
    for compound, targets in compound_targets.items():
        G.add_node(compound, layer='compound', node_type='drug')
        
        for target_info in targets:
            target = target_info['target']
            score = target_info['score']
            
            G.add_node(target, layer='target', node_type='protein')
            G.add_edge(compound, target, edge_type='drug-target', weight=score)
    
    # Layer 2: Add protein-protein interactions
    for _, row in ppi_data.iterrows():
        protein1 = row['preferredName_A']
        protein2 = row['preferredName_B']
        score = float(row['score']) / 1000  # Normalize STRING score to 0-1
        
        if not G.has_node(protein1):
            G.add_node(protein1, layer='target', node_type='protein')
        if not G.has_node(protein2):
            G.add_node(protein2, layer='target', node_type='protein')
            
        G.add_edge(protein1, protein2, edge_type='PPI', weight=score)
    
    # Layer 3: Annotate disease genes
    for gene in disease_genes:
        if G.has_node(gene):
            G.nodes[gene]['disease_associated'] = True
            G.nodes[gene]['node_color'] = 'red'  # For visualization
        else:
            # Disease gene not connected to drug targets (yet)
            G.add_node(gene, layer='disease', node_type='protein', 
                      disease_associated=True, node_color='pink')
    
    # Layer 4: Add pathway information
    for gene, gene_pathways in pathways.items():
        if G.has_node(gene):
            G.nodes[gene]['pathways'] = gene_pathways
    
    return G

# Example usage:
disease_genes_t2dm = ['INS', 'PPARG', 'TCF7L2', 'IRS1', 'INSR']

pathways_annotation = {
    'PRKAA1': ['Insulin signaling', 'AMPK signaling', 'Glucose metabolism'],
    'INSR': ['Insulin signaling', 'PI3K-Akt pathway'],
    'IRS1': ['Insulin signaling', 'PI3K-Akt pathway'],
    # ... more annotations
}

G_integrated = create_integrated_network(
    compound_targets=compound_targets,
    ppi_data=ppi_data,
    disease_genes=disease_genes_t2dm,
    pathways=pathways_annotation
)

print(f"\nIntegrated Network Statistics:")
print(f"Total nodes: {G_integrated.number_of_nodes()}")
print(f"Total edges: {G_integrated.number_of_edges()}")
print(f"Compound nodes: {len([n for n in G_integrated.nodes() if G_integrated.nodes[n].get('node_type') == 'drug'])}")
print(f"Protein nodes: {len([n for n in G_integrated.nodes() if G_integrated.nodes[n].get('node_type') == 'protein'])}")
print(f"Disease-associated nodes: {len([n for n in G_integrated.nodes() if G_integrated.nodes[n].get('disease_associated')])}")
