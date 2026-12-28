# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: Tutorial 1: Traditional Chinese Medicine Formula > Step 5: Network Analysis (10.3)
# Source file: chapter_10_section_8_tutorials.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import pandas as pd

def analyze_tcm_hubs(G):
    """
    Identify hub targets for experimental validation
    """
    # Calculate centralities for target nodes only
    target_nodes = [n for n in G.nodes() if G.nodes[n].get('node_type') in ['target', 'target_disease_overlap']]
    
    hub_analysis = []
    for node in target_nodes:
        degree = G.degree(node)
        
        # Count compound connections
        compound_neighbors = [n for n in G.neighbors(node) if G.nodes[n].get('node_type') == 'compound']
        
        hub_analysis.append({
            'Target': node,
            'Degree': degree,
            'Compound_Connections': len(compound_neighbors),
            'Compounds': ', '.join(compound_neighbors) if compound_neighbors else 'None',
            'Is_Disease_Gene': 'disease' in G.nodes[node].get('node_type', '')
        })
    
    hubs_df = pd.DataFrame(hub_analysis).sort_values('Degree', ascending=False)
    
    # Identify top hubs for validation
    top_hubs = hubs_df.head(5)
    
    print("✅ Hub Analysis Complete")
    print("\nTop 5 Hub Targets:")
    print(top_hubs.to_string(index=False))
    
    return hubs_df, top_hubs

hubs_df, top_hubs = analyze_tcm_hubs(G_tcm)
