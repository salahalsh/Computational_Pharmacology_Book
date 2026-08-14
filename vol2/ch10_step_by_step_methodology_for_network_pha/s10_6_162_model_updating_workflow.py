# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: 10.6 Data Analysis and Interpretation > 10.6.3 Step 16: Hypothesis Refinement > 16.2 Model Updating Workflow
# Source file: chapter_10_section_6_data_interpretation.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

def update_network_model(G, validated_edges, rejected_edges):
    """
    Update network based on experimental validation
    
    Parameters:
    -----------
    G : networkx.Graph
        Original network
    validated_edges : list
        List of (source, target) tuples confirmed experimentally
    rejected_edges : list
        List of (source, target) tuples rejected experimentally
        
    Returns:
    --------
    networkx.Graph : Updated network
    """
    G_updated = G.copy()
    
    # Add edge attribute for validation status
    for edge in G_updated.edges():
        G_updated.edges[edge]['validation'] = 'untested'
    
    # Mark validated edges
    for source, target in validated_edges:
        if G_updated.has_edge(source, target):
            G_updated.edges[source, target]['validation'] = 'confirmed'
            G_updated.edges[source, target]['confidence'] = 'high'
    
    # Remove or mark rejected edges
    for source, target in rejected_edges:
        if G_updated.has_edge(source, target):
            # Option 1: Remove (strict)
            # G_updated.remove_edge(source, target)
            
            # Option 2: Mark as rejected (keep for reference)
            G_updated.edges[source, target]['validation'] = 'rejected'
            G_updated.edges[source, target]['confidence'] = 'low'
    
    # Recalculate network statistics
    validated_count = len([e for e in G_updated.edges() if G_updated.edges[e].get('validation') == 'confirmed'])
    rejected_count = len([e for e in G_updated.edges() if G_updated.edges[e].get('validation') == 'rejected'])
    
    print(f"✅ Network Model Updated:")
    print(f"   - Total edges: {G_updated.number_of_edges()}")
    print(f"   - Validated edges: {validated_count}")
    print(f"   - Rejected edges: {rejected_count}")
    print(f"   - Untested edges: {G_updated.number_of_edges() - validated_count - rejected_count}")
    
    return G_updated

# Example:
# validated = [('Compound', 'AMPK'), ('AMPK', 'mTOR'), ('INSR', 'IRS1')]
# rejected = [('Compound', 'RANDOM_TARGET')]
# 
# G_updated = update_network_model(G, validated, rejected)
