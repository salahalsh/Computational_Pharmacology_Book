# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: 10.9.1 Network Construction Errors > Problem 2: Wrong Network Type Selection
# Source file: chapter_10_section_9_pitfalls_troubleshooting.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import networkx as nx

def validate_network_type(G, research_question):
    """
    Check if network type matches research question
    """
    issues = []
    
    # Check node types
    node_types = set(nx.get_node_attributes(G, 'node_type').values())
    
    # Check edge types
    edge_types = set(nx.get_edge_attributes(G, 'interaction').values())
    
    # Validation rules
    if 'drug mechanism' in research_question.lower():
        if 'drug-target' not in edge_types:
            issues.append("⚠️  Missing drug-target interactions for mechanism study")
        if 'PPI' not in edge_types:
            issues.append("⚠️  Missing protein-protein interactions")
    
    if 'pathway analysis' in research_question.lower():
        if 'pathway' not in node_types:
            issues.append("⚠️  No pathway annotations in network")
    
    if 'disease mechanism' in research_question.lower():
        if 'disease_gene' not in node_types:
            issues.append("⚠️  Missing disease gene annotations")
    
    # Report
    if issues:
        print("❌ NETWORK TYPE VALIDATION FAILED")
        for issue in issues:
            print(f"   {issue}")
        print("\n💡 Recommendation: Rebuild network with appropriate data sources")
    else:
        print("✅ Network type appropriate for research question")
    
    return len(issues) == 0

# Example
research_q = "What is the multi-target mechanism of berberine in diabetes?"
is_valid = validate_network_type(G, research_q)
