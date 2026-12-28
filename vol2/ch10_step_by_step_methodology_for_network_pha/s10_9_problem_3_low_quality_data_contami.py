# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: 10.9.1 Network Construction Errors > Problem 3: Low-Quality Data Contamination
# Source file: chapter_10_section_9_pitfalls_troubleshooting.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import networkx as nx

def diagnose_network_quality(G):
    """
    Comprehensive network quality assessment
    """
    issues = []
    warnings = []
    
    # Check 1: Node degree distribution
    degrees = dict(G.degree())
    avg_degree = sum(degrees.values()) / len(degrees)
    max_degree = max(degrees.values())
    
    if avg_degree < 2:
        warnings.append("⚠️  Low average degree - network may be too sparse")
    if max_degree > 100:
        warnings.append("⚠️  Very high degree hub - possible promiscuous/artifact node")
    
    # Check 2: Connected components
    n_components = nx.number_connected_components(G)
    largest_cc = max(nx.connected_components(G), key=len)
    largest_fraction = len(largest_cc) / G.number_of_nodes()
    
    if n_components > 10:
        issues.append(f"❌ Too many components ({n_components}) - network fragmented")
    if largest_fraction < 0.8:
        issues.append(f"❌ Largest component only {largest_fraction:.1%} - poor connectivity")
    
    # Check 3: Edge confidence scores
    confidences = nx.get_edge_attributes(G, 'confidence')
    if confidences:
        low_conf = sum(1 for c in confidences.values() if c < 0.4)
        if low_conf > len(confidences) * 0.3:
            issues.append(f"❌ {low_conf} low-confidence edges (>30%)")
    
    # Check 4: Self-loops
    self_loops = list(nx.selfloop_edges(G))
    if self_loops:
        warnings.append(f"⚠️  {len(self_loops)} self-loops detected")
    
    # Check 5: Isolated nodes
    isolated = list(nx.isolates(G))
    if len(isolated) > G.number_of_nodes() * 0.1:
        issues.append(f"❌ {len(isolated)} isolated nodes (>10%)")
    
    # Report
    print("="*80)
    print("NETWORK QUALITY DIAGNOSTIC REPORT")
    print("="*80)
    print(f"\nBasic Statistics:")
    print(f"  Nodes: {G.number_of_nodes()}")
    print(f"  Edges: {G.number_of_edges()}")
    print(f"  Average degree: {avg_degree:.2f}")
    print(f"  Connected components: {n_components}")
    print(f"  Largest component: {largest_fraction:.1%}")
    
    if issues:
        print(f"\n❌ CRITICAL ISSUES ({len(issues)}):")
        for issue in issues:
            print(f"   {issue}")
    
    if warnings:
        print(f"\n⚠️  WARNINGS ({len(warnings)}):")
        for warning in warnings:
            print(f"   {warning}")
    
    if not issues and not warnings:
        print("\n✅ Network quality: GOOD")
    
    quality_score = 100 - (len(issues) * 20) - (len(warnings) * 5)
    print(f"\nQuality Score: {max(0, quality_score)}/100")
    
    return issues, warnings

# Use
issues, warnings = diagnose_network_quality(G)
