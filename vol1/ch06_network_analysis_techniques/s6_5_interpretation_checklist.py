# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 6: Network Analysis Techniques
# Section: 6.5 Network Visualization and Interpretation > 6.5.6 Interpretation Strategies > Interpretation Checklist
# Source file: section_6_5_network_visualization_interpretation.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import networkx as nx

def biological_interpretation_report(G):
    """
    Generate biological interpretation from network metrics.
    """
    # Compute metrics
    degree_cent = nx.degree_centrality(G)
    betweenness_cent = nx.betweenness_centrality(G)
    clustering_coef = nx.clustering(G)
    
    # Identify top proteins
    top_hubs = sorted(degree_cent.items(), key=lambda x: x[1], reverse=True)[:5]
    top_bottlenecks = sorted(betweenness_cent.items(), key=lambda x: x[1], reverse=True)[:5]
    
    print("=== Biological Interpretation Report ===\n")
    
    print("1. HUB PROTEINS (Degree Centrality):")
    print("   Interpretation: Highly connected proteins, likely essential for pathway function")
    for protein, score in top_hubs:
        module = G.nodes[protein]['module']
        print(f"   • {protein} (score: {score:.3f}) - {module}")
        print(f"     → Biological role: Key regulator in {module} pathway")
    
    print("\n2. BOTTLENECK PROTEINS (Betweenness Centrality):")
    print("   Interpretation: Proteins bridging modules, potential drug targets")
    for protein, score in top_bottlenecks:
        module = G.nodes[protein]['module']
        print(f"   • {protein} (score: {score:.3f}) - {module}")
        print(f"     → Biological role: Mediates cross-talk between pathways")
    
    print("\n3. NETWORK PROPERTIES:")
    avg_clustering = nx.average_clustering(G)
    density = nx.density(G)
    print(f"   • Average Clustering: {avg_clustering:.3f}")
    print(f"     → Interpretation: {'High' if avg_clustering > 0.3 else 'Low'} local connectivity")
    print(f"   • Network Density: {density:.3f}")
    print(f"     → Interpretation: {'Dense' if density > 0.3 else 'Sparse'} interaction network")
    
    print("\n4. THERAPEUTIC IMPLICATIONS:")
    print(f"   • Hub-targeting drugs: Target {', '.join([p for p, _ in top_hubs[:3]])}")
    print(f"     → Effect: Broad pathway disruption (high toxicity risk)")
    print(f"   • Bottleneck-targeting drugs: Target {', '.join([p for p, _ in top_bottlenecks[:3]])}")
    print(f"     → Effect: Specific cross-talk modulation (better selectivity)")

# Generate interpretation report
print("\n=== Biological Interpretation ===")
biological_interpretation_report(G)
