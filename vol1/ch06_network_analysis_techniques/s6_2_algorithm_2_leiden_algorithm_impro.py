# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 6: Network Analysis Techniques
# Section: 6.2 Module Detection and Functional Enrichment > 6.2.1 Community Detection Algorithms > Algorithm 2: Leiden Algorithm (Improved Louvain)
# Source file: section_6_2_module_detection_enrichment.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

# Leiden requires separate package: pip install leidenalg igraph
# Alternative: Use NetworkX approximation or R's leiden package via rpy2

def leiden_community_detection(G, resolution=1.0):
    """
    Leiden algorithm (requires python-igraph and leidenalg).
    
    For environments without leiden:
    - Use Louvain as approximation
    - Or implement quality refinement post-processing
    """
    try:
        import igraph as ig
        import leidenalg
        
        # Convert NetworkX to igraph
        edge_list = list(G.edges())
        node_list = list(G.nodes())
        node_to_idx = {n: i for i, n in enumerate(node_list)}
        
        edges = [(node_to_idx[u], node_to_idx[v]) for u, v in edge_list]
        g_igraph = ig.Graph(edges=edges, directed=False)
        
        # Run Leiden
        partition = leidenalg.find_partition(g_igraph, leidenalg.ModularityVertexPartition,
                                             resolution_parameter=resolution)
        
        # Convert back to NetworkX format
        communities = []
        for comm_idx in range(len(partition)):
            comm_members = [node_list[i] for i in range(len(node_list)) 
                           if partition.membership[i] == comm_idx]
            communities.append(set(comm_members))
        
        node_to_community = {n: partition.membership[node_to_idx[n]] for n in node_list}
        modularity_score = partition.modularity
        
        results = {
            'communities': communities,
            'node_to_community': node_to_community,
            'num_communities': len(communities),
            'modularity': modularity_score
        }
        
        return results
        
    except ImportError:
        print("Leiden algorithm requires igraph and leidenalg packages.")
        print("Using Louvain as fallback...")
        return louvain_community_detection(G, resolution=resolution)
