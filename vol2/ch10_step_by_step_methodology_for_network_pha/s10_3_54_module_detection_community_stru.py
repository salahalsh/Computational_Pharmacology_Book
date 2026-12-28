# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 2, Chapter 10: Step-by-Step Methodology for Network Pharmacology Research
# Section: 10.3 Phase 2: Network Analysis and Visualization > 10.3.1 Step 5: Topological Analysis > 5.4 Module Detection (Community Structure)
# Source file: chapter_10_section_3_phase2_analysis.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import pandas as pd

def detect_network_modules(G, method='louvain', resolution=1.0):
    """
    Detect community structure (modules) in network
    
    Parameters:
    -----------
    G : networkx.Graph
        Input network
    method : str
        'louvain' (fast, hierarchical)
        'greedy' (modularity optimization)
        'label_propagation' (very fast)
    resolution : float
        For Louvain, controls module size (default 1.0)
        Higher = smaller modules
        
    Returns:
    --------
    dict : {node: module_id}
    """
    import community  # pip install python-louvain
    
    if method == 'louvain':
        # Louvain algorithm (best for most cases)
        partition = community.best_partition(G, resolution=resolution)
        
    elif method == 'greedy':
        # Greedy modularity optimization
        from networkx.algorithms import community as nx_comm
        communities = nx_comm.greedy_modularity_communities(G)
        partition = {}
        for i, comm in enumerate(communities):
            for node in comm:
                partition[node] = i
                
    elif method == 'label_propagation':
        # Label propagation (fast but non-deterministic)
        from networkx.algorithms import community as nx_comm
        communities = nx_comm.label_propagation_communities(G)
        partition = {}
        for i, comm in enumerate(communities):
            for node in comm:
                partition[node] = i
    else:
        raise ValueError(f"Unknown method: {method}")
    
    return partition

def analyze_modules(G, partition):
    """
    Analyze detected modules and their biological significance
    
    Parameters:
    -----------
    G : networkx.Graph
        Input network
    partition : dict
        Module assignments from detect_network_modules()
        
    Returns:
    --------
    pandas.DataFrame : Module statistics
    """
    modules_data = []
    
    for module_id in set(partition.values()):
        # Get nodes in this module
        module_nodes = [n for n, m in partition.items() if m == module_id]
        
        # Calculate module statistics
        module_size = len(module_nodes)
        
        # Get subgraph for this module
        subgraph = G.subgraph(module_nodes)
        module_edges = subgraph.number_of_edges()
        
        # Density: actual edges / possible edges
        possible_edges = module_size * (module_size - 1) / 2
        density = module_edges / possible_edges if possible_edges > 0 else 0
        
        # Count node types and disease associations
        node_types = [G.nodes[n].get('node_type', 'unknown') for n in module_nodes]
        disease_count = sum([G.nodes[n].get('disease_associated', False) for n in module_nodes])
        
        modules_data.append({
            'module_id': module_id,
            'size': module_size,
            'edges': module_edges,
            'density': density,
            'disease_genes': disease_count,
            'nodes': ', '.join(module_nodes[:10])  # First 10 nodes
        })
    
    df = pd.DataFrame(modules_data)
    df = df.sort_values('size', ascending=False)
    
    return df

# Example usage:
partition = detect_network_modules(G_integrated, method='louvain', resolution=1.0)

# Add module info to nodes
for node, module_id in partition.items():
    G_integrated.nodes[node]['module'] = module_id

# Analyze modules
module_stats = analyze_modules(G_integrated, partition)

print("\n📦 Detected Network Modules:")
print(module_stats)

# Output:
# module_id  size  edges  density  disease_genes  nodes
#     0       45    127    0.142        18        AMPK, INSR, IRS1, PI3K, ...
#     1       38     89    0.126        12        TNF, IL6, NFKB1, IL1B, ...
#     2       32     71    0.142         8        PPARG, SREBF1, FASN, ...
#     3       28     52    0.138         5        CASP3, BCL2, BAX, ...
