# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 6: Network Analysis Techniques
# Section: 6.4 Machine Learning in Predictive Modeling > 6.4.1 Network-Based Feature Extraction > Complete Python Implementation
# Source file: section_6_4_machine_learning_predictive.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import networkx as nx
import numpy as np
import pandas as pd
from sklearn.preprocessing import StandardScaler
from sklearn.decomposition import PCA
import matplotlib.pyplot as plt

def extract_node_features(G, node_list=None):
    """
    Extract comprehensive node-level features from network.
    
    Args:
        G: NetworkX graph
        node_list: List of nodes to extract features for (if None, use all)
    
    Returns:
        DataFrame with node features
    """
    if node_list is None:
        node_list = list(G.nodes())
    
    features = []
    
    # Compute centralities (once for efficiency)
    degree_cent = nx.degree_centrality(G)
    betweenness_cent = nx.betweenness_centrality(G)
    closeness_cent = nx.closeness_centrality(G)
    eigenvector_cent = nx.eigenvector_centrality(G, max_iter=1000)
    pagerank = nx.pagerank(G)
    clustering_coef = nx.clustering(G)
    
    # For directed graphs
    if G.is_directed():
        in_degree_cent = nx.in_degree_centrality(G)
        out_degree_cent = nx.out_degree_centrality(G)
    
    for node in node_list:
        node_features = {
            'node': node,
            
            # Degree features
            'degree': G.degree(node),
            'degree_centrality': degree_cent[node],
            
            # Centrality features
            'betweenness_centrality': betweenness_cent[node],
            'closeness_centrality': closeness_cent[node],
            'eigenvector_centrality': eigenvector_cent[node],
            'pagerank': pagerank[node],
            
            # Local structure
            'clustering_coefficient': clustering_coef[node],
            
            # Neighborhood features
            'num_neighbors': len(list(G.neighbors(node))),
            'avg_neighbor_degree': np.mean([G.degree(n) for n in G.neighbors(node)]) if G.degree(node) > 0 else 0,
        }
        
        # Add directed graph features
        if G.is_directed():
            node_features['in_degree'] = G.in_degree(node)
            node_features['out_degree'] = G.out_degree(node)
            node_features['in_degree_centrality'] = in_degree_cent[node]
            node_features['out_degree_centrality'] = out_degree_cent[node]
        
        features.append(node_features)
    
    return pd.DataFrame(features)

def extract_network_features(G):
    """
    Extract global network-level features.
    
    Returns:
        Dictionary of network features
    """
    features = {}
    
    # Basic metrics
    features['num_nodes'] = G.number_of_nodes()
    features['num_edges'] = G.number_of_edges()
    features['density'] = nx.density(G)
    
    # Degree statistics
    degrees = [d for n, d in G.degree()]
    features['avg_degree'] = np.mean(degrees)
    features['std_degree'] = np.std(degrees)
    features['max_degree'] = max(degrees)
    features['min_degree'] = min(degrees)
    
    # Connectivity
    if nx.is_connected(G):
        features['diameter'] = nx.diameter(G)
        features['avg_shortest_path'] = nx.average_shortest_path_length(G)
        features['radius'] = nx.radius(G)
    else:
        # For disconnected graphs
        largest_cc = max(nx.connected_components(G), key=len)
        G_largest = G.subgraph(largest_cc)
        features['diameter'] = nx.diameter(G_largest)
        features['avg_shortest_path'] = nx.average_shortest_path_length(G_largest)
        features['radius'] = nx.radius(G_largest)
        features['num_components'] = nx.number_connected_components(G)
        features['largest_component_size'] = len(largest_cc)
    
    # Clustering
    features['avg_clustering'] = nx.average_clustering(G)
    features['transitivity'] = nx.transitivity(G)
    
    # Modularity (requires community detection)
    try:
        communities = nx.community.louvain_communities(G, seed=42)
        features['num_modules'] = len(communities)
        features['modularity'] = nx.community.modularity(G, communities)
    except:
        features['num_modules'] = 0
        features['modularity'] = 0
    
    # Centralization metrics
    degree_centralities = list(nx.degree_centrality(G).values())
    features['degree_centralization'] = max(degree_centralities) - np.mean(degree_centralities)
    
    betweenness_centralities = list(nx.betweenness_centrality(G).values())
    features['betweenness_centralization'] = max(betweenness_centralities) - np.mean(betweenness_centralities)
    
    # Scale-free properties (check degree distribution)
    degrees_no_zero = [d for d in degrees if d > 0]
    if len(degrees_no_zero) > 0:
        # Simple power-law estimate (log-log slope)
        degree_counts = pd.Series(degrees).value_counts().sort_index()
        if len(degree_counts) > 1:
            log_degrees = np.log(degree_counts.index.values[1:])
            log_counts = np.log(degree_counts.values[1:])
            # Linear regression on log-log
            from scipy import stats
            slope, intercept, r_value, p_value, std_err = stats.linregress(log_degrees, log_counts)
            features['power_law_exponent'] = -slope
            features['power_law_r_squared'] = r_value**2
        else:
            features['power_law_exponent'] = 0
            features['power_law_r_squared'] = 0
    
    return features

# Example: Extract features from disease and healthy networks
def create_example_disease_healthy_networks():
    """
    Create example networks for demonstration.
    """
    # Healthy network
    G_healthy = nx.barabasi_albert_graph(n=150, m=3, seed=42)
    
    # Disease network: modify healthy network
    G_disease = G_healthy.copy()
    
    # Simulate disease-specific changes
    nodes_to_remove = list(np.random.choice(list(G_disease.nodes()), size=10, replace=False))
    G_disease.remove_nodes_from(nodes_to_remove)
    
    # Add some random edges (aberrant connections)
    nodes = list(G_disease.nodes())
    for _ in range(15):
        u, v = np.random.choice(nodes, size=2, replace=False)
        if not G_disease.has_edge(u, v):
            G_disease.add_edge(u, v)
    
    # Rename nodes to gene names
    mapping_healthy = {i: f"GENE_{i}" for i in G_healthy.nodes()}
    mapping_disease = {i: f"GENE_{i}" for i in G_disease.nodes()}
    G_healthy = nx.relabel_nodes(G_healthy, mapping_healthy)
    G_disease = nx.relabel_nodes(G_disease, mapping_disease)
    
    return G_disease, G_healthy

G_disease, G_healthy = create_example_disease_healthy_networks()

# Extract network-level features
print("=== Network-Level Features ===")
healthy_features = extract_network_features(G_healthy)
disease_features = extract_network_features(G_disease)

print("\nHealthy Network:")
for key, value in list(healthy_features.items())[:10]:
    print(f"  {key}: {value:.4f}" if isinstance(value, float) else f"  {key}: {value}")

print("\nDisease Network:")
for key, value in list(disease_features.items())[:10]:
    print(f"  {key}: {value:.4f}" if isinstance(value, float) else f"  {key}: {value}")

# Extract node-level features for common nodes
common_nodes = list(set(G_healthy.nodes()) & set(G_disease.nodes()))[:50]  # First 50 common

healthy_node_features = extract_node_features(G_healthy, common_nodes)
disease_node_features = extract_node_features(G_disease, common_nodes)

print(f"\n=== Node-Level Features ===")
print(f"Extracted features for {len(common_nodes)} common nodes")
print(f"Feature dimensions: {healthy_node_features.shape}")
print(f"\nSample features (first node):")
print(healthy_node_features.iloc[0][['degree', 'betweenness_centrality', 'clustering_coefficient']])
