# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 6: Network Analysis Techniques
# Section: 6.4 Machine Learning in Predictive Modeling > 6.4.1 Network-Based Feature Extraction > Feature Engineering and Selection
# Source file: section_6_4_machine_learning_predictive.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import pandas as pd

def compute_differential_features(df_disease, df_healthy, feature_cols):
    """
    Compute differential features (disease - healthy) for each node.
    
    Args:
        df_disease: Node features from disease network
        df_healthy: Node features from healthy network
        feature_cols: List of feature column names
    
    Returns:
        DataFrame with differential features
    """
    # Merge on node
    merged = pd.merge(df_disease, df_healthy, on='node', suffixes=('_disease', '_healthy'))
    
    diff_features = pd.DataFrame()
    diff_features['node'] = merged['node']
    
    for col in feature_cols:
        disease_col = f"{col}_disease"
        healthy_col = f"{col}_healthy"
        
        if disease_col in merged.columns and healthy_col in merged.columns:
            # Absolute difference
            diff_features[f'{col}_diff'] = merged[disease_col] - merged[healthy_col]
            
            # Fold change (avoid division by zero)
            diff_features[f'{col}_fold'] = merged[disease_col] / (merged[healthy_col] + 1e-10)
    
    return diff_features

# Compute differential features
feature_cols = ['degree', 'betweenness_centrality', 'closeness_centrality', 
                'eigenvector_centrality', 'clustering_coefficient']

diff_features = compute_differential_features(disease_node_features, healthy_node_features, feature_cols)

print("\n=== Differential Features ===")
print(diff_features.head())
print(f"\nNodes with largest degree increase:")
print(diff_features.nlargest(5, 'degree_diff')[['node', 'degree_diff', 'degree_fold']])
