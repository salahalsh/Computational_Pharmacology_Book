# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 6: Network Analysis Techniques
# Section: 6.4 Machine Learning in Predictive Modeling > 6.4.1 Network-Based Feature Extraction > Feature Selection
# Source file: section_6_4_machine_learning_predictive.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import numpy as np

from sklearn.feature_selection import SelectKBest, f_classif, mutual_info_classif
from sklearn.ensemble import RandomForestClassifier

def select_top_features(X, y, method='random_forest', k=10):
    """
    Select top k features using specified method.
    
    Args:
        X: Feature matrix (samples x features)
        y: Target labels
        method: 'random_forest', 'f_test', or 'mutual_info'
        k: Number of features to select
    
    Returns:
        Selected feature indices and importance scores
    """
    if method == 'random_forest':
        rf = RandomForestClassifier(n_estimators=100, random_state=42)
        rf.fit(X, y)
        importances = rf.feature_importances_
        top_indices = np.argsort(importances)[-k:][::-1]
        
    elif method == 'f_test':
        selector = SelectKBest(score_func=f_classif, k=k)
        selector.fit(X, y)
        top_indices = selector.get_support(indices=True)
        importances = selector.scores_
        
    elif method == 'mutual_info':
        selector = SelectKBest(score_func=mutual_info_classif, k=k)
        selector.fit(X, y)
        top_indices = selector.get_support(indices=True)
        importances = selector.scores_
    
    return top_indices, importances

# Example: Create synthetic dataset
# Disease = 1, Healthy = 0
X_disease = disease_node_features[feature_cols].values
X_healthy = healthy_node_features[feature_cols].values

X = np.vstack([X_disease, X_healthy])
y = np.array([1] * len(X_disease) + [0] * len(X_healthy))

# Select top 3 features
top_indices, importances = select_top_features(X, y, method='random_forest', k=3)

print("\n=== Feature Selection (Random Forest) ===")
print(f"Top 3 most important features:")
for idx in top_indices:
    print(f"  {feature_cols[idx]}: {importances[idx]:.4f}")
