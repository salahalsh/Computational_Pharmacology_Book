# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 6: Network Analysis Techniques
# Section: 6.4 Machine Learning in Predictive Modeling > 6.4.3 Drug Response Prediction > Predicting Drug Sensitivity from Network Features
# Source file: section_6_4_machine_learning_predictive.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import numpy as np

def simulate_drug_response_data(G, n_patients=100):
    """
    Simulate drug response data based on network features.
    
    Args:
        G: Template network
        n_patients: Number of patients
    
    Returns:
        Feature matrix X, response labels y, patient IDs
    """
    np.random.seed(42)
    
    patient_ids = [f"Patient_{i}" for i in range(n_patients)]
    X_features = []
    y_response = []
    
    for i in range(n_patients):
        # Create patient-specific network (slight perturbation of template)
        G_patient = G.copy()
        
        # Random perturbations
        nodes = list(G_patient.nodes())
        
        # Remove some edges
        edges_to_remove = np.random.choice(len(G_patient.edges()), 
                                          size=int(0.05 * len(G_patient.edges())), 
                                          replace=False)
        edges = list(G_patient.edges())
        G_patient.remove_edges_from([edges[idx] for idx in edges_to_remove])
        
        # Extract network features
        net_features = extract_network_features(G_patient)
        
        # Convert to array
        feature_vector = [
            net_features['avg_degree'],
            net_features['density'],
            net_features['avg_clustering'],
            net_features['modularity'],
            net_features['betweenness_centralization'],
            net_features.get('diameter', 0),
            net_features.get('avg_shortest_path', 0)
        ]
        
        X_features.append(feature_vector)
        
        # Simulate response (based on network properties)
        # Responders have higher modularity and clustering
        response_score = (net_features['modularity'] * 2 + 
                         net_features['avg_clustering'] * 1.5 + 
                         np.random.normal(0, 0.1))
        
        y_response.append(1 if response_score > 0.5 else 0)
    
    X = np.array(X_features)
    y = np.array(y_response)
    
    return X, y, patient_ids

# Generate drug response data
X_drug, y_drug, patient_ids = simulate_drug_response_data(G_healthy, n_patients=100)

print("=== Drug Response Prediction ===")
print(f"Dataset: {len(patient_ids)} patients")
print(f"Features: {X_drug.shape[1]} network metrics")
print(f"Responders: {np.sum(y_drug)} ({np.mean(y_drug)*100:.1f}%)")
print(f"Non-responders: {len(y_drug) - np.sum(y_drug)} ({(1-np.mean(y_drug))*100:.1f}%)")

# Train prediction model
drug_results, drug_scaler = compare_classifiers(X_drug, y_drug, test_size=0.3)

# Best model for drug response
best_drug_model = max(drug_results.items(), key=lambda x: x[1]['auc'])[0]
print(f"\n✓ Best model for drug response: {best_drug_model} (AUC = {drug_results[best_drug_model]['auc']:.3f})")
