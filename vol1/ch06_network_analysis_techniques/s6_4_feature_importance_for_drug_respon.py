# Source: Computational Pharmacology in Network Pharmacology (book)
# Volume 1, Chapter 6: Network Analysis Techniques
# Section: 6.4 Machine Learning in Predictive Modeling > 6.4.3 Drug Response Prediction > Feature Importance for Drug Response
# Source file: section_6_4_machine_learning_predictive.md
#
# Illustrative teaching code extracted from the book. Adapt file paths,
# package installs, and data inputs before running standalone.

import numpy as np
import matplotlib.pyplot as plt

def plot_feature_importance(model, feature_names, title='Feature Importance'):
    """
    Plot feature importance from trained model.
    """
    if hasattr(model, 'feature_importances_'):
        importances = model.feature_importances_
    elif hasattr(model, 'coef_'):
        importances = np.abs(model.coef_[0])
    else:
        print("Model does not have feature importance or coefficients")
        return
    
    # Sort by importance
    indices = np.argsort(importances)[::-1]
    
    plt.figure(figsize=(10, 6))
    plt.barh(range(len(importances)), importances[indices], 
             color='steelblue', alpha=0.8, edgecolor='black')
    plt.yticks(range(len(importances)), [feature_names[i] for i in indices])
    plt.xlabel('Importance Score', fontsize=12)
    plt.title(title, fontsize=14, fontweight='bold')
    plt.gca().invert_yaxis()
    plt.grid(axis='x', alpha=0.3)
    plt.tight_layout()
    plt.show()

# Plot feature importance for best drug response model
feature_names_drug = ['Avg Degree', 'Density', 'Avg Clustering', 'Modularity', 
                      'Betweenness Centralization', 'Diameter', 'Avg Shortest Path']

best_drug_model_obj = drug_results[best_drug_model]['model']
plot_feature_importance(best_drug_model_obj, feature_names_drug, 
                       title=f'Feature Importance: {best_drug_model} (Drug Response)')
